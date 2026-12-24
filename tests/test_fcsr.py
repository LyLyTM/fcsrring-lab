import random
import unittest
from fractions import Fraction

from fcsrlab.core import (
    bareiss_det, validate_extra, configs, count_configs, adjacency,
    connection_integer, num_extra, num_diagonal_extra, rotate,
    circulant_extra, formula_max, hadamard_bound_sq, census,
    principal_minor_terms, expansion_value, step_state, cycle_structure,
    order_of_2_mod, random_extra, local_search_max, max_abs_q_relaxed,
)


class TestDeterminant(unittest.TestCase):
    def test_known_values(self):
        self.assertEqual(bareiss_det([[5]]), 5)
        self.assertEqual(bareiss_det([[1, 2], [3, 4]]), -2)
        self.assertEqual(bareiss_det([[0, 1], [1, 0]]), -1)
        self.assertEqual(bareiss_det([[2, 0, 0], [0, 3, 0], [0, 0, 5]]), 30)
        self.assertEqual(bareiss_det([[1, 2, 3], [4, 5, 6], [7, 8, 10]]), -3)

    def test_singular(self):
        self.assertEqual(bareiss_det([[1, 1], [1, 1]]), 0)
        self.assertEqual(bareiss_det([[0, 0], [1, 2]]), 0)


class TestConfigs(unittest.TestCase):
    def test_count_formula_matches_enumeration(self):
        for n in range(2, 8):
            self.assertEqual(count_configs(n), len(list(configs(n))))

    def test_count_values(self):
        self.assertEqual([count_configs(n) for n in range(2, 8)],
                         [4, 18, 108, 780, 6600, 63840])

    def test_validate(self):
        self.assertTrue(validate_extra((1, 2, 0)))
        self.assertTrue(validate_extra((-1, -1, -1)))
        with self.assertRaises(ValueError):
            validate_extra((2, 2, 0))          # fan-out reused
        with self.assertRaises(ValueError):
            validate_extra((2, 0, 1))          # duplicates ring input
        with self.assertRaises(ValueError):
            validate_extra((5, 2, 0))          # out of range

    def test_adjacency_row_col_sums(self):
        for e in configs(5):
            a = adjacency(e)
            for i in range(5):
                self.assertIn(sum(a[i]), (1, 2))
                self.assertIn(sum(a[r][i] for r in range(5)), (1, 2))


class TestConnectionInteger(unittest.TestCase):
    def test_no_extra_feedback(self):
        for n in range(2, 10):
            self.assertEqual(connection_integer(tuple([-1] * n)),
                             1 - 2 ** n)

    def test_always_odd(self):
        for n in range(2, 7):
            for e in configs(n):
                self.assertEqual(connection_integer(e) % 2, 1)

    def test_mod4_from_diagonal_parity(self):
        # q = 1 - 2 tr(A) (mod 4) and tr(A) counts diagonal extras.
        for n in range(2, 7):
            for e in configs(n):
                q = connection_integer(e)
                expect = (1 - 2 * (num_diagonal_extra(e) % 2)) % 4
                self.assertEqual(q % 4, expect)

    def test_rotation_invariance(self):
        rng = random.Random(7)
        for n in (5, 8, 11):
            for _ in range(30):
                e = random_extra(n, rng)
                for r in range(n):
                    self.assertEqual(connection_integer(rotate(e, r)),
                                     connection_integer(e))

    def test_hadamard_bound(self):
        for n in range(2, 7):
            for e in configs(n):
                q = connection_integer(e)
                self.assertLessEqual(q * q, hadamard_bound_sq(e))

    def test_expansion_identity(self):
        rng = random.Random(3)
        for n in (4, 6, 7):
            for _ in range(25):
                e = random_extra(n, rng)
                self.assertEqual(expansion_value(e),
                                 connection_integer(e))

    def test_principal_minors_small(self):
        # n=3 circulant: every principal minor of A is 0 or +-1 here.
        terms = principal_minor_terms((1, 2, 0))
        # Three 2x2 minors equal -1; the full determinant det(A) = 2.
        self.assertEqual(sorted(d for _, d in terms), [-1, -1, -1, 2])


class TestCensusExtremes(unittest.TestCase):
    def test_max_matches_abstract_small_n(self):
        # Abstract: max 5 at n=2, 1263 at n=7, closed form otherwise.
        expect_max = {2: 5, 3: 27, 4: 51, 5: 183, 6: 567, 7: 1263}
        for n in range(2, 7):
            self.assertEqual(census(n)["max_abs_q"], expect_max[n])
        # n=7 extremal configurations checked directly (full census
        # is in the benchmark).
        self.assertEqual(abs(connection_integer((3, 4, 5, 6, 0, 1, 2))),
                         1263)
        self.assertEqual(abs(connection_integer((5, 6, 0, 1, 2, 3, 4))),
                         1263)

    def test_min_values(self):
        expect_min = {2: 3, 3: 5, 4: 3, 5: 1, 6: 1}
        for n, v in expect_min.items():
            self.assertEqual(census(n)["min_abs_q"], v)

    def test_formula_values(self):
        self.assertEqual([formula_max(n) for n in range(2, 13)],
                         [5, 27, 51, 183, 567, 1143, 3555, 13851,
                          27675, 87831, 331695])
        # n=7 census maximum exceeds the closed form.
        self.assertGreater(1263, formula_max(7))

    def test_argmax_counts(self):
        self.assertEqual([len(census(n)["argmax"]) for n in range(2, 7)],
                         [2, 1, 4, 2, 3])

    def test_sign_all_negative_up_to_4(self):
        for n in range(2, 5):
            c = census(n)
            self.assertEqual(c["sign_counts"].get(1, 0), 0)
        self.assertEqual(census(5)["sign_counts"][1], 10)

    def test_max_by_t_monotone_except_last(self):
        c6 = census(6)
        vals = [c6["max_by_t"][t] for t in range(7)]
        self.assertEqual(vals, sorted(vals))
        c4 = census(4)
        self.assertGreater(c4["max_by_t"][3], c4["max_by_t"][4])


class TestCirculantAndSearch(unittest.TestCase):
    def test_circulant_best_shift_is_minus_2(self):
        for n in range(3, 16):
            vals = {s: abs(connection_integer(circulant_extra(n, s)))
                    for s in range(n) if s != n - 1}
            mx = max(vals.values())
            self.assertEqual(vals[n - 2], mx)
            if n % 2 == 1 and n >= 5:
                # Tie: s = (n-1)/2 reaches the same |q| as s = n-2.
                self.assertEqual(vals[(n - 1) // 2], mx)

    def test_circulant_values(self):
        vals = [abs(connection_integer(circulant_extra(n, n - 2)))
                for n in range(3, 10)]
        self.assertEqual(vals, [27, 39, 183, 351, 1263, 2847, 8991])

    def test_local_search_reaches_formula_n8(self):
        best, extra = local_search_max(8, iters=20000, seed=1)
        self.assertEqual(best, formula_max(8))
        validate_extra(extra)


class TestDynamics(unittest.TestCase):
    def test_zero_state_fixed(self):
        for e in configs(4):
            zero = ((0, 0, 0, 0), (0, 0, 0, 0))
            self.assertEqual(step_state(e, zero), zero)

    def test_carry_stays_binary(self):
        rng = random.Random(11)
        for n in (5, 9):
            e = random_extra(n, rng)
            state = (tuple(rng.randrange(2) for _ in range(n)),
                     tuple(rng.randrange(2) for _ in range(n)))
            for _ in range(500):
                state = step_state(e, state)
                self.assertTrue(all(b in (0, 1) for b in state[0]))
                self.assertTrue(all(c in (0, 1) for c in state[1]))

    def test_cycle_lengths_divide_order(self):
        for n in range(2, 6):
            for e in configs(n):
                q = abs(connection_integer(e))
                order = order_of_2_mod(q)
                cs = cycle_structure(e)
                for length in cs["cycle_lengths"]:
                    if length > 1:
                        self.assertEqual(order % length, 0)

    def test_order_of_2(self):
        self.assertEqual(order_of_2_mod(1), 1)
        self.assertEqual(order_of_2_mod(5), 4)
        self.assertEqual(order_of_2_mod(7), 3)
        self.assertEqual(order_of_2_mod(1263), order_of_2_mod(3 * 421))

    def test_cycle_structure_totals(self):
        cs = cycle_structure((1, 2, 0))
        self.assertEqual(cs["total_states"], 64)
        self.assertEqual(sum(cs["basin_sizes"]), 64)
        self.assertEqual(cs["cyclic_states"],
                         sum(cs["cycle_lengths"]))


class TestRelaxations(unittest.TestCase):
    def test_overlap_is_4_pow_n_minus_1(self):
        for n in range(2, 7):
            self.assertEqual(max_abs_q_relaxed(n, "overlap"), 4 ** n - 1)

    def test_no_ring_same_max_small(self):
        for n in range(2, 6):
            self.assertEqual(max_abs_q_relaxed(n, "no_ring"),
                             census(n)["max_abs_q"])

    def test_fanout3(self):
        vals = [max_abs_q_relaxed(n, "fanout3") for n in range(2, 7)]
        self.assertEqual(vals, [5, 27, 63, 183, 567])


if __name__ == "__main__":
    unittest.main()
