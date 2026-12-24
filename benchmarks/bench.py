"""Benchmark tables for fcsrring-lab.  Run: python3 -m benchmarks.bench"""

import math
import random
import time
from collections import Counter
from fractions import Fraction

from fcsrlab.core import (
    census, configs, connection_integer, circulant_extra, formula_max,
    hadamard_bound_sq, num_extra, num_diagonal_extra, cycle_structure,
    order_of_2_mod, random_extra, local_search_max, max_abs_q_relaxed,
    principal_minor_terms,
)


_CACHE = {}


def cached_census(n):
    if n not in _CACHE:
        _CACHE[n] = census(n)
    return _CACHE[n]


def table1_census():
    print("== 1. Census n=2..7: count, distinct q, extremes ==")
    for n in range(2, 8):
        c = cached_census(n)
        print(f"n={n} count={c['count']} distinct_q={c['distinct_q']} "
              f"max|q|={c['max_abs_q']} (#argmax {len(c['argmax'])}) "
              f"min|q|={c['min_abs_q']} (#argmin {len(c['argmin'])}) "
              f"formula={formula_max(n)} argmax={c['argmax'][:3]}")


def table2_by_t():
    print("\n== 2. Extremes by t = number of extra feedbacks ==")
    for n in (6, 7):
        c = cached_census(n)
        print(f"n={n} max_by_t={c['max_by_t']}")
        print(f"n={n} min_by_t={c['min_by_t']}")
        print(f"n={n} count_by_t={c['count_by_t']}")


def table3_formula_circulant():
    print("\n== 3. Closed form vs best circulant (shift s=n-2) ==")
    for n in range(3, 16):
        circ = abs(connection_integer(circulant_extra(n, n - 2)))
        f = formula_max(n)
        print(f"n={n} formula={f} circulant={circ} "
              f"ratio={circ / f:.4f} log2(formula)/n="
              f"{math.log2(f) / n:.4f} formula/3^n={f / 3 ** n:.4f}")


def table4_local_search():
    print("\n== 4. Local search for max |q|, n=8..12 (seed 1) ==")
    for n in range(8, 13):
        best, extra = local_search_max(n, iters=40000, seed=1)
        print(f"n={n} found={best} formula={formula_max(n)} "
              f"ratio={best / formula_max(n):.4f} extra={extra}")


def table5_hadamard():
    print("\n== 5. Hadamard slack at the census maximum ==")
    for n in range(2, 8):
        c = cached_census(n)
        e = c["argmax"][0]
        bound = math.sqrt(hadamard_bound_sq(e))
        print(f"n={n} max|q|={c['max_abs_q']} bound={bound:.2f} "
              f"ratio={c['max_abs_q'] / bound:.4f} "
              f"t={num_extra(e)} diag={num_diagonal_extra(e)}")


def table6_distribution():
    print("\n== 6. Distribution of q over the census ==")
    for n in range(2, 8):
        c = cached_census(n)
        print(f"n={n} mean|q|={float(c['mean_abs_q']):.2f} "
              f"|q|=1: {c['count_abs_q_1']}/{c['count']} "
              f"prime|q|: {c['count_prime_abs_q']}/{c['count']} "
              f"signs={dict(c['sign_counts'])}")


def table7_dynamics():
    print("\n== 7. State dynamics: cycles vs order of 2 mod |q| ==")
    for n in range(2, 6):
        total = 0
        divide_ok = 0
        max_is_order = 0
        champ = None
        fixed_dist = Counter()
        transient_max = 0
        for e in configs(n):
            q = abs(connection_integer(e))
            order = order_of_2_mod(q)
            cs = cycle_structure(e)
            total += 1
            if all(order % length == 0
                   for length in cs["cycle_lengths"] if length > 1):
                divide_ok += 1
            if max(cs["cycle_lengths"]) == order:
                max_is_order += 1
            fixed_dist[cs["cycle_lengths"].count(1)] += 1
            transient_max = max(transient_max, cs["max_transient"])
            cand = (max(cs["cycle_lengths"]), q, e)
            if champ is None or cand[0] > champ[0]:
                champ = cand
        print(f"n={n} configs={total} cycle|order {divide_ok}/{total} "
              f"maxcycle=order {max_is_order}/{total} "
              f"period champ: cycle={champ[0]} |q|={champ[1]} "
              f"extra={champ[2]} max_transient={transient_max} "
              f"fixed_points={dict(sorted(fixed_dist.items()))}")

    e6 = (-1, 5, 4, 1, 2, 3)
    cs6 = cycle_structure(e6)
    print(f"n=6 period champion extra={e6} |q|="
          f"{abs(connection_integer(e6))} cycles={cs6['cycle_lengths']} "
          f"order={order_of_2_mod(abs(connection_integer(e6)))}")


def table8_relaxations():
    print("\n== 8. Relaxing the hardware constraints: max |q| ==")
    for mode in ("ring", "fanout3", "overlap"):
        vals = [max_abs_q_relaxed(n, mode) for n in range(2, 7)]
        print(f"{mode}: n=2..6 -> {vals}")
    vals = [max_abs_q_relaxed(n, "no_ring") for n in range(2, 6)]
    print(f"no_ring: n=2..5 -> {vals}")


def table9_expansion():
    print("\n== 9. Principal-minor expansion of extremal configs ==")
    for n in range(3, 8):
        c = cached_census(n)
        e = c["argmax"][0]
        terms = principal_minor_terms(e)
        by_size = Counter(len(s) for s, _ in terms)
        det_vals = Counter(d for _, d in terms)
        print(f"n={n} extra={e} q={connection_integer(e)} "
              f"nonzero minors={len(terms)}/{2 ** n - 1} "
              f"by_size={dict(sorted(by_size.items()))} "
              f"det_values={dict(sorted(det_vals.items()))}")


def table10_random():
    print("\n== 10. Random configurations vs the maximum ==")
    rng = random.Random(42)
    for n in (10, 20, 40):
        vals = [abs(connection_integer(random_extra(n, rng)))
                for _ in range(300)]
        vals.sort()
        print(f"n={n} median|q|={vals[len(vals) // 2]} "
              f"max_sample={vals[-1]} formula_max={formula_max(n)} "
              f"median^(1/n)={vals[len(vals) // 2] ** (1 / n):.4f}")


def main():
    start = time.time()
    table1_census()
    table2_by_t()
    table3_formula_circulant()
    table4_local_search()
    table5_hadamard()
    table6_distribution()
    table7_dynamics()
    table8_relaxations()
    table9_expansion()
    table10_random()
    print(f"\ntotal {time.time() - start:.1f}s")


if __name__ == "__main__":
    main()
