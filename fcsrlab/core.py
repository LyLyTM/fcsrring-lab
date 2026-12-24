"""Exact census for binary ring FCSRs with fan-out <= 2 and
critical-path length <= 1, and their connection integers.

Model (defined explicitly by this lab; see README for provenance).
There are ``n`` main register cells arranged in a ring.  Cell ``i``
always receives the output of cell ``i-1 mod n`` (the ring shift).
In addition each cell may receive at most one *extra* feedback input
(critical path <= 1: the adder of a cell sums at most two register
outputs plus its carry), and each cell output may feed at most one
extra input besides the ring shift (fan-out <= 2).  A configuration is
therefore a tuple ``extra`` of length ``n`` where ``extra[i]`` is the
index of the extra input of cell ``i`` or ``-1`` for none, the values
``extra[i] >= 0`` are pairwise distinct, and ``extra[i] != i-1 mod n``
(the extra input is not the ring input again).

With ``P`` the cyclic shift matrix (``P[i][i-1] = 1``) and ``B`` the
0-1 matrix of extra feedbacks (``B[i][extra[i]] = 1``), the adjacency
matrix is ``A = P + B`` and the connection integer is

    q = det(I - 2A).

This is the standard 2-adic analogue of the characteristic polynomial
of a ring register: replacing the indeterminate by ``1/2``.  Note
``q`` is always odd, because ``I - 2A`` is congruent to ``I`` modulo 2.

Everything is exact integer arithmetic (Bareiss fraction-free
elimination).  Standard library only, deterministic seeds.
"""

from collections import Counter
from fractions import Fraction
import math
import random


# ----------------------------------------------------------------------
# Exact linear algebra
# ----------------------------------------------------------------------

def bareiss_det(matrix):
    """Exact determinant of an integer matrix (Bareiss algorithm)."""
    n = len(matrix)
    if n == 0:
        return 1
    m = [list(row) for row in matrix]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if m[k][k] == 0:
            swap = None
            for i in range(k + 1, n):
                if m[i][k] != 0:
                    swap = i
                    break
            if swap is None:
                return 0
            m[k], m[swap] = m[swap], m[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) // prev
            m[i][k] = 0
        prev = m[k][k]
    return sign * m[n - 1][n - 1]


# ----------------------------------------------------------------------
# Configurations
# ----------------------------------------------------------------------

def validate_extra(extra):
    """Raise ValueError unless ``extra`` is a legal configuration."""
    n = len(extra)
    if n < 2:
        raise ValueError("need at least 2 cells")
    seen = set()
    for i, j in enumerate(extra):
        if j == -1:
            continue
        if not 0 <= j < n:
            raise ValueError("extra index out of range")
        if j == (i - 1) % n:
            raise ValueError("extra input duplicates the ring input")
        if j in seen:
            raise ValueError("fan-out exceeded: extra input reused")
        seen.add(j)
    return True


def configs(n):
    """Yield every legal configuration of ``n`` cells (tuples)."""
    extra = []
    used = set()

    def rec(i):
        if i == n:
            yield tuple(extra)
            return
        extra.append(-1)
        yield from rec(i + 1)
        extra.pop()
        for j in range(n):
            if j == (i - 1) % n or j in used:
                continue
            extra.append(j)
            used.add(j)
            yield from rec(i + 1)
            used.discard(j)
            extra.pop()

    yield from rec(0)


def count_configs(n):
    """Number of configurations, by inclusion-exclusion.

    Partial permutations of an ``n x n`` board avoiding the ``n`` ring
    cells (one forbidden cell in each row and column): choose ``k`` of
    the forbidden cells to force, then count unrestricted partial
    permutations of the remaining ``(n-k) x (n-k)`` board.
    """
    def partial_perms(m):
        return sum(math.comb(m, t) ** 2 * math.factorial(t)
                   for t in range(m + 1))

    return sum((-1) ** k * math.comb(n, k) * partial_perms(n - k)
               for k in range(n + 1))


def adjacency(extra):
    """The 0-1 adjacency matrix ``A = P + B``."""
    n = len(extra)
    a = [[0] * n for _ in range(n)]
    for i in range(n):
        a[i][(i - 1) % n] = 1
        if extra[i] >= 0:
            a[i][extra[i]] = 1
    return a


def connection_integer(extra):
    """``q = det(I - 2A)`` for a configuration."""
    n = len(extra)
    a = adjacency(extra)
    return bareiss_det([[(1 if i == j else 0) - 2 * a[i][j]
                         for j in range(n)] for i in range(n)])


def num_extra(extra):
    return sum(1 for j in extra if j >= 0)


def num_diagonal_extra(extra):
    return sum(1 for i, j in enumerate(extra) if j == i)


def rotate(extra, r):
    """Rotate cell indices by ``r``; the connection integer is kept."""
    n = len(extra)
    out = [-1] * n
    for i, j in enumerate(extra):
        out[(i + r) % n] = -1 if j < 0 else (j + r) % n
    return tuple(out)


def circulant_extra(n, s):
    """Configuration where every cell ``i`` also reads cell ``i+s``."""
    if s % n == n - 1:
        raise ValueError("s = -1 is the ring shift itself")
    return tuple((i + s) % n for i in range(n))


# ----------------------------------------------------------------------
# Extremal values claimed in the abstract (for comparison only)
# ----------------------------------------------------------------------

def formula_max(n):
    """Maximum ``|q|`` from the abstract's closed form.

    The abstract states: maximum 5 for ``n = 2``, 1263 for ``n = 7``,
    and for ``n = 3k, 3k+1, 3k+2`` (``k >= 1``) respectively
    ``24^k - (-3)^k``, ``2*24^k - (-3)^k`` and
    ``152*24^(k-1) + 31*(-3)^(k-1)``.  The census in this lab shows
    the closed form already matches at ``n = 3, 4, 5, 6`` while
    ``n = 7`` exceeds it (1263 > 1143), so this function returns the
    closed-form value for every ``n >= 3`` and the stated value 5 at
    ``n = 2``; compare with :func:`census` for the true small values.
    """
    if n == 2:
        return 5
    k, r = divmod(n, 3)
    if r == 0:
        return 24 ** k - (-3) ** k
    if r == 1:
        return 2 * 24 ** k - (-3) ** k
    return 152 * 24 ** (k - 1) + 31 * (-3) ** (k - 1)


def hadamard_bound_sq(extra):
    """Squared Hadamard bound for ``|q|`` from the row norms of I-2A.

    A row whose extra input is absent or diagonal has squared norm
    ``1 + 4 = 5``; a row with an off-diagonal extra input has squared
    norm ``1 + 4 + 4 = 9``.  Hence ``q^2 <= 5^a * 9^b`` where ``b``
    counts off-diagonal extra inputs and ``a = n - b``.
    """
    n = len(extra)
    b = sum(1 for i, j in enumerate(extra) if j >= 0 and j != i)
    return 5 ** (n - b) * 9 ** b


# ----------------------------------------------------------------------
# Census
# ----------------------------------------------------------------------

def is_prime(m):
    m = abs(m)
    if m < 2:
        return False
    if m % 2 == 0:
        return m == 2
    d = 3
    while d * d <= m:
        if m % d == 0:
            return False
        d += 2
    return True


def census(n):
    """Full census of configurations of ``n`` cells (``n <= 7`` sane)."""
    rows = [(e, connection_integer(e)) for e in configs(n)]
    absq = [abs(q) for _, q in rows]
    mx, mn = max(absq), min(absq)
    by_t = {}
    for e, q in rows:
        by_t.setdefault(num_extra(e), []).append(abs(q))
    return {
        "n": n,
        "count": len(rows),
        "distinct_q": len({q for _, q in rows}),
        "max_abs_q": mx,
        "min_abs_q": mn,
        "argmax": [e for e, q in rows if abs(q) == mx],
        "argmin": [e for e, q in rows if abs(q) == mn],
        "mean_abs_q": Fraction(sum(absq), len(absq)),
        "count_abs_q_1": sum(1 for v in absq if v == 1),
        "count_prime_abs_q": sum(1 for v in absq if is_prime(v)),
        "sign_counts": Counter((q > 0) - (q < 0) for _, q in rows),
        "max_by_t": {t: max(v) for t, v in sorted(by_t.items())},
        "min_by_t": {t: min(v) for t, v in sorted(by_t.items())},
        "count_by_t": {t: len(v) for t, v in sorted(by_t.items())},
    }


# ----------------------------------------------------------------------
# Principal-minor expansion  det(I - 2A) = sum_S (-2)^|S| det(A[S, S])
# ----------------------------------------------------------------------

def principal_minor_terms(extra):
    """List of ``(subset, det A[S,S])`` with nonzero minor, S nonempty."""
    n = len(extra)
    a = adjacency(extra)
    terms = []
    for mask in range(1, 1 << n):
        idx = [i for i in range(n) if mask >> i & 1]
        d = bareiss_det([[a[i][j] for j in idx] for i in idx])
        if d != 0:
            terms.append((tuple(idx), d))
    return terms


def expansion_value(extra):
    """Recompute ``q`` from the principal-minor expansion."""
    return 1 + sum((-2) ** len(s) * d
                   for s, d in principal_minor_terms(extra))


# ----------------------------------------------------------------------
# State dynamics: bits + carries
# ----------------------------------------------------------------------

def step_state(extra, state):
    """One clock tick.  ``state = (bits, carries)``, tuples of 0/1.

    Cell ``i`` forms ``sigma = a[i-1] + (a[extra[i]] or 0) + carry[i]``
    (at most 3), emits ``sigma mod 2`` as its new bit and keeps
    ``sigma // 2`` (0 or 1) as its new carry.
    """
    bits, carries = state
    n = len(extra)
    new_bits = []
    new_carries = []
    for i in range(n):
        sigma = bits[i - 1] + carries[i]
        if extra[i] >= 0:
            sigma += bits[extra[i]]
        new_bits.append(sigma & 1)
        new_carries.append(sigma // 2)
    return (tuple(new_bits), tuple(new_carries))


def cycle_structure(extra):
    """Cycle decomposition of the full state graph (``2^(2n)`` states).

    Returns cycle lengths, the number of cyclic states, the maximum
    and mean transient length (steps to reach a cycle), and basin
    sizes per cycle.  States are encoded as integers
    ``bits | carries << n`` internally for speed; the transition is
    exactly :func:`step_state`.
    """
    n = len(extra)
    total = 1 << (2 * n)
    nxt = [0] * total
    for state in range(total):
        bits = state & ((1 << n) - 1)
        carries = state >> n
        new_bits = 0
        new_carries = 0
        for i in range(n):
            sigma = ((bits >> ((i - 1) % n)) & 1) + ((carries >> i) & 1)
            if extra[i] >= 0:
                sigma += (bits >> extra[i]) & 1
            if sigma & 1:
                new_bits |= 1 << i
            if sigma >= 2:
                new_carries |= 1 << i
        nxt[state] = new_bits | (new_carries << n)
    state = [0] * total      # 0 unvisited, 1 in stack, 2 done
    depth = [0] * total      # transient length to its cycle
    cycle_id = [-1] * total
    cycles = []
    for start in range(total):
        if state[start]:
            continue
        path = []
        pos = {}
        cur = start
        while state[cur] == 0:
            state[cur] = 1
            pos[cur] = len(path)
            path.append(cur)
            cur = nxt[cur]
        if state[cur] == 1 and cur in pos:
            cyc = path[pos[cur]:]
            cid = len(cycles)
            cycles.append(cyc)
            for node in cyc:
                cycle_id[node] = cid
                depth[node] = 0
            rest = path[:pos[cur]]
        else:
            rest = path
        for node in reversed(rest):
            depth[node] = depth[nxt[node]] + 1
            cycle_id[node] = cycle_id[nxt[node]]
        for node in path:
            state[node] = 2
    basins = Counter(cycle_id)
    return {
        "cycle_lengths": sorted(len(c) for c in cycles),
        "num_cycles": len(cycles),
        "cyclic_states": sum(len(c) for c in cycles),
        "total_states": total,
        "max_transient": max(depth),
        "mean_transient": Fraction(sum(depth), total),
        "basin_sizes": sorted(basins.values()),
    }


def order_of_2_mod(m):
    """Multiplicative order of 2 modulo odd ``m`` (1 if ``m == 1``)."""
    m = abs(m)
    if m == 1:
        return 1
    if m % 2 == 0:
        raise ValueError("modulus must be odd")
    v = 1
    for k in range(1, 4 * m + 10):
        v = (v * 2) % m
        if v == 1:
            return k
    raise ArithmeticError("order not found")


# ----------------------------------------------------------------------
# Search beyond census range
# ----------------------------------------------------------------------

def random_extra(n, rng):
    """Uniform-ish random configuration: random partial permutation."""
    rows = list(range(n))
    cols = list(range(n))
    rng.shuffle(rows)
    rng.shuffle(cols)
    extra = [-1] * n
    for i, j in zip(rows, cols):
        if j != (i - 1) % n and rng.random() < 0.85:
            extra[i] = j
    return tuple(extra)


def local_search_max(n, iters=40000, seed=1):
    """Deterministic hill climbing for large ``|q|`` at size ``n``.

    Moves: reassign one row's extra input to a free column (or none),
    or swap the extra inputs of two rows.  Starts from the best
    circulant configuration.  Returns ``(best_abs_q, extra)``.
    """
    rng = random.Random(seed)
    best_s = max((s for s in range(n) if s != n - 1),
                 key=lambda s: abs(connection_integer(
                     circulant_extra(n, s))))
    extra = list(circulant_extra(n, best_s))
    cur = abs(connection_integer(tuple(extra)))
    best = (cur, tuple(extra))
    for _ in range(iters):
        cand = extra[:]
        if rng.random() < 0.5:
            i = rng.randrange(n)
            used = {x for x in cand if x >= 0}
            used.discard(cand[i])
            opts = [j for j in range(n)
                    if j not in used and j != (i - 1) % n] + [-1]
            cand[i] = rng.choice(opts)
        else:
            i, j = rng.sample(range(n), 2)
            cand[i], cand[j] = cand[j], cand[i]
            if cand[i] == (i - 1) % n or cand[j] == (j - 1) % n:
                continue
        v = abs(connection_integer(tuple(cand)))
        if v >= cur or rng.random() < 0.001:
            extra, cur = cand, v
            if v > best[0]:
                best = (v, tuple(cand))
    return best


# ----------------------------------------------------------------------
# Relaxations of the hardware constraints (small n, exact census)
# ----------------------------------------------------------------------

def _det_i_minus_2a(a):
    n = len(a)
    return bareiss_det([[(1 if i == j else 0) - 2 * a[i][j]
                         for j in range(n)] for i in range(n)])


def max_abs_q_relaxed(n, mode):
    """Maximum ``|det(I - 2A)|`` under a relaxed constraint set.

    Modes:
    - ``"ring"``: the lab model (shift + partial permutation extra).
    - ``"fanout3"``: shift + extra with row sum <= 1, column sum <= 2
      (each output feeds the ring plus up to two extra inputs).
    - ``"overlap"``: shift + partial permutation extra that may reuse
      the ring cell, so ``A`` may contain a 2 (double feed).
    - ``"no_ring"``: arbitrary binary ``A`` with row and column sums
      <= 2 (no distinguished ring shift).
    """
    best = 0
    if mode == "ring":
        for e in configs(n):
            best = max(best, abs(connection_integer(e)))
        return best
    if mode in ("fanout3", "overlap"):
        extra = []
        col_use = [0] * n
        col_cap = 2 if mode == "fanout3" else 1

        def rec(i):
            nonlocal best
            if i == n:
                a = [[0] * n for _ in range(n)]
                for r in range(n):
                    a[r][(r - 1) % n] += 1
                    if extra[r] >= 0:
                        a[r][extra[r]] += 1
                best = max(best, abs(_det_i_minus_2a(a)))
                return
            extra.append(-1)
            rec(i + 1)
            extra.pop()
            for j in range(n):
                if col_use[j] >= col_cap:
                    continue
                if mode == "fanout3" and j == (i - 1) % n:
                    continue
                extra.append(j)
                col_use[j] += 1
                rec(i + 1)
                col_use[j] -= 1
                extra.pop()

        rec(0)
        return best
    if mode == "no_ring":
        row_options = []
        for mask in range(1 << n):
            if bin(mask).count("1") <= 2:
                row_options.append(mask)
        col_use = [0] * n
        rows = []

        def rec(i):
            nonlocal best
            if i == n:
                a = [[(rows[r] >> c) & 1 for c in range(n)]
                     for r in range(n)]
                best = max(best, abs(_det_i_minus_2a(a)))
                return
            for mask in row_options:
                cols = [c for c in range(n) if mask >> c & 1]
                if any(col_use[c] >= 2 for c in cols):
                    continue
                for c in cols:
                    col_use[c] += 1
                rows.append(mask)
                rec(i + 1)
                rows.pop()
                for c in cols:
                    col_use[c] -= 1

        rec(0)
        return best
    raise ValueError("unknown mode: %r" % (mode,))
