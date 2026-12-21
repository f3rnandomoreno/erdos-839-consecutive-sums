"""Recompute the worked block and audit the product selection with exact arithmetic.

All four blocks use the genuine p=3, d=16 packet parameters. Centre runs
partition the P offsets into intervals on which each rank is undefined or
equals the offset plus a constant. This enumerates every possible match
without iterating through P individual offsets. No imports from other checks.
"""

from collections import Counter
from fractions import Fraction
from itertools import pairwise, product

p, d = 3, 16
P, T = p**d, p**(d//4)
Q, V = T**3, T//p
L, M = 2*Q+1, 2*Q+V
W = P - (L-1)*(T//8)
U = tuple(range((T+31)//32, T//16+1))
assert U == (3, 4, 5)
assert (P, W, V, M) == (43046721, 32417901, 27, 1062909)


def schedule(phase, u):
    """No forbidden sites. Select the ceil(i*a/v)-th position for i=1..v."""
    starts = list(range(phase*V, P-L+1, M))
    n1 = len(starts)//2
    selected = []
    for pos, size, count in ((0, n1, u), (n1, len(starts)-n1, T//8-u)):
        for i in range(1, count+1):
            selected.append(pos+(i*size+count-1)//count)
    return selected, [starts[j-1] for j in selected]


def centre_runs(block_number, phase, u):
    """Walk the packet list, merging consecutive singletons into a run.

    Return half-open intervals (lo, hi, shift). Each included offset s
    in the run is a centre of rank s + shift. Omitted offsets have no rank.
    """
    left = 13 + block_number*P
    runs = []
    cursor, rank = 0, 1
    for start in schedule(phase, u)[1]:
        a = left+start
        total = L*(1+p*(a+Q))
        representative = a+2*Q//p
        assert (total - (1+p*representative)) % P == 0
        assert cursor <= start and start+L <= P
        if cursor < start:
            runs.append((cursor, start, rank-cursor))
            rank += start-cursor
        runs.append((start+Q, start+Q+1, rank-start-Q))
        rank += 1
        cursor = start+L
    if cursor < P:
        runs.append((cursor, P, rank-cursor))
    assert rank+P-cursor == W+1
    return runs


def common_runs(block_number, phase):
    runs = {u: centre_runs(block_number, phase, u) for u in U}
    boundaries = sorted({0, P} | {b for row in runs.values()
                                   for lo, hi, _ in row for b in (lo, hi)})
    atoms = []
    for lo, hi in pairwise(boundaries):
        shifts = {}
        for u, row in runs.items():
            for a, b, delta in row:
                if a <= lo and hi <= b:
                    assert u not in shifts
                    shifts[u] = delta
        atoms.append((lo, hi, shifts))
    return atoms


def largest_weight(shifts):
    return max(Counter(shifts.values()).values(), default=0)


def rank_mass(atoms):
    numerator = sum((hi-lo)*largest_weight(shifts) for lo, hi, shifts in atoms)
    return Fraction(numerator, len(U))


def worked_example():
    atoms = common_runs(0, 0)
    assert [schedule(0, u)[0] for u in U] == [
        [7, 14, 20, 23, 26, 29, 32, 35, 38, 40],
        [5, 10, 15, 20, 24, 27, 30, 34, 37, 40],
        [4, 8, 12, 16, 20, 24, 28, 32, 36, 40],
    ]

    def numerator(a, b):
        weights = {largest_weight(shifts) for lo, hi, shifts in atoms
                   if max(a, lo) < min(b, hi)}
        assert len(weights) == 1
        return weights.pop()

    rows = [[], [], []]
    for j in range(40):
        start = j*M
        side = numerator(start, start+Q)
        assert side == numerator(start+Q+1, start+L)
        rows[0].append(side)
        rows[1].append(numerator(start+Q, start+Q+1))
        rows[2].append(numerator(start+L, start+M))
    assert numerator(40*M, P) == 3
    assert P-40*M == 530361
    print("hand: numerators over 3 for the forty periods")
    for row, name, digits in zip(rows, ("side", "middle", "gap"), (
            "3332122221 2111111110 1111111111 2121221230",
            "3332122221 2111111111 1111111111 2121221233",
            "3332223222 2112211111 1121122122 2222322333")):
        actual = " ".join("".join(map(str, row[j:j+10])) for j in range(0, 40, 10))
        assert actual == digits
        print(f"{name}: {actual} sum={sum(row)}")
    a, b, c = map(sum, rows)
    mass = Fraction((L-1)*a+b+26*c+3*(P-40*M), 3)
    assert mass == rank_mass(atoms) == 20725798
    print(f"hand: A={mass} w={W}")
    return atoms


def match_counts(start, end, distance):
    """For all U values count matches by string length, using ordered ranks."""
    pairs = {(v, u): Counter() for v, u in product(U, repeat=2)}
    for lo1, hi1, shifts1 in start:
        for lo2, hi2, shifts2 in end:
            size = min(hi1, hi2)-max(lo1, lo2)
            if size <= 0:
                continue
            for v, delta1 in shifts1.items():
                for u, delta2 in shifts2.items():
                    k = distance*W + delta2-delta1 + 1
                    assert 2 <= k <= (distance+1)*W and (k-1) % Q == 0
                    pairs[v, u][k] += size
    return pairs


def check_selection(first):
    # Physical blocks 1, 4, 5 are skipped. The last phase leaves 39 candidates.
    layout = [(0, 0), (2, 1), (3, 7), (6, 22000)]
    blocks = [first] + [common_runs(i, j) for i, j in layout[1:]]
    m = len(blocks)
    masses = list(map(rank_mass, blocks))
    counts = {(i, t): match_counts(blocks[i], blocks[t], t-i)
              for t in range(m) for i in range(t)}
    # All other lengths have Y_t=0 in every history and at every step.
    # Their factors are always <= 1, so we can omit these tests throughout.
    lengths = sorted({k for pair in counts.values() for row in pair.values() for k in row})
    tests = [(k, lo, hi) for k in lengths for lo in range(m) for hi in range(lo, m)]
    assert min(lengths) <= W < max(lengths)

    def advance(history, products):
        """Check each conditional mean and the combined mean at this history."""
        t = len(history)
        candidates = {u: [] for u in U}
        for (k, lo, hi), phi in zip(tests, products, strict=True):
            q = (k-1)//W
            starts = [i for i in range(lo, min(hi+1, t))]
            possible = [i for i in starts if t-i in (q, q+1)]
            y = {}
            for u in U:
                # Compute Y from ALL earlier starts first, then check D_t.
                y[u] = sum(counts[i, t][history[i], u][k] for i in starts)
                assert y[u] == sum(counts[i, t][history[i], u][k] for i in possible)
                assert 0 <= y[u] <= W
            budget = len(possible)*masses[t]
            assert Fraction(sum(y.values()), len(U)) <= budget
            for u in U:
                candidates[u].append(phi*(P+y[u])/(P+budget))
        totals = {u: sum(values) for u, values in candidates.items()}
        assert sum(totals.values()) <= len(U)*sum(products)
        best = min(U, key=totals.get)
        assert totals[best] <= sum(products)
        return candidates, best

    levels = {(): [Fraction(1) for _ in tests]}
    greedy = ()
    histories = 0
    for _ in range(m):
        next_level = {}
        chosen = None
        for history, products in levels.items():
            histories += 1
            cases, best = advance(history, products)
            for u in U:
                next_level[history+(u,)] = cases[u]
            if history == greedy:
                chosen = best
        assert chosen is not None
        greedy += (chosen,)
        levels = next_level
    selected = levels[greedy]
    assert max(selected) <= sum(selected) <= len(tests)
    assert len(levels) == len(U)**m
    print(f"selection: lengths={len(lengths)} ranges={m*(m+1)//2} "
          f"tests={len(tests)} histories={histories} complete={len(levels)}")
    print(f"selection: U={greedy} max_product={max(selected)}")

    # Control. Forcing a copied phase and U makes every rank match.
    same = match_counts(first, first, 1)
    for v in U:
        assert same[v, v][W+1] == W > masses[0]
        assert sum(same[v, u][W+1] for u in U) <= len(U)*masses[0]
    print(f"control: copied choice yields {W} > {masses[0]} at k={W+1}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_selection(worked_example())
