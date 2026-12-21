"""Exact finite checks for the variable-rank construction in uniform.tex.

Run with Python 3.10+ and assertions enabled. No randomness or external packages.
The finite checks do not replace the probabilistic or asymptotic arguments.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import accumulate


@dataclass(frozen=True)
class Parameters:
    p: int
    d: int

    def __post_init__(self):
        assert self.d >= 8 and self.d & (self.d - 1) == 0
        T = self.p ** (self.d // 4)
        Q, P, V = T**3, T**4, T // self.p
        L = 2 * Q + 1
        constant = L * (L - 1) // 2 + 2 * Q // self.p
        c = constant % Q
        a0 = ((c - constant) // Q * pow(2, -1, V)) % V
        for key in ("T", "Q", "P", "V", "L", "c", "a0"):
            object.__setattr__(self, key, locals()[key])

    def g(self, n):
        return self.p * n + 1

    def layout(self, left, j):
        period = self.L + self.V - 1
        assert 0 <= j < period // self.V
        first = left + (self.a0 + j * self.V - left) % period
        return range(first, left + self.P - self.L + 1, period)

    def verify_packet(self, a):
        # The exact arithmetic-series sum gives an independent congruence test.
        total = self.L * (self.g(a) + self.g(a + self.L - 1)) // 2
        assert (total - self.g(a + self.c)) % self.P == 0
        assert 0 <= self.c < self.L


def test_layouts():
    """Enumerate all residue offsets and all layouts for p=3, d=8."""
    z = Parameters(3, 8)
    period = z.L + z.V - 1
    gap, representative = Counter(), Counter()
    for j in range(period // z.V):
        a = z.a0 + j * z.V
        z.verify_packet(a)
        representative[(a + z.c) % period] += 1
        for t in range(z.L, period):
            gap[(a + t) % period] += 1
    assert max(gap.values()) == max(representative.values()) == 1
    prefix = list(accumulate((z.g(x) for x in range(2*z.P)), initial=0))
    for a in range(z.P):
        works = (z.L * z.g(a + z.Q) - z.g(a + z.c)) % z.P == 0
        assert works == (a % z.V == z.a0)
        assert (prefix[a+z.P] - prefix[a]) % z.P == 0
    print(f"packets: P={z.P} starts={z.P // z.V} layouts={period // z.V} c={z.c}")


def chosen(n, v):
    """The floor rule, using integers only."""
    return {j for j in range(n) if (j + 1) * v // n > j * v // n}


def test_discards():
    """Five full blocks, using an explicit origin and fixed candidate phases."""
    z = Parameters(3, 32)
    decisions = []
    for i in range(5):
        left = 137 + i*z.P
        starts = z.layout(left, 17+i)
        a = starts[10]
        forbidden = (
            {left+7},
            {a+z.L},
            {a+z.c},
            set(range(a+1, a+2+z.T//100)),
            {a+1, a+2, starts[19]+z.Q, starts[97]+z.Q},
        )[i]
        if len(forbidden) > z.T//100:
            decisions.append("heavy")
            continue
        if any(min(r-left, left+z.P-1-r) <= z.L for r in forbidden):
            decisions.append("end")
            continue
        mandatory = {j for j, b in enumerate(starts)
                     if any(b <= r < b+z.L for r in forbidden)}
        if any(not any(starts[j] <= r < starts[j]+z.L for j in mandatory)
               for r in forbidden):
            decisions.append("gap")
            continue
        if any(starts[j]+z.c in forbidden for j in mandatory):
            decisions.append("representative")
            continue
        decisions.append("survives")
        assert mandatory == {10, 19, 97}
        optional = [j for j in range(len(starts)) if j not in mandatory]
        n1, n2 = len(optional)//2, len(optional)-len(optional)//2
        h = z.T//8-len(mandatory)
        for u in range((z.T+31)//32, z.T//16+1):
            indices = chosen(n1, u) | {n1+j for j in chosen(n2, h-u)}
            used = mandatory | {optional[j] for j in indices}
            assert z.P - len(used)*(z.L-1) == z.P - 2*z.Q*(z.T//8)
            for r in forbidden:
                assert any(starts[j] <= r < starts[j]+z.L and r != starts[j]+z.c
                           for j in used)
    assert decisions == ["end", "gap", "representative", "heavy", "survives"]
    print("discards:", ", ".join(decisions))


def test_rank_law(d, compulsory_count):
    """Sum max_i Pr(rank(s)=i) exactly by processing whole runs of sites.

    All uncompressed offsets of the same candidate have rank s+1-2Qj
    where j counts previous compressions. At a compressed centre one gets
    s+1-Q-2Qj instead. These two types of rank cannot agree.
    """
    z = Parameters(3, d)
    left = 1234567
    starts = list(z.layout(left, 1))
    for a in starts:
        z.verify_packet(a)
    mandatory = chosen(len(starts), compulsory_count)
    assert len(mandatory) <= z.T // 100
    optional = [i for i in range(len(starts)) if i not in mandatory]
    n = len(optional)
    n1, n2 = n // 2, n - n // 2
    h = z.T // 8 - len(mandatory)
    options = []
    for u in range((z.T + 31) // 32, z.T // 16 + 1):
        assert 0 <= u <= n1 and 0 <= h-u <= n2
        positions = chosen(n1, u) | {n1 + j for j in chosen(n2, h-u)}
        mask = mandatory | {optional[j] for j in positions}
        assert len(mask) == z.T // 8
        options.append(mask)

    # Count the exact atoms without expanding P sites (P can exceed 10^15).
    assert len(options) >= 2
    denom = len(options)
    before = [0] * denom
    first = left
    numerator = 0
    for i, a in enumerate(starts):
        gap = a - first
        assert gap >= 0
        numerator += gap * max(Counter(before).values())
        singleton, collapsed = Counter(), Counter()
        for u, mask in enumerate(options):
            if i in mask:
                collapsed[before[u]] += 1
                before[u] += 1
            else:
                singleton[before[u]] += 1
        s = max(singleton.values(), default=0)
        c = max(collapsed.values(), default=0)
        numerator += (z.L - 1) * s + max(s, c)
        first = a + z.L
    assert set(before) == {z.T // 8}
    numerator += (left + z.P - first) * denom
    w = z.P - 2 * z.Q * (z.T // 8)
    atom_ratio = Fraction(numerator, denom * w)
    assert 0 < atom_ratio < 1  # With deterministic ranks it would equal one.
    print(f"ranks: T={z.T} compulsory={len(mandatory)} choices={denom} "
          f"atom_sum/w={atom_ratio} ({float(atom_ratio):.6f})")


def build_cell(z, left, packet_start, blocks=4, discarded=()):
    """Return all (representative, centre, packet length) triples for a small cell."""
    out = []
    for i in range(blocks):
        if i in discarded:
            continue
        lo = left + i * z.P
        a = packet_start + i * z.P
        z.verify_packet(a)
        assert lo <= a <= lo + z.P - z.L
        out.extend((n, n, 1) for n in range(lo, a))
        out.append((a + z.c, a + z.Q, z.L))
        out.extend((n, n, 1) for n in range(a + z.L, lo + z.P))
    return out


def matching_strings(z, cell):
    """Enumerate all pairs of distinct endpoints equal in centre residue."""
    previous = defaultdict(list)
    sums = list(accumulate((z.g(r) for r, _, _ in cell), initial=0))
    for j, (_, centre, length) in enumerate(cell):
        for i in previous[centre % z.P]:
            _, start, initial_length = cell[i]
            total = sums[j+1] - sums[i]
            # The centres give the midpoint only for equal packet lengths.
            lo, hi = start - initial_length // 2, centre + length // 2
            span = hi - lo + 1
            assert (total - span * (z.g(hi) + z.g(lo)) // 2) % z.P == 0
            k = j - i + 1
            assert (k-1) % z.Q == 0
            assert (total-1) % z.p == 0
            yield i, j, (total-1) // z.p
        previous[centre % z.P].append(j)


def encoded(z, cells):
    # Full residues are used as toy colours. We do not test the asymptotic
    # palette bound by brute force.
    labels = [None]
    values = []
    for phase, cell in enumerate(cells):
        for r, x, length in cell:
            values.append(z.g(r))
            labels.append((phase % 2, length, x % z.P))
    labels.append(None)
    assert all(x < y for x, y in zip(values, values[1:]))
    records = [(i % 2, a, b) for i, (a, b) in enumerate(zip(labels, labels[1:]))]
    ids = {r: i for i, r in enumerate(dict.fromkeys(records))}
    m = len(ids)
    codes = [2*m*m*ids[r] + ids[r]**2 for r in records]
    return [32*m**3*v + codes[i+1]-codes[i] for i, v in enumerate(values)]


def test_forbidden():
    z = Parameters(3, 8)
    left = 10**11
    starts = list(z.layout(left, 3))
    # A repeated template gives a long collision surviving the prefix code.
    first = build_cell(z, left, starts[-1], 8)
    middle = build_cell(z, left + 10*z.P, starts[-1] + 10*z.P)
    w = z.P - 2*z.Q
    i = starts[0] + z.Q - left
    j = i + 2*z.p*w
    n = (sum(z.g(r) for r, _, _ in first[i:j+1]) - 1) // z.p
    shift = n - first[i][0]
    assert shift % z.P == 0
    lo = left + shift
    uncorrected = build_cell(z, lo, starts[-1] + shift, 1)
    sequence = encoded(z, [first, middle, uncorrected])
    assert sum(sequence[i:j+1]) == sequence[len(first)+len(middle)+i]

    # Rebuild after imposing the forbidden-target rule. A different candidate
    # packet compresses the offending site. The code is recalculated from scratch.
    forbidden = {t for c in (first, middle) for _, _, t in matching_strings(z, c)
                 if lo <= t < lo + z.P}
    assert forbidden == {n}
    repaired = build_cell(z, lo, starts[0] + shift, 1)
    assert not forbidden.intersection(r for r, _, _ in repaired)
    sequence = encoded(z, [first, middle, repaired])
    assert sum(sequence[i:j+1]) not in sequence
    # Include two discarded full blocks in the congruence test.
    sparse = build_cell(z, left, starts[-1], 6, (1, 4))
    pairs = sum(1 for _ in matching_strings(z, sparse))
    assert pairs == 6*w
    # Change masks across two blocks. Both orientations of a mixed pair occur.
    different = (build_cell(z, left, starts[-1], 1)
                 + build_cell(z, left+z.P, starts[0]+z.P, 1))
    types = Counter((different[a][2], different[b][2])
                    for a, b, _ in matching_strings(z, different))
    assert types[(1, z.L)] == types[(z.L, 1)] == 1
    assert types[(1, 1)] == z.P - 2*z.L
    print(f"control: length={j-i+1} omitted_site={n} collision_before=1 "
          f"same_sum_after=0 pairs_with_discards={pairs} mixed_pairs=2")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    test_layouts()
    test_discards()
    test_rank_law(16, 0)
    test_rank_law(32, 63)
    test_forbidden()
