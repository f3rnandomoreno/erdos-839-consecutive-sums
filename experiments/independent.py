"""Independent integer checks for the two finite experiments."""

from bisect import bisect_left
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import accumulate, combinations


def packet_data(d):
    p = 3
    t = p ** (d // 4)
    q, modulus, v = t ** 3, t ** 4, t // p
    length = 2 * q + 1
    c = 2 * q // p
    a0, = [
        a for a in range(v)
        if (length * (p * (a + q) + 1) - (p * (a + c) + 1)) % modulus == 0
    ]
    return t, q, modulus, v, length, c, a0


def layouts(left, j, d):
    _, _, modulus, v, length, _, a0 = packet_data(d)
    period = length + v - 1
    anchor = a0 + j * v
    lower = (left - anchor + period - 1) // period
    upper = (left + modulus - length - anchor) // period
    return [anchor + k * period for k in range(lower, upper + 1)]


def check_layout():
    _, _, modulus, v, length, c, a0 = packet_data(8)
    period = length + v - 1
    prefix = list(accumulate((3 * a + 1 for a in range(2 * modulus)), initial=0))
    good = [
        a for a in range(modulus)
        if (prefix[a + length] - prefix[a] - (3 * (a + c) + 1)) % modulus == 0
    ]
    assert good == list(range(a0, modulus, v))
    assert all((prefix[a + modulus] - prefix[a]) % modulus == 0 for a in range(modulus))
    # Check every residue against all translates through the two residue masks.
    starts = list(range(a0, period, v))
    gap_hits = Counter((a - g) % period for a in starts for g in range(1, v))
    rep_hits = Counter((a + c) % period for a in starts)
    assert max(gap_hits.values()) == max(rep_hits.values()) == 1
    print(f"layout: {len(good)} allowable starts, {len(starts)} translations")


def evenly_spaced(xs, n):
    # jth increment is the first position whose floored count reaches j.
    return [xs[(j * len(xs) + n - 1) // n - 1] for j in range(1, n + 1)]


def check_ranks(d, mandatory_count):
    t, q, modulus, _, length, _, _ = packet_data(d)
    left = 1234567
    starts = layouts(left, 1, d)
    forced = set(evenly_spaced(starts, mandatory_count))
    optional = [a for a in starts if a not in forced]
    split = len(optional) // 2
    choices = range((t + 31) // 32, t // 16 + 1)
    events = defaultdict(Counter)

    def add_run(lo, hi, first_rank):
        if lo < hi:
            shift = first_rank - lo
            events[lo][shift] += 1
            events[hi][shift] -= 1

    for u in choices:
        packets = sorted(
            forced.union(
                evenly_spaced(optional[:split], u),
                evenly_spaced(optional[split:], t // 8 - mandatory_count - u),
            )
        )
        pos = left
        rank = 1
        for start in packets:
            add_run(pos, start, rank)
            rank += start - pos
            add_run(start + q, start + q + 1, rank)
            rank += 1
            pos = start + length
        add_run(pos, left + modulus, rank)
        assert rank + left + modulus - pos - 1 == modulus - 2 * q * (t // 8)

    active = Counter()
    numerator = 0
    last = left
    for site, changes in sorted(events.items()):
        numerator += (site - last) * max(active.values(), default=0)
        for shift, delta in changes.items():
            active[shift] += delta
            if not active[shift]:
                del active[shift]
        last = site
    assert not active and last == left + modulus
    w = modulus - 2 * q * (t // 8)
    return Fraction(numerator, len(choices) * w)


def encode(values, labels):
    padded = [None, *labels, None]
    records = [(padded[i], padded[i + 1], i % 2) for i in range(len(values) + 1)]
    # Use reverse first-appearance order, independent of both source encoders.
    keys = list(reversed(list(dict.fromkeys(records))))
    ids = {key: i for i, key in enumerate(keys)}
    m = len(keys)
    prefixes = [ids[x] * (2 * m ** 2 + ids[x]) for x in records]
    return [32 * m ** 3 * b + prefixes[i + 1] - prefixes[i] for i, b in enumerate(values)]


def stage_hits(values):
    prefix = list(accumulate(values, initial=0))
    hits = set()
    for i, j in combinations(range(len(values)), 2):
        total = prefix[j + 1] - prefix[i]
        target = bisect_left(values, total, lo=j + 1)
        if target != len(values) and values[target] == total:
            hits.add((i, j, target))
    return hits


def check_stages():
    blocks = [
        range(10, 15), range(25, 33), range(50, 65),
        range(80, 101), range(325, 361), range(1300, 1361),
    ]
    values = [value for block in blocks for value in block]
    counts = [len(stage_hits(values))]
    for period in (3, 1):
        labels = [i % period for i, block in enumerate(blocks) for _ in block]
        counts.append(len(stage_hits(encode(values, labels))))
    assert counts == [90, 0, 13]
    print(f"stages: collisions raw/coded/period-1 = {counts}")


def block(left, a):
    _, q, modulus, _, length, c, _ = packet_data(8)
    return (
        [(n, n, 1) for n in range(left, a)]
        + [(a + c, a + q, length)]
        + [(n, n, 1) for n in range(a + length, left + modulus)]
    )


def forbidden(cell, lo, hi, q, modulus):
    prefix = list(accumulate((3 * a + 1 for a, _, _ in cell), initial=0))
    offsets = defaultdict(list)
    targets = set()
    mixed = {}
    pairs = 0
    for i, (_, centre, _) in enumerate(cell):
        offsets[centre % modulus].append(i)
    for group in offsets.values():
        for i, j in combinations(group, 2):
            _, x, first_length = cell[i]
            _, y, last_length = cell[j]
            a = x - (first_length - 1) // 2
            b = y + (last_length - 1) // 2
            total = prefix[j + 1] - prefix[i]
            correct = (b - a + 1) * (3 * (a + b) + 2) // 2
            assert (total - correct) % modulus == 0
            assert (j - i) % q == (total - 1) % 3 == 0
            assert x % modulus == y % modulus
            pairs += 1
            comparison = (b - a + 1) * (3 * (x + y) + 2) // 2
            if first_length != last_length and (total - comparison) % modulus:
                mixed[first_length, last_length] = (i, j, (total - comparison) % modulus)
            target = (total - 1) // 3
            if lo <= target < hi:
                targets.add(target)
    return targets, mixed, pairs


def all_encoded_hits(cells):
    values = [3 * a + 1 for cell in cells for a, _, _ in cell]
    _, _, modulus, _, _, _, _ = packet_data(8)
    labels = [
        (phase % 2, length, centre % modulus)
        for phase, cell in enumerate(cells) for _, centre, length in cell
    ]
    numbers = encode(values, labels)
    assert all(x < y for x, y in zip(numbers, numbers[1:]))
    boundary = sum(map(len, cells[:-1]))
    early, late = numbers[:boundary], numbers[boundary:]
    assert 2 * early[0] > early[-1]
    assert late[0] + early[0] > late[-1]
    low = (late[0] + early[-1] - 1) // early[-1]
    high = late[-1] // early[0]
    prefix = list(accumulate(early, initial=0))
    where = {value: boundary + i for i, value in enumerate(late)}
    hits = []
    for k in range(max(2, low), high + 1):
        for i in range(boundary - k + 1):
            j = i + k
            target = where.get(prefix[j] - prefix[i])
            if target is not None:
                hits.append((i, j - 1, target))
    return hits


def check_forbidden():
    _, q, modulus, _, length, _, _ = packet_data(8)
    left = 10 ** 11
    a, _, _, b = layouts(left, 3, 8)
    w = modulus - 2 * q
    first = sum((block(left + j * modulus, b + j * modulus) for j in range(8)), [])
    middle = sum((block(left + j * modulus, b + j * modulus) for j in range(10, 14)), [])
    i = a + q - left
    j = i + 6 * w
    total = sum(3 * site + 1 for site, _, _ in first[i:j + 1])
    assert (total - 1) % 3 == 0
    n = (total - 1) // 3
    shift = n - first[i][0]
    assert shift % modulus == 0
    lo = left + shift
    targets = set().union(*(forbidden(c, lo, lo + modulus, q, modulus)[0]
                            for c in (first, middle)))
    assert targets == {n}
    old = all_encoded_hits([first, middle, block(lo, b + shift)])
    new = all_encoded_hits([first, middle, block(lo, a + shift)])
    assert old == [(i, j, len(first) + len(middle) + i)] and not new
    sparse = sum((block(left + j * modulus, b + j * modulus)
                  for j in (0, 2, 3, 5)), [])
    assert forbidden(sparse, lo, lo + modulus, q, modulus)[2] == 6 * w
    print(f"forbidden: exact hits before/after = {len(old)}/{len(new)}, target site = {n}")

    varying = block(left, b) + block(left + modulus, a + modulus)
    _, mixed, pairs = forbidden(varying, lo, lo + modulus, q, modulus)
    assert set(mixed) == {(1, length), (length, 1)}
    assert pairs == modulus - 2 * length + 2
    print(f"mixed counterexamples (lengths -> i, j, former residual) = {mixed}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    check_layout()
    assert check_ranks(16, 0) == Fraction(21788707, 32417901)
    assert check_ranks(32, 63) == Fraction(3305837250550144, 94972109516571735)
    print("ranks: both exact atom_sum/w fractions independently matched")
    check_stages()
    check_forbidden()
