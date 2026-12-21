"""Exhaustive integer check of the periodic stage label construction and a control."""


def encode(values, stages, period):
    labels = [stage % period for stage in stages]
    sentinels = [period, *labels, period]
    records = [
        (index % 2, sentinels[index], sentinels[index + 1])
        for index in range(len(values) + 1)
    ]
    numbers = {record: n for n, record in enumerate(sorted(set(records)))}
    size = len(numbers)
    multiplier = 32 * size**3
    codes = [2 * size**2 * numbers[r] + numbers[r] ** 2 for r in records]
    return [
        multiplier * b + codes[index + 1] - codes[index]
        for index, b in enumerate(values)
    ]


def violations(values):
    where = {value: index for index, value in enumerate(values)}
    hits = []
    for left in range(len(values)):
        total = values[left]
        for right in range(left + 1, len(values)):
            total += values[right]
            if total > values[-1]:
                break
            target = where.get(total, -1)
            if target > right:
                hits.append((left, right, target))
    return hits


def main():
    intervals = [(10, 14), (25, 32), (50, 64), (80, 100), (325, 360), (1300, 1360)]
    blocks = [list(range(low, high + 1)) for low, high in intervals]
    period = 3
    for t, block in enumerate(blocks):
        assert not violations(block)
        if t >= period:
            assert sum(sum(b) for b in blocks[: t - period + 1]) < min(block)
            assert sum(blocks[t - 1]) > max(block)
    values = [value for block in blocks for value in block]
    stages = [t for t, block in enumerate(blocks) for _ in block]
    coded = encode(values, stages, period)
    control = encode(values, stages, 1)
    assert all(x < y for x, y in zip(coded, coded[1:]))
    raw_hits = violations(values)
    coded_hits = violations(coded)
    control_hits = violations(control)
    assert raw_hits and control_hits and not coded_hits
    print(f"stages={len(blocks)} terms={len(values)}")
    print(f"uncoded={len(raw_hits)} stage_labels={len(coded_hits)} control={len(control_hits)}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    main()
