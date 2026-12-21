"""Finite integer checks of Appendix A's digit and Laurent argument.

Exhaust small moduli at the coarser interval-colour level so that failures
are possible. A further example uses two base-9 digits per row. These tests
exercise the formulas, not the asymptotic size of the palette.
"""

from collections import defaultdict
from functools import cache


def scale_for(a, m, q):
    """Integer ceiling in the partial precision argument, using no floats."""
    target = 2**(20*a)*(16*m*q*q)**2
    low, high = 0, 1
    while high**a < target:
        high *= 2
    while low+1 < high:
        mid = (low+high)//2
        if mid**a >= target:
            high = mid
        else:
            low = mid
    return high


# Symmetric Laurent polynomials use increasing powers, with t^0 in the middle.
# Apply only to polynomials with zero coefficients at both outermost entries.
def shift(row):
    """Multiply by 3+t+t^(-1)."""
    assert row[0] == row[-1] == 0
    return tuple(3*y+x+z for x, y, z in zip((0,)+row, row, row[1:]+(0,)))


def combine(x, y, c=1):
    return tuple(a+c*b for a, b in zip(x, y, strict=True))


def dot(x, y):
    """Constant coefficient of a product of two symmetric Laurent polynomials."""
    assert x == x[::-1] and y == y[::-1]
    return sum(a*b for a, b in zip(x, y, strict=True))


def check_linear(q, m, a, unit, full=False, sample=None):
    p = q**m
    modulus = p**a
    lam = p*unit
    assert unit % 3 and q in (3, 9)
    assert (full and m == 1) or (not full and a >= 4)
    d = 10 if full else scale_for(a, m, q)
    goal = modulus if full else p**(a//4)
    center = (0,)*a+(1,)+(0,)*a
    top = center
    for _ in range(a):
        top = shift(top)

    @cache
    def records(x):
        intervals, digits = [], [[] for _ in range(m)]
        for j in range(a+1):
            numerator = x*lam**j % modulus
            for s in range(m+1):
                intervals.append(8*numerator//modulus)
                digit, numerator = divmod(q*numerator, modulus)
                if s < m and j < a:
                    digits[s].append(digit)
                if j == a:
                    assert digit == 0
        # Horner's rule returns D'^(a-1) f for each digit polynomial.
        values = []
        for row in digits:
            poly = (0,)*len(center)
            for i, v in enumerate(row):
                poly = combine(shift(poly), center, v*d**i)
            values.append(poly)
        # Both moments are scaled by D'^(2a).
        zero = d*d*sum(dot(f, f) for f in values)
        one = d*sum(dot(f, shift(f)) for f in values)
        assert 0 <= one <= zero <= 4*m*q*q*d**(2*a)
        extra = (digits[0][0],) if full else ()
        return tuple(intervals), digits, values, (zero, one)+extra

    if sample is None:
        groups = defaultdict(list)
        for x in range(modulus):
            groups[records(x)[0]].append(x)
        solutions = (((v+lam*(w-v)) % modulus, v, w)
                     for group in groups.values() for v in group for w in group
                     if v != w and records((v+lam*(w-v)) % modulus)[0] == records(v)[0])
    else:
        solutions = iter(sample)

    seen, violations, rescued = 0, 0, 0
    for u, v, w in solutions:
        seen += 1
        assert w != v and (u-v-lam*(w-v)) % modulus == 0
        (bu, du, fu, cu), (bv, dv, fv, cv), (bw, dw, fw, cw) = map(records, (u, v, w))
        assert bu == bv == bw
        # Verify the polynomial edge equation, the moment decomposition,
        # positivity and coefficient estimates without assuming equal moments.
        left = right = 0
        for s in range(m):
            for j in range(a):
                next_difference = dw[s][j+1]-dv[s][j+1] if j+1 < a else 0
                assert du[s][j]-dv[s][j] == next_difference
            g = combine(fw[s], fv[s], -1)
            G = combine(shift(g), fv[s], d)
            assert G == combine(tuple(d*x for x in fu[s]), top, dw[s][0]-dv[s][0])
            I = d*dot(g, shift(g))-dot(shift(g), shift(g))
            assert 2*I >= d*dot(g, g)
            left += I
            right += d*d*dot(fu[s], fu[s])-dot(G, G)
            for b in range(a):
                coefficient = dw[s][a-1-b]-dv[s][a-1-b]
                assert (coefficient*d**(a-1-b))**2 <= (2*a-1)*5**(2*a-2)*dot(g, g)
        assert left == right + cv[0]-cu[0]+cw[1]-cv[1]
        b = 0
        while (w-v) % p**(b+1) == 0:
            b += 1
        assert b < a and any(dw[s][a-1-b] != dv[s][a-1-b] for s in range(m))
        if (w-v) % goal:
            violations += 1
            if cu != cv or cv != cw:
                rescued += 1
    assert violations == rescued
    label = "sample" if sample is not None else "exhaustive"
    mode = "full" if full else "partial"
    print(f"colour: {label} {mode} p={p} m={m} a={a} unit={unit} "
          f"coarse_nontrivial={seen} violations={violations}->{violations-rescued}")
    return violations


def check_lift():
    """Check all s0, V, W for the final h=a=4 step at p=3 and d=8."""
    p, h, a = 3, 4, 4
    low = p**h
    high = p**a
    modulus = low*high
    tested = 0
    for length in (1, 1+2*3**6):
        for s0 in range(low):
            factor = (1+p*(2*s0-length)*pow(2, -1, high)) % high
            lam = (-length*p*pow(factor, -1, high)) % high
            assert lam % p == 0 and lam % (p*p) != 0
            for v in range(high):
                y = s0+v*low
                for w in range(high):
                    u = (v+lam*(w-v)) % high
                    x, t = s0+u*low, s0+w*low
                    assert (2*length*p*(t-y)-(y-x)*(2+p*(x+y-length))) % modulus == 0
                    tested += 1
    print(f"lift: p=3 h=a=4 both lengths solutions={tested}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert check_linear(9, 1, 4, 1) > 0
    assert check_linear(9, 1, 4, 2, full=True) > 0
    check_linear(3, 2, 4, 1)
    assert check_linear(9, 2, 4, 1, sample=[(81, 0, 1)]) == 1
    check_lift()
