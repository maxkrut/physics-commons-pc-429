"""Uniform fixed-point enclosures in wavelength and squared transverse frequency."""

from itertools import product
from math import comb, factorial

from enclose import PI, Q, S, cis, divn, scale

ORDER = 10
ZERO = (0, 0)


def up(a, b):
    assert a >= 0 and b > 0
    return (a + b - 1) // b


class Poly:
    def __init__(self, coefficients, remainder=0):
        self.c = {k: v for k, v in coefficients.items() if v}
        self.r = remainder
        self.size = sum(map(abs, self.c.values()))

    def __neg__(self):
        return Poly({k: -v for k, v in self.c.items()}, self.r)

    def __add__(self, other):
        terms = self.c.copy()
        for k, v in other.c.items():
            terms[k] = terms.get(k, 0) + v
        return Poly(terms, self.r + other.r)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        # Discard high degrees only in wavelength and squared transverse frequency.
        # Bound each discarded monomial by one on [0,1]^2.
        rem = self.r * (other.size + other.r) + self.size * other.r
        terms = {}
        for (i, j), v in self.c.items():
            for (k, l), w in other.c.items():
                if i + j + k + l > ORDER:
                    rem += abs(v * w)
                else:
                    key = i + k, j + l
                    terms[key] = terms.get(key, 0) + v * w
        for k, v in terms.items():
            terms[k], rounding = divmod(v, S)
            rem += rounding
        return Poly(terms, up(rem, S))

    def widen(self, radius):
        return Poly(self.c, self.r + radius)

    def geometric_tail(self):
        # For a series in self with coefficients bounded by one in magnitude.
        q = self.size + self.r
        assert q < S
        return up(q ** (ORDER + 1), S ** (ORDER - 1) * (S - q))


def interval(bounds):
    lo, hi = bounds
    assert lo <= hi
    return Poly({ZERO: lo}, hi - lo)


def constant(a, b=1):
    return interval(Q(a, b))


ONE = constant(1)
X, Y = Poly({(1, 0): S}), Poly({(0, 1): S})


def series(z, coefficients):
    """Horner polynomial plus the absolute geometric bound on the omitted terms."""
    assert len(coefficients) == ORDER + 1
    v = coefficients[-1]
    for c in reversed(coefficients[:-1]):
        v = c + z * v
    return v.widen(z.geometric_tail())


def phase_pair(origin, shift):
    """cos(origin+shift), sin(origin+shift) with a small variable shift."""
    c, s = map(interval, cis(origin))
    cycle = c, -s, -c, s

    def expand(start):
        return series(
            shift, [cycle[(start + i) % 4] * constant(1, factorial(i)) for i in range(ORDER + 1)]
        )

    return expand(0), expand(3)


def optics(window, units_per_pm=1):
    lo, hi = window
    assert 0 < lo <= hi and units_per_pm > 0
    delta = X * constant(hi - lo, lo)
    ratio = ONE + delta
    inverse = series(-delta, [ONE] * (ORDER + 1))
    u = Y * ratio * ratio * constant((34 * lo) ** 2, (1000 * 3100000 * units_per_pm) ** 2)
    assert 2 * (u.size + u.r) < S  # port admittance increases with n >= 1
    media = {}
    for label, n in [("A", 1000), ("L", 1456), ("H", 3200)]:
        z = u * constant(1000**2, n * n)
        # (1-z)^(-1/2) and (1-z)^(1/2).
        inv = series(z, [constant(comb(2 * k, k), 4**k) for k in range(ORDER + 1)])
        factor = (ONE - z) * inv
        admittance = constant(n, 1000) * inv
        reciprocal = constant(1000, n) * factor
        origin = divn(scale(PI, 2 * n * units_per_pm), lo * 2912)
        media[label] = admittance, reciprocal, origin, inverse * factor - ONE
    return media


def matrix(word, media):
    a, b, c, d = ONE, constant(0), constant(0), ONE
    for material, width in word:
        y, inv, base, drift = media[material]
        phi = scale(base, width)
        co, si = phase_pair(phi, interval(phi) * drift)
        top, bottom = si * inv, -(si * y)
        a, b, c, d = (co * a + top * c, co * b + top * d, bottom * a + co * c, bottom * b + co * d)
    return a, b, c, d


def denominator(m, left, right):
    a, b, c, d = m
    return right * a + left * d, left * right * b - c


def norm2(pair):
    a, b = pair
    return a * a + b * b


def lower(poly):
    """Convert power to tensor Bernstein coefficients, rounding down on each axis."""
    degree = tuple(max(index) for index in zip(*poly.c))
    ranges = [range(d + 1) for d in degree]
    terms = poly.c
    for axis, d in enumerate(degree):
        # The coefficient of B_{j,d} in x^i is C(j,i)/C(d,i).
        if not d:
            continue
        nxt = {}
        for k, v in terms.items():
            i = k[axis]
            for j in range(i, d + 1):
                key = k[:axis] + (j,) + k[axis + 1 :]
                nxt[key] = nxt.get(key, 0) + (v * comb(j, i)) // comb(d, i)
        terms = nxt
    bound = min(terms.get(k, 0) for k in product(*ranges)) - poly.r
    return {"degrees": list(degree), "lower_units": bound, "remainder_units": poly.r}
