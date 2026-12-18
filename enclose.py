"""Independent, standard-library integer interval calculation. Fresnel recursion, vacuum ports.
All endpoints are integer multiples of 10^-70. No floating-point optics.
"""

import json
import math
from functools import lru_cache

S = 10**70


def I(x):
    return x * S, x * S


def Q(p, q):
    return p * S // q, -(-p * S // q)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def neg(a):
    return -a[1], -a[0]


def sub(a, b):
    return add(a, neg(b))


def scale(a, n):
    return (a[0] * n, a[1] * n) if n >= 0 else (a[1] * n, a[0] * n)


def divn(a, n):
    assert n > 0
    return a[0] // n, -(-a[1] // n)


def mul(a, b):
    v = [x * y for x in a for y in b]
    return min(v) // S, -(-max(v) // S)


def div(a, b):
    assert b[0] > 0
    return mul(a, (S * S // b[1], -(-S * S // b[0])))


def sq(a):
    b = mul(a, a)
    return max(0, b[0]), b[1]


def root(a):
    assert a[0] >= 0
    return math.isqrt(a[0] * S), math.isqrt(a[1] * S) + 1


def atan_inv(n):
    v = I(0)
    for k in range(64):
        v = add(v, Q((-1) ** k, (2 * k + 1) * n ** (2 * k + 1)))
    assert n**129 > S
    return add(v, (-1, 1))


PI = sub(scale(atan_inv(5), 16), scale(atan_inv(239), 4))
HALF = divn(PI, 2)


def cis(x):
    k = (x[0] + HALF[0] // 2) // HALF[0]
    z = sub(x, scale(HALF, k))
    assert -S <= z[0] <= z[1] <= S and math.factorial(59) > S
    f = neg(sq(z))
    c, u = I(1), z
    tc, tu = c, u
    for i in range(2, 59, 2):
        tc = divn(mul(tc, f), i * (i - 1))
        tu = divn(mul(tu, f), i * (i + 1))
        c, u = add(c, tc), add(u, tu)
    c, u = add(c, (-1, 1)), add(u, (-1, 1))
    return [(c, u), (neg(u), c), (neg(c), neg(u)), (u, neg(c))][k % 4]


def plus(z, w):
    return add(z[0], w[0]), add(z[1], w[1])


def times(z, w):
    a, b = z
    c, d = w
    return sub(mul(a, c), mul(b, d)), add(mul(a, d), mul(b, c))


def norm(z):
    return add(sq(z[0]), sq(z[1]))


def over(z, w):
    v = times(z, (w[0], neg(w[1])))
    d = norm(w)
    return div(v[0], d), div(v[1], d)


def parse(b):
    def nodups(pairs):
        assert len(dict(pairs)) == len(pairs)
        return dict(pairs)

    obj = json.loads(b, object_pairs_hook=nodups)
    assert type(obj) == dict and set(obj) == {"layers"} and type(obj["layers"]) == list
    layers = obj["layers"]
    assert layers and all(type(pair) == list and len(pair) == 2 for pair in layers)
    assert all(
        m in ("L", "H") and (i == 0 or m != layers[i - 1][0]) and type(v) == int and v > 0
        for i, (m, v) in enumerate(layers)
    )
    return tuple((m, v) for m, v in layers)


@lru_cache(None)
def transmit(layers, pm, mode, period):
    # Air ports. w in pm, period in nm. Complex E amplitudes via Fresnel recursion.
    s2 = sq(Q(pm * mode, period * 1000))
    y = {}
    wave = {}
    for material, n in [("A", I(1)), ("L", Q(1456, 1000)), ("H", Q(32, 10))]:
        q = root(sub(sq(n), s2))
        y[material] = div(sq(n), q)
        wave[material] = divn(scale(mul(PI, q), 2000), 2912 * pm)
    r, t = (I(0), I(0)), (I(1), I(0))
    for j in reversed(range(len(layers) + 1)):
        a = y[layers[j - 1][0] if j else "A"]
        m, w = layers[j] if j < len(layers) else ("A", 0)
        b = y[m]
        h = cis(scale(wave[m], w))
        ri = (div(sub(a, b), add(a, b)), I(0))
        ti = (div(scale(a, 2), add(a, b)), I(0))
        u = times(h, times(h, r))
        den = plus((I(1), I(0)), times(ri, u))
        r = over(plus(ri, u), den)
        t = over(times(ti, times(h, t)), den)
    balance = add(norm(t), norm(r))
    assert balance[0] <= S <= balance[1], "flux balance excludes one"
    assert balance[1] - balance[0] < S // 10**18, "flux interval too wide"
    return t


def dec(v, upper):
    d = S // 10**12
    u = -(-v // d) if upper else v // d
    return ("-" if u < 0 else "") + f"{abs(u) // 10**12}.{abs(u) % 10**12:012d}"
