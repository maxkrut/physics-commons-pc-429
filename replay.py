"""Reproduce the numerical search; verify.py checks the result independently."""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

TICK = 2912
N = np.array([1.456, 3.2])
CELL = np.array([1550000, 352625, 2325000, 352625, 775000, 352625, 2325000, 352625])
NOMINAL = np.tile(CELL, 4)
assert NOMINAL.sum() == 33542000


def tm(x, material, wave, transverse, jac=False):
    """Electric field transmission, power normalized. transverse is k_x/k0."""
    q = np.sqrt(N[:, None] ** 2 - transverse**2)
    a = N[:, None] ** 2 / q
    yl = yr = 1.0 / np.sqrt(1.0 - transverse**2)
    k = q * (2 * np.pi / wave)
    phase = x[:, None] * k[material]
    c, s = np.cos(phase), np.sin(phase)
    b = s / a[material]
    d = -s * a[material]
    # Row product in incidence order. Reversal preserves transmission for equal ports.
    u, v = yl, 1j + np.zeros_like(yl)
    history = []
    for i, ci in enumerate(c):
        u, v = u * ci + v * d[i], u * b[i] + v * ci
        if jac:
            history.append((u, v))
    den = u - 1j * yr * v
    t = 2 * np.sqrt(yl * yr) / den
    if not jac:
        return t
    g = np.empty_like(c, dtype=complex)
    u, v = 1.0, -1j * yr
    for i in reversed(range(len(x))):
        l, r = history[i]
        j = material[i]
        g[i] = (l * v / a[j] - r * u * a[j]) * k[j]
        u, v = u * c[i] + b[i] * v, u * d[i] + v * c[i]
    return t, (-t / den * g).T


def pts(waves, modes, period):
    w = np.repeat(waves, len(modes))
    return w, w * np.tile(modes, len(waves)) / period


TOTAL = 33542000 / TICK


def grid(modes):
    w, s = pts([1536.862, 1550.0, 1563.364], modes, 3100000.0)
    ref = tm(NOMINAL / TICK, np.arange(32) % 2, w, s)
    return w, s, 2 * np.pi * np.sqrt(1 - s * s) / w, ref


def evaluate(x, m, g, jac=False):
    w, s, k, _ref = g
    rot = np.exp(1j * k * (TOTAL - x.sum()))
    if not jac:
        return tm(x, m, w, s) * rot
    t, J = tm(x, m, w, s, jac=True)
    return t * rot, (J - 1j * (t * k)[:, None]) * rot[:, None]


def fit(x, m, g, count, goal=None, weight=0.65, epsilon=0.0092, floor=0.702, limit=0.5):
    ref = g[-1]
    n = len(x)
    trust = 1.0
    best = x

    def loss(t):
        return max(max(abs(t - ref)) - epsilon, weight * (floor - min(abs(t) ** 2)))

    def cost(x, t):
        return (x.sum() if goal is None else 0.0) + 200000 * (
            max(0.0, loss(t)) if goal is None else loss(t)
        )

    score = cost(x, evaluate(x, m, g))
    dirs = np.exp(2j * np.pi * np.arange(10) / 10)
    for _ in range(count):
        t, J = evaluate(x, m, g, True)
        r = t - ref
        angles = [*dirs, np.exp(-1j * np.angle(r))]
        A = np.vstack(
            [(v * J.T).real.T for v in angles] + [-2 * weight * (t.conj()[:, None] * J).real]
        )
        b = np.hstack([epsilon - (v * r).real for v in angles] + [weight * (abs(t) ** 2 - floor)])
        move = np.clip((goal if goal is not None else 0) - x.sum(), -4 * trust, 4 * trust)
        bounds = [(max(-trust, limit - xi), trust) for xi in x]
        if goal is None:
            eq = {}
            obj = np.r_[np.ones(n), 200.0]
            bounds.append((0, None))
        else:
            eq = {"A_eq": [np.r_[np.ones(n), 0.0]], "b_eq": [move]}
            obj = np.r_[np.zeros(n), 1.0]
            bounds.append((None, None))
        res = linprog(
            obj,
            np.column_stack([A, -0.001 * np.ones(len(b))]),
            b,
            **eq,
            bounds=bounds,
            method="highs-ds",
            options={"threads": 1, "primal_feasibility_tolerance": 1.0e-9},
        )
        if not res.success:
            break
        dx = res.x[:-1]
        # Bound each change in the complex response. Correct the nonlinear drift.
        dx = dx / max(1.0, max(abs(J @ dx)) / 0.015)
        want = t + J @ dx
        z = x + dx
        free = z > 0.55
        for _ in range(4):
            u, K = evaluate(z, m, g, True)
            K = K[:, free]
            corr = np.linalg.lstsq(
                np.vstack([K.real, K.imag, 0.3 * np.ones(K.shape[1])]),
                np.r_[(want - u).real, (want - u).imag, 0],
                rcond=4.0e-5,
            )[0]
            if max(abs(corr)) > 1.5 * trust:
                break
            z[free] += corr - corr.mean()
        trial = evaluate(z, m, g)
        if min(z) > limit - 0.01 and (
            cost(z, trial) < cost(x, t) + 1.0e-6
            or (
                goal is not None
                and abs(move) > 1.0e-4
                and loss(trial) < loss(t) + 0.001 * abs(move)
            )
        ):
            x = z
            trust = min(trust * 1.25, 3.0)
            if cost(z, trial) < score:
                best, score = z, cost(z, trial)
        else:
            trust *= 0.48
        if trust < 0.0005:
            break
    return x if goal is not None else best


def round_word(x, m, g):
    t, J = evaluate(x, m, g, True)
    y = x * TICK
    k = np.floor(y).astype(int)
    rng = np.random.default_rng(429)
    best = np.inf
    for _ in range(18):
        a = k + (rng.random((512, len(x))) < (y - k))
        b = t + ((a - y) / TICK) @ J.T
        score = np.maximum(
            np.max(abs(b - g[-1]), axis=1) - 0.01, (0.70 - np.min(abs(b) ** 2, axis=1)) * 0.65
        )
        i = np.argmin(score)
        if score[i] < best:
            best, word = score[i], a[i]
    return word


def residual(x, m, g):
    t, J = evaluate(x, m, g, True)
    r = 1 / t - 1 / g[-1]
    A = -J / t[:, None] ** 2
    return np.r_[r.real, r.imag], np.vstack((A.real, A.imag))


def walk(x, m, g, goal, niter, reg=0.0002, penalty=0.00018, minwidth=0.501):
    n = len(x)
    damp = reg
    r, A = residual(x, m, g)
    for i in range(niter):
        b = np.r_[r, penalty * (x.sum() - goal)]
        B = np.vstack((A, penalty * np.ones(n)))
        active = np.ones(n, dtype=bool)
        dx = np.zeros(n)
        for _ in range(n):
            a = active.sum()
            if a == 0:
                break
            P = B[:, active]
            dx[active] = np.linalg.lstsq(
                np.vstack((P, damp * np.eye(a))), np.r_[-b - B @ dx, np.zeros(a)], rcond=1.0e-12
            )[0]
            bound = (x + dx < minwidth) & active
            if not bound.any():
                break
            active[bound] = False
            dx[bound] = minwidth - x[bound]
            dx[active] = 0
        dx /= max(1.0, max(abs(dx)) / 5)
        z = x + dx
        pred = r + A @ dx
        free = z > minwidth + 0.05
        for j in range(5):
            R, K = residual(z, m, g)
            if j == 4 or np.linalg.norm(R - pred) < 1.0e-9:
                break
            V = K[:, free]
            c = np.linalg.lstsq(
                np.vstack((V, 0.15 * np.ones(sum(free)))), np.r_[pred - R, 0], rcond=1.0e-4
            )[0]
            if max(abs(c)) > 2 * max(abs(dx)):
                break
            z[free] += c - c.mean()
        actual = float(b @ b - (R @ R + (penalty * (z.sum() - goal)) ** 2))
        gain = float(b @ b - (b + B @ dx) @ (b + B @ dx))
        if min(z) > minwidth - 0.001 and actual > 0:
            x, r, A = z, R, K
            if actual > 0.6 * gain:
                damp = max(0.000001, damp * 0.8)
            elif actual < 0.1 * gain:
                damp *= 1.5
        else:
            damp *= 2.0
        if damp > 10.0 or max(abs(dx)) < 0.00001:
            break
    return x


def insert(x, m, cut):
    out, idx = [], []
    for j, (d, k) in enumerate(zip(x, m)):
        if j in cut:
            ratio = cut[j]
            out.extend([d * ratio, 0.0, d * (1 - ratio)])
            idx.extend([k, 1 - k, k])
        else:
            out.append(d)
            idx.append(k)
    return np.array(out), np.array(idx)


def prune(x, m):
    out, idx = [], []
    for d, k in zip(x, m, strict=True):
        if d < 0.00001:
            continue
        if idx and idx[-1] == k:
            out[-1] += d
        else:
            out.append(d)
            idx.append(k)
    return np.array(out), np.array(idx)


def integer_stack(x, m):
    g = grid(range(35))
    ticks = round_word(x, m, g)
    t = evaluate(ticks / TICK, m, g)
    print(
        len(m),
        "layers;",
        sum(ticks),
        "ticks; error",
        max(abs(t - g[-1])),
        "power",
        min(abs(t) ** 2),
        flush=True,
    )
    return ticks


def first():
    x = NOMINAL / TICK
    m = np.arange(32) % 2
    g = grid([0, 24, 34])
    p = grid([0, 16, 24, 29, 32, 34])
    x, m = insert(x, m, {i: 0.5 for i, d in enumerate(x) if d > 180})
    x = walk(x, m, g, 10200, 250, reg=0.00012, penalty=0.00012, minwidth=0.0)
    x, m = prune(x, m)
    x = fit(x, m, p, 150, goal=x.sum(), limit=0.0)
    x, m = prune(x, m)
    ticks = integer_stack(x, m)
    assert len(ticks) == 64
    return ticks / TICK, m


def main():
    x, m = first()
    g = grid([0, 24, 34])
    p = grid([0, 16, 24, 29, 32, 34])
    for d in [10400, 10200, 9999, 9800]:
        x = walk(x, m, g, d, 260, penalty=0.00018, minwidth=0.0)
        x, m = prune(x, m)
        print("Length target:", d, "nm; actual continuous length:", x.sum(), flush=True)
    x = fit(x, m, p, 100, goal=x.sum(), limit=0.0)
    x, m = prune(x, m)
    ticks = integer_stack(x, m)
    result = [["LH"[k], int(v)] for k, v in zip(m, ticks, strict=True)]
    assert result == json.loads(Path("submission/stack.json").read_bytes())["layers"]
    print("Exact integer match.")


if __name__ == "__main__":
    main()
