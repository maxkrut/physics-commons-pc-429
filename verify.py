"""Independent fixed-plane interval checks. Python standard library only."""

import hashlib
from pathlib import Path

from enclose import S, dec, norm, parse, root, sub, transmit
from polynomial import constant, denominator, lower, matrix, norm2, optics

WAVES = 1536862, 1550000, 1563364  # picometres
PERIOD = 3100000  # nm
REFERENCE = tuple(("L", 775000 * k) if k else ("H", 352625) for k in [2, 0, 3, 0, 1, 0, 3, 0]) * 4
TOTAL = sum(v for _, v in REFERENCE)


def read():
    assert list(Path("submission").iterdir()) == [Path("submission/stack.json")]
    raw = Path("submission/stack.json").read_bytes()
    stack = parse(raw)
    ticks = sum(v for _, v in stack)
    assert len(raw) <= 8192 and 1 <= len(stack) <= 128 and ticks <= TOTAL == 33542000
    print("SHA-256:", hashlib.sha256(raw).hexdigest())
    print(
        "Layers:", len(stack), "ticks:", ticks, "minimum width (ticks):", min(v for _, v in stack)
    )
    print("Ceiling in 200 nm units:", (ticks + 582399) // 582400)
    # The vacuum gap is included only in the measurement.
    return stack + (("A", TOTAL - ticks),)


def discrete(padded):
    rows = ["wavelength_pm,order,error_upper,power_lower"]
    for pm in WAVES:
        samples = []
        for m in range(-34, 35):
            t = transmit(padded, pm, abs(m), PERIOD)
            ref = transmit(REFERENCE, pm, abs(m), PERIOD)
            e = root(norm(tuple(sub(a, b) for a, b in zip(t, ref, strict=True))))
            p = norm(t)
            assert max(e[1] - e[0], p[1] - p[0]) < S // 10**16
            assert 100 * e[1] <= S and 10 * p[0] >= 7 * S
            rows.append(f"{pm},{m},{dec(e[1], True)},{dec(p[0], False)}")
            samples.append((e[1], p[0], abs(m)))
        worst = max(samples, key=lambda v: v[0])
        least = min(samples, key=lambda v: v[1])
        print(
            pm,
            "pm: error <=",
            dec(worst[0], True),
            "at |m| =",
            worst[2],
            "power >=",
            dec(least[1], False),
            "at |m| =",
            least[2],
            flush=True,
        )
    assert len(rows) == 208
    return "\n".join(rows) + "\n"


def margins(padded, pm, radius_fm, err_units, power_units):
    # Widths of wavelength windows are specified in femtometres.
    assert 0 <= radius_fm < pm * 1000
    media = optics((pm * 1000 - radius_fm, pm * 1000 + radius_fm), 1000)
    y = media["A"][0]
    den = denominator(matrix(padded, media), y, y)
    ref = denominator(matrix(REFERENCE, media), y, y)
    delta = den[0] - ref[0], den[1] - ref[1]
    gain = constant(4) * y * y
    sqden = norm2(den)
    e = constant(err_units, 10**6)
    p = constant(power_units, 10**6)
    return [
        lower(v)["lower_units"]
        for v in (e * e * sqden * norm2(ref) - gain * norm2(delta), gain - p * sqden)
    ]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    word = read()
    assert discrete(word) == Path("bounds.csv").read_text(encoding="ascii")
    print("All 207 signed entries reproduced.")
    for center in WAVES:
        e, p = margins(word, center, 1000, 9900, 710000)
        assert min(e, p) > 0
        print(
            center,
            "pm +/- 1 pm: lower bounds on cleared inequalities",
            dec(e, False),
            dec(p, False),
            flush=True,
        )
    print("Full transverse interval on each window: error < 0.0099 and power > 0.71.")
    # Outside the three windows: check the limit of the wavelength claim.
    for label, stack in (("candidate", word), ("reference", REFERENCE)):
        power = norm(transmit(stack, 1542000, 0, PERIOD))
        assert power[1] * 250 < S
        print("1542 nm, normal incidence:", label, "power <=", dec(power[1], True))
