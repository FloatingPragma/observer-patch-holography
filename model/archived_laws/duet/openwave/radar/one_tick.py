"""Infer two filter rates and a ready phase from three tables of return probabilities."""

import json
from pathlib import Path
import sys
from flint import acb_mat, arb, ctx

from . import bounds, generate, memory

OUT = Path(__file__).with_suffix(".json")
SIZE = 9
WEIGHT = 75
TOTAL = 165


def tables():
    _, actors, kind, _ = generate.table()
    at_two = (actors == 2).any(axis=1)
    assert at_two.sum() == TOTAL and (at_two & (kind == "face")).sum() == WEIGHT
    launch, trace, loops, _, entry = memory.payment_maps(True)
    d = ((arb(5).sqrt() - 3) / 32).exp()
    _, _, _, proj = bounds.geometric()
    ready, meter = bounds.filters(proj, 1)
    wait = meter - ready
    scale = arb(WEIGHT) / TOTAL
    end = ready * (2 * d / TOTAL)
    inserted = {"R": ready * scale, "W": wait * scale}
    rows = [trace]
    columns = [loops["5"] * launch]
    for _ in range(1, SIZE):
        rows.append(rows[-1] * loops["5"])
        columns.append(loops["5"] * columns[-1])

    def response(word):
        middle = [end * memory.after(word, entry * v, inserted) for v in columns]
        return [[memory.value((row * x)[0, 0]) for x in middle] for row in rows]

    return response


def trace(mat):
    return memory.value(sum(mat[j, j] for j in range(SIZE)))


def spectrum(S, V):
    """Read the two wait amplitudes and the cosine of the ready phase."""
    s = trace(V).sqrt()
    m = trace(V * V).sqrt()
    cube = trace(V * V * V).sqrt()
    delta = ((3 * m - s * s) / 2).sqrt()
    a, b = (s + 2 * delta) / 3, (s - delta) / 3
    alt_a, alt_b = (s - 2 * delta) / 3, (s + delta) / 3
    assert (cube - a**3 - 2 * b**3).contains(0)
    assert not (cube - alt_a**3 - 2 * alt_b**3).contains(0)
    p, q = 1 - a * a, 1 - b * b
    cosine = (trace(S) - p - 4 * q) / (4 * (p * q).sqrt())
    return a, b, p, q, cosine


def infer(record):
    def table(key):
        return acb_mat([[arb(x, "1e-84") for x in row] for row in record[key]])

    initial = table("")
    inverse = initial.inv()
    relative = {k: table(k) * inverse * (arb(TOTAL) / WEIGHT) for k in ("R", "W")}
    S, V = relative["R"], relative["W"]
    _, _, p, q, cosine = spectrum(S, V)
    angle = cosine.acos()
    # Same two score blocks for a wait and for a ready answer.
    base = p**2 * (1 - p) + 4 * q**2 * (1 - q)
    amp = 4 * p * q * ((1 - p) * (1 - q)).sqrt()
    return (
        p,
        q,
        angle,
        (q / p).log(),
        base + amp * (2 * cosine**2 - 1),
        base + amp,
        S * V * S * initial * (arb(WEIGHT) / TOTAL) ** 3,
        inverse,
    )


def short_clock(response):
    """Independent scalar inversion with just one prefix loop and up to one suffix."""
    data = {}

    def raw(i, w):
        key = f"{i}_{w}"
        if key not in data:
            data[key] = memory.decimal(response(w)[i][0], 32)
        return arb(data[key], "1e-32")

    exposure = (raw(0, "R") + raw(0, "W")) / raw(0, "")
    assert abs(exposure - arb(WEIGHT) / TOTAL) < arb("1e-25")

    def f(i, word):
        return raw(i, word) / exposure ** len(word)

    x, y, z, t = [f(0, "R" * n) for n in range(4)]
    det = x * z - y * y
    assert det > 0
    total = (x * t - y * z) / det
    product = (y * t - z * z) / det

    def coherence(n):
        w = "R" * n
        return f(1, w + "R") + f(1, w + "W") - f(1, w)

    g, h, k = map(coherence, range(3))
    assert len(data) == 12 and h < arb("-2.8e-13")
    cosine = (k + product * g) / (2 * product.sqrt() * h)
    step = cosine.acos()
    contrast = (total * total - 4 * product).sqrt()
    rate = ((total + contrast) / (total - contrast)).log()
    assert abs(step - rate) < arb("1e-12")
    return dict(
        inputs=data,
        step=memory.decimal(step, 12),
        log_ratio=memory.decimal(rate, 12),
        contrast=memory.decimal(h, 22),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with ctx.workprec(512):
        response = tables()
        record = {
            word: [[memory.decimal(x, 84) for x in row] for row in response(word)]
            for word in ("", "R", "W")
        }
        p, q, theta, beta, forecast, zero, est, inv = infer(record)
        assert 0 < p < q < 1
        assert abs(theta - beta) < arb("1e-14")
        assert abs(theta - arb(1) / 16) < arb("1e-14")
        held = response("RWR")
        observed = acb_mat(held) * inv
        result = (
            memory.value(sum(observed[i, i] for i in range(9)))
            * (arb(TOTAL) / WEIGHT) ** 3
        )
        assert abs(result - forecast) < arb("1e-14") and zero - result > arb("0.0036")
        for i in range(9):
            for j in range(9):
                assert abs(est[i, j] - held[i][j]) < arb("1.3e-17")
        return dict(
            tables=record,
            short=short_clock(response),
            low=memory.decimal(p, 14),
            high=memory.decimal(q, 14),
            angle=memory.decimal(theta, 14),
            log_ratio=memory.decimal(beta, 14),
            held=[[memory.decimal(x, 32) for x in row] for row in held],
            forecast=memory.decimal(forecast, 14),
            measured=memory.decimal(result, 14),
            zero=memory.decimal(zero, 14),
        )


def verify():
    data = collect()
    if json.loads(OUT.read_text()) != data:
        raise ValueError("Changed phase inference")
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(verify()["angle"])
