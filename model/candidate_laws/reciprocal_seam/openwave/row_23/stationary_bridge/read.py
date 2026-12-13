"""Determine the interaction from two finite writer charges and a separate line."""

from pathlib import Path
import json
from hashlib import sha256
import numpy as np

HERE = Path(__file__).parent
RISES = np.array([0.5, 1, 1.5, 1.65, 1.75, 2, 3])


def calibrate(row, unit):
    p1, p2, p3 = np.array(row["jump"]) / unit
    D = row["mean_jump"] / unit
    cos = 1 - p1 / D
    assert (
        abs(p2 - 2 * p1 * (1 + cos)) < 1e-8 and abs(p3 - p1 * (1 + 2 * cos) ** 2) < 1e-8
    )
    r = np.sqrt(D / 2)
    v = np.sqrt(p1)
    return cos, r, v


def response(data, unit, factor):
    a, b = np.array(data["scale"]) / unit
    first = (a - b) * factor / 12
    w = np.array(data["prices"]) / unit
    direct = w[1:, 0] - w[0, 0]
    assert abs(direct[1] / direct[0] + 3) < 1e-10 and abs(direct[0]) > 0.1
    # The sign orientation can be reversed in both the writer and reader.
    phi = factor * np.array([1 / 18, -1 / 6])
    M = np.column_stack([(np.cos(phi) - 1) / phi, np.sin(phi) / phi])
    signed = (w[1:, 1:] - w[0, 1:]) / direct[:, None]
    coeff = np.linalg.inv(M) @ signed
    return first, coeff[1], signed


def compare(row, unit):
    cos, r, v = calibrate(row, unit)
    x, y = 2 * np.array(row["tilt"]) / unit - 1
    assert abs(x * x + y * y - 1) < 1e-10
    m = 3 if row["contact"][0] == 100 else -3
    factor = 108 * np.arctan2(y, x) / (9 + 2 * m * row["F"])
    assert 0.49 < factor < 1.01
    for key in ("base", "late"):
        c = np.array([row[key]["charges"], *row[key]["closing"]]) / unit
        assert (
            c.shape == (4, 3) and c.min() >= 0 and max(abs(c.sum(axis=1) - 1)) < 1e-11
        )
    idle = np.array(row["idle"]) / unit
    assert np.ptp(idle[:, 1:]) < 1e-11
    first, observed, raw = response(row["base"], unit, factor)
    g, h, t = response(row["late"], unit, factor)
    delay = max(abs(first - g), max(abs(h - observed)), np.max(abs(raw - t)))
    rates = 2 * np.arcsinh(v / (2 * r))
    predicted = first / (2 * np.cosh(RISES) - 2 * cos)
    field = np.exp(-np.outer(RISES, np.arange(1, 97))) @ observed
    sequence = [0.0, first]
    for _ in range(95):
        sequence.append(2 * cos * sequence[-1] - sequence[-2])
    error = max(abs(observed - sequence[1:]))
    expected = first / (2 - 2 * cos)
    assert delay < 1e-9 and error < 1e-7 and abs(expected) > 1e-6
    assert max(abs((field - predicted) / expected)) < 1e-5
    assert np.array_equal(field / expected > 0.5, RISES < rates)
    return dict(
        factor=factor,
        pair=row["contact"],
        inside=row["inside"],
        records=row["dwell"],
        changed=row["changed"],
        radius=r,
        speed=v,
        line=np.arccos(cos),
        half=rates,
        static=expected,
        held=field.tolist(),
        delay=delay,
        error=error,
        prediction=max(abs(predicted - field)),
        fraction=max(abs((field - predicted) / expected)),
    )


def run(d):
    assert d["unit"] == 10**13
    assert (
        d["manifest"]
        == "3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135"
    )
    assert sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() == d["design"]
    out = [compare(r, d["unit"]) for r in d["rows"]]
    assert (
        d["sphere"]
        == "61bfc1810eefd91ab2fdd49aaba7e90a5ba15c5ad3598ba4e42c86052848d130"
    )
    assert len(out) == 36
    assert {
        (tuple(r["pair"]), r["inside"], r["records"], r["changed"]) for r in out
    } == {
        (p, t, c, o)
        for p in [(100, 103), (726, 1049)]
        for t in (0, 1, 5)
        for c in (1, 12)
        for o in ("native", "action", "echo")
    }
    return dict(rise=RISES.tolist(), rows=out)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")

    def tidy(v):
        if isinstance(v, list):
            return [tidy(i) for i in v]
        if isinstance(v, dict):
            return {k: tidy(i) for k, i in v.items()}
        return round(float(v), 13) if isinstance(v, (float, np.floating)) else v

    print(
        json.dumps(
            tidy(run(json.loads((HERE / "records.json").read_bytes()))), indent=2
        )
    )
