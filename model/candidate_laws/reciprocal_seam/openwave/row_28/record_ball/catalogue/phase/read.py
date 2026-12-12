"""Compare the two local clocks and predict charged timing interference."""

from cmath import exp, phase
from fractions import Fraction as F
from hashlib import sha256
import json
from math import acos, hypot, log, pi, sqrt
from pathlib import Path

from .. import read as catalogue
from .....row_26.catalogue_source import measure as source

HERE = Path(__file__).resolve().parent


def ratio_interval(bounds, theta, work):
    """Existing joint count box. A common lapse cancels within each station."""
    lo, hi = bounds["visibility"]
    a, b = bounds["from_arrivals"]
    if not (0 < lo <= hi < 1 and 0 < a <= b and 0 < theta < pi and work > 0):
        raise ValueError("Need positive gap and arrival time")
    return [
        -theta * log(hi) / (work * b) - 1e-10,
        -theta * log(lo) / (work * a) + 1e-10,
    ]


def predict(lam, work, n, h=F(1, 3)):
    """Two signs of the same tour. Propagate one electric unit through n free steps."""
    x, y = 1, 0
    for _ in range(n):
        y -= h * x
        x += h * lam * y
    cosine = x - h * lam * y / 2
    omega = sqrt(lam * (1 - lam * h**2 / 4))
    decay = sum(work) * (1 - cosine) / (2 * omega)
    return [exp(-decay + 1j * float(w * y)) for w in work]


def clicks(g):
    """Plus-port probabilities at the two reference phases, with both exits retained."""
    return [(1 + g.real) / 2, (1 + g.imag) / 2]


def product(rows):
    a, b = (complex(2 * u - 1, 2 * v - 1) for u, v in rows)
    return a * b


def decode(p1, work):
    """Use only the first two complex readings' product and the total work."""
    if not (0 < abs(p1) < 1 and -pi < phase(p1) < 0 and work > 0):
        raise ValueError(
            "Need resolved contrast and the calibrated negative phase branch"
        )
    x, y = -log(abs(p1)), -phase(p1)
    scale = hypot(x, y)
    r, lapse = x / scale, y / scale
    twice = exp(-4 * lapse**2 * x - 2j * (1 - 2 * r**2) * y)
    return dict(
        step=y / work,
        gap=2 * work * x / scale**2,
        radius=r,
        normalized_gap=lapse,
        held_product=[twice.real, twice.imag],
    )


def station(p, patch, src, measured):
    circuit = source.drive(patch, p)
    assert src["face"] == p[:2] == measured["faces"]
    assert src["formed"] == list(circuit["formed"]) == measured["owners"]
    assert src["bookings"] == [list(z) for z in circuit["bookings"]]
    assert len(src["bookings"]) == 28
    displacement = circuit["drive"]
    work = list(map(F, src["direct"][0]["work"]))
    for sign, price in zip((1, -1), work, strict=True):
        diff = sum(
            (e + sign * d) ** 2 - e**2
            for e, d in zip(patch["e"], displacement, strict=True)
        )
        assert price == F(diff, 2 * source.KAPPA)
    lam, total = p[2], sum(work)
    c = F(measured["means"]["cosine"])
    assert c == 1 - F(lam, 18) and total == lam
    interval = ratio_interval(measured["bounds"], acos(c), total)
    trials = [[clicks(g) for g in predict(lam, work, n)] for n in (1, 2)]
    first, held = map(product, trials)
    recovered = decode(first, total)
    assert abs(complex(*recovered["held_product"]) - held) < 1e-12
    assert abs(2 * recovered["radius"] ** 2 - (1 - c)) < 1e-12
    assert abs(recovered["gap"] - measured["means"]["gap"]) < 1e-8
    return dict(
        faces=p[:2],
        owners=src["formed"],
        work=src["direct"][0]["work"],
        cosine=str(c),
        clock_ratio_bounds=interval,
        positive_ports=trials,
        phase_sums=[-phase(first), -phase(held)],
        from_first=recovered,
    )


def rounded(v):
    if isinstance(v, dict):
        return {k: rounded(w) for k, w in v.items()}
    if isinstance(v, list):
        return [rounded(w) for w in v]
    return round(v, 12) if isinstance(v, float) else v


def record():
    raw = (HERE.parent / "record.json").read_bytes()
    cal = json.loads(raw)
    assert cal == catalogue.read()
    src = catalogue.SOURCE.read_bytes()
    assert sha256(src).hexdigest() == cal["source_sha256"]
    pairs, patches, _ = source.source_data()
    rows = []
    for ex, measured in zip(json.loads(src)["examples"], cal["pairs"], strict=True):
        i = next(i for i, p in enumerate(pairs) if p[:2] == ex["face"])
        rows.append(station(pairs[i], patches[i], ex, measured))
    a, b = rows
    r = catalogue.ratio(a["clock_ratio_bounds"], b["clock_ratio_bounds"])
    assert r[0] > 1
    return rounded(
        dict(
            release=cal["release"],
            run=cal["run"],
            manifest_sha256=cal["manifest_sha256"],
            counts_source_sha256=cal["source_sha256"],
            catalogue_sha256=sha256(raw).hexdigest(),
            trials_per_original_setting=cal["trials"],
            pairs=rows,
            ratio_of_ratios=r,
        )
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertion checks")
    print(json.dumps(record(), indent=2))
