"""Two timing comparisons on the same charged circulation, without a fitted scale."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import acos, cos, log, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "row_26/catalogue_source/readings.json"


def clock(history, work, p0, p1):
    """Infer one kick length two ways. No face frequency or area in the inverse."""
    x, y, z = map(F, history[:3])
    plus, minus = map(F, work)
    v = 1 - 2 * p0
    if y == 0 or plus == minus or plus + minus <= 0 or not 0 < v < 1:
        raise ValueError("Need a resolved turn, work difference and visibility")
    c = (x + z) / (2 * y)
    if not -1 < c < 1:
        raise ValueError("No oscillation")
    angle = acos((1 - 2 * p1) / v)
    gap = float(plus + minus) / -log(v)
    predictions = [x, y, z]
    for _ in range(2):
        predictions.append(2 * c * predictions[-1] - predictions[-2])
    return dict(
        visibility=v,
        proposed_lapse=sqrt(1 - v**2),
        cosine=str(c),
        later=list(map(str, predictions[3:])),
        gap=gap,
        from_arrivals=angle / float(abs(plus - minus)),
        from_noise=sqrt(1 - float(c**2)) / gap,
        phase_per_gap=acos(float(c)) / gap,
    )


def bounded(z, trials):
    """Use the original simultaneous bounds on the simulated binomial means."""
    direct = z["direct"]
    x = [F(r["X"]) for r in direct]
    work = direct[0]["work"]
    means = [r["lower_transfer"] for r in direct]
    point = clock(x, work, *means[:2])
    assert point["later"] == list(map(str, x[3:5]))
    e = sqrt(log(20 / 0.01) / (2 * trials))
    p, q = [n / trials for n in z["counts"][:2]]
    corners = [clock(x, work, p + i * e, q + j * e) for i in (-1, 1) for j in (-1, 1)]
    ranges = {}
    for name in ("from_arrivals", "from_noise", "proposed_lapse", "visibility"):
        c = [r[name] for r in corners]
        assert min(c) < point[name] < max(c)
        ranges[name] = [min(c) - 1e-10, max(c) + 1e-10]
    return dict(faces=z["face"], owners=z["formed"], means=point, bounds=ranges)


def ratio(a, b):
    return [a[0] / b[1] - 1e-10, a[1] / b[0] + 1e-10]


def comparison(a, b):
    ra, rb = a["bounds"], b["bounds"]
    ratios = {k: ratio(ra[k], rb[k]) for k in ra}
    lo, hi = ratios["from_noise"]
    assert lo < 1 < hi < ratios["proposed_lapse"][0]
    assert (
        ratios["from_arrivals"][0]
        < 1
        < ratios["proposed_lapse"][1]
        < ratios["from_arrivals"][1]
    )
    return ratios


def rounded(v):
    if isinstance(v, dict):
        return {k: rounded(w) for k, w in v.items()}
    if isinstance(v, list):
        return [rounded(w) for w in v]
    return round(v, 12) if isinstance(v, float) else v


def read():
    raw = SOURCE.read_bytes()
    data = json.loads(raw)
    guide = json.loads((HERE.parent / "record.json").read_bytes())
    assert data["manifest_sha256"] == guide["manifests"][data["run"]]
    a, b = [bounded(z, data["trials_per_setting"]) for z in data["examples"]]
    assert a["faces"] == [38077, 38078] and b["faces"] == [77348, 77458]
    v = a["means"]["visibility"] ** 3
    d = a["means"]["from_arrivals"]
    return rounded(
        dict(
            release=data["release"],
            run=data["run"],
            manifest_sha256=data["manifest_sha256"],
            source_sha256=sha256(raw).hexdigest(),
            trials=data["trials_per_setting"],
            pairs=[a, b],
            ratio=comparison(a, b),
            prediction=dict(
                faces=[16875240, 16875241],
                visibility=v,
                opening=(1 - v) / 2,
                next=(1 - v * cos(d)) / 2,
                later=a["means"]["later"],
                time_ratio=1,
                lapse_ratio=a["means"]["proposed_lapse"] / sqrt(1 - v**2),
            ),
        )
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the receipt checks")
    print(json.dumps(read(), indent=2))
