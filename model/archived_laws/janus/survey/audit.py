"""Recover the two fresh channels from delivered pages, then test their survey geometry."""

from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
import json
from math import log

from ..entropy.check import plus, scaled, times, pole
from .fisher import test_calibration, curvature
from .tensor import transfer_test
from .ceiling import certificate as local_ceiling
from .interval import certificate, rational

ROOT = Path(__file__).resolve().parents[1] / "records" / "survey"
SETTINGS = ("00", "01", "10", "11")
ARMS = ("11", "12", "21", "22")
DEN = 4 * 40**2


def sign(c):
    return 1 if c == "+" else -1


def factors(s, prod):
    # Numerator of 1 + prod * contrast, in tenths.
    return (10 + 10 * prod, 0) if s == "1" else (10, 2 * prod)


def projected(weighted, f):
    result = defaultdict(lambda: (0, 0))
    for w, x in weighted.items():
        label = f(w)
        result[label] = plus(result[label], x)
    return dict(result)


def channel(setting):
    data = (ROOT / f"{setting}.json").read_bytes()
    doc = json.loads(data)
    words = doc.pop("words")
    masks = doc.pop("masks")
    assert masks == {
        f"{h}.{t}": ("ABU" if h != 19 and t == first else "ABUV")
        for h, first in ((4, 5), (12, 6), (19, 9))
        for t in range(first, 10)
    }
    assert doc == dict(
        setting=setting,
        seed=321,
        homes=20,
        order=2,
        ordering="11,12,21,22 openings then first poles 1..2 twice then second poles 0..11 twice, last varies fastest",
        columns="A B U V as xyw, requests 1,1 then setting",
    )
    groups = {s: defaultdict(lambda: (0, 0)) for s in ARMS}
    q, r = map(int, setting)
    for (s, f, g, u, v), w in zip(
        product(ARMS, (1, 2), (1, 2), range(12), range(12)), words, strict=True
    ):
        assert len(w) == 12 and set(w) <= {"+", "-"}
        assert all((w[k] == w[k + 1]) == (w[k + 2] == "+") for k in range(0, 12, 3))
        assert (w[2] == "+", w[5] == "+") == tuple(x == "1" for x in s)
        assert (w[1] == "+", w[4] == "+") == (f == 1, g == 1)
        groups[s][w] = plus(groups[s][w], times(pole(q, u), pole(r, v)))
    correlations = {}
    for s, dist in groups.items():
        assert plus(*dist.values()) == (DEN, 0)
        assert len(dist) == 64 // (2 ** setting.count("1"))
        for w, x in dist.items():
            assert x == times(
                factors(setting[0], sign(w[2]) * sign(w[8])),
                factors(setting[1], sign(w[5]) * sign(w[11])),
            )
        correlations[s] = plus(
            *(
                scaled(sign(w[2]) * sign(w[5]) * sign(w[8]) * sign(w[11]), x)
                for w, x in dist.items()
            )
        )
    assert len(set(correlations.values())) == 1
    expected = {
        "00": (DEN // 5, 0),
        "01": (0, DEN // 5),
        "10": (0, DEN // 5),
        "11": (DEN, 0),
    }
    assert correlations["11"] == expected[setting]

    # Average over the two possible sign orientations of each match class.
    def both(i, j, retain):
        return projected({w: x for s in (i, j) for w, x in groups[s].items()}, retain)

    assert both("11", "22", lambda w: w[6:9]) == both("12", "21", lambda w: w[6:9])
    assert both("11", "22", lambda w: w[9:]) == both("12", "21", lambda w: w[9:])
    return dict(
        trials=len(words),
        sha256=sha256(data).hexdigest(),
        available=masks,
        joint_words_per_arm=len(groups["11"]),
        signed_product_over_6400=correlations["11"],
    )


def analyze():
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    settings = {s: channel(s) for s in SETTINGS}
    ordinary = F(1, 6)
    n, d = rational(ordinary)
    for z in (F(0), F(1, 3), F(1, 2), F(9, 10)):
        R, R1, R2, _ = curvature(ordinary, z)
        x = z * z
        b = n * d.d() - n.d() * d
        assert n.at(x) / d.at(x) == R
        assert -2 * z * b.at(x) / d.at(x) ** 2 == R1
        assert (
            -2 * b.at(x) / d.at(x) ** 2
            - 4 * x * (b.d() * d - 2 * b * d.d()).at(x) / d.at(x) ** 3
            == R2
        )
    ref = test_calibration(ordinary, F(1, 2))
    unit = test_calibration(ordinary, F(1, 3))
    ratio = ref["minus_dR_dz"] / unit["minus_dR_dz"]
    assert ratio > log(3) / log(2)
    return dict(
        complete_runs=sum(m["trials"] for m in settings.values()),
        channels=settings,
        single_reference=transfer_test(),
        local_ceiling=local_ceiling(),
        curvature_checks=[
            unit,
            ref,
            test_calibration(F(1, 2), F(1, 2)),
            test_calibration(F(1, 100), F(1, 2)),
        ],
        interval_proof=certificate(),
        area_slope_ratio=ratio,
        target_ratio=log(3) / log(2),
        held_out_residual=ref["score_slope"] - ratio * unit["score_slope"],
    )


if __name__ == "__main__":
    print(json.dumps(analyze(), sort_keys=True, indent=2))
