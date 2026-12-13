"""Re-enrol one strict pair alone. Compare terminal sharp and exchange records."""

from hashlib import sha256
import json
from math import acos, hypot, sin, sqrt
from operator import index
from pathlib import Path

from ....reciprocal_seam.electric import repair_terms
from ...dynamics import PHASE_DENOMINATOR, RATE, Sector
from ...research.free_records.box import cli
from ..row_02.guide import MOUNT
from .eligible import PIN

HERE = Path(__file__).parent
EPS = 1e-7


def summary(f, moved):
    """Oriented from former double to former vacancy. Native radians per visit."""
    f = index(f)
    if moved not in (0, 1):
        raise ValueError("Need a sharp lower outcome")
    d = (6 * f + 9) / (2 * PHASE_DENOMINATOR)
    w = hypot(RATE, d)
    z = -d if moved else d
    p = (RATE * sin(w) / w) ** 2
    return dict(
        gap=2 * w,
        excess=RATE**2 / (w + z) if z > 0 else w - z,
        p1=p,
        p2=(RATE * sin(2 * w) / w) ** 2,
        odd=0.5 - z * p / RATE,
    )


def infer(p1, p2, odd, eps=EPS):
    """Interval inversion with independently calibrated RATE, plus folded reading."""
    a, b = p1 - eps, p1 + eps
    if a <= 0 or p2 <= eps or p2 + eps >= 4 * a:
        raise ValueError("Cannot resolve the transition")
    u, v = (p2 - eps) / (4 * b), (p2 + eps) / (4 * a)
    folded = [2 * acos(sqrt(v)), 2 * acos(sqrt(u))]
    gap = [2 * RATE * sqrt((1 - v) / b), 2 * RATE * sqrt((1 - u) / a)]
    ratios = [(0.5 - y) / x for y in (odd - eps, odd + eps) for x in (a, b)]
    excess = [
        h * (1 - r / hypot(1, r)) / 2
        for h, r in zip(gap, (max(ratios), min(ratios)), strict=True)
    ]
    return {
        k: [x - 1e-10, y + 1e-10]
        for k, (x, y) in dict(folded=folded, gap=gap, excess=excess).items()
    }


def compare(f, moved):
    write = repair_terms(6, 0, f)
    assert {(t.left, t.right, t.flux) for t in write} == {(4, 5, f + 3), (5, 4, f)}
    t = next(t for t in write if (t.left == 4) == moved)
    s = Sector(((0, 1),), {0: t.left, 1: t.right}, (t.flux,))
    assert s.exterior == (-3 - f, f)
    a, b = s.evolve(1)
    p1, p2, odd = (
        float(abs(b) ** 2),
        float(abs(s.evolve(2)[1]) ** 2),
        float(abs(a - b) ** 2 / 2),
    )
    exact = summary(f, moved)
    observed = dict(p1=p1, p2=p2, odd=odd)
    assert all(abs(v - exact[k]) < 1e-12 for k, v in observed.items())
    return dict(
        f=f,
        launch="UL" if moved else "LU",
        residual=list(s.exterior),
        terminal=observed,
        marked_second=2 * p1 * (1 - p1),
        native=exact,
        inferred=infer(p1, p2, odd),
    )


def read(mounted=False):
    base = HERE.parent / "slice202"
    raw = (HERE / "eligible.json").read_bytes()
    selected = json.loads(raw)
    long = (base / "long_13952.json").read_bytes()
    history = json.loads(long)
    assert history["manifest_sha256"] == selected["manifest_sha256"] == PIN
    root = MOUNT if mounted else base / "receipts/level202-r13952"
    assert sha256((root / "manifest.json").read_bytes()).hexdigest() == PIN
    classes = {"LU": {}, "UL": {}}
    for group in selected["issuer_index"]["groups"]:
        left, right = group["panels"]
        a, b = [history["panels"][k] for k in (left, right)]
        assert (a["gate_reference"], b["gate_reference"]) == (0, -1)
        assert all(a[k] == b[k] for k in ("charge_A", "write_AH", "birth_first"))
        assert a["write_AH"] in (-3, 0, 3) and a["charge_A"] - a["write_AH"] in (-3, 0)
        classes["UL" if a["write_AH"] else "LU"][left + "+" + right] = group["count"]
    n, m = [sum(v.values()) for v in classes.values()]
    assert n + m == selected["counts"]["settled_B_0"]
    mean = [
        (n * summary(f, False)["excess"] + m * summary(f, True)["excess"]) / (n + m)
        for f in (0, -1)
    ]
    return dict(
        release=selected["release"],
        run=selected["run"],
        manifest_sha256=PIN,
        eligible_sha256=sha256(raw).hexdigest(),
        history_sha256=sha256(long).hexdigest(),
        issuer_panels=classes,
        issuer_counts=dict(LU=n, UL=m),
        rate_error=EPS,
        isolated=[compare(f, h) for f in (0, -1) for h in (False, True)],
        controls=[compare(-3, False), compare(70, False)],
        mean_0_minus1=mean,
        common_integer_mean_floor=hypot(RATE, 1 / 72) - abs(m - n) / (72 * (n + m)),
        absolute_rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
