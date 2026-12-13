"""Infer a local relativistic approximation from two sharp returns. Test new currents."""

from hashlib import sha256
import json
from math import cos, pi, sqrt
from pathlib import Path

from ...research.free_records.box import cli
from ...runner import check
from . import staggered as s
from . import two_edges as current

PAD = 1e-10
LIMIT = 0.1
ANGLES = (0.025, 0.05, LIMIT, pi / 2)


def expand(low, high):
    return [low - PAD, high + PAD]


def infer(first, second, order):
    line = s.infer(first, second, order)
    m, n = line["kinetic_inertia"]
    p, q = line["crossing"]
    x, y = line["half_gap"]
    if not (0 < x <= y < pi / 2 and 0 < p <= q < 1):
        raise ValueError("Need an open near gap")
    a, b = expand(m * m / 3 + cos(y) / q, n * n / 3 + cos(x) / p)
    h2 = n * n + 4 * cos(x) / p - 4
    c = m * m + 4 * cos(y) / q - 4
    if c <= 0:
        raise ValueError("Need an open far gap")
    bound = n * n / (144 * (1 - LIMIT**2 / 12)) + h2 / (16 * (1 - LIMIT**2 / 4)) + PAD
    return dict(
        inertia=expand(m, n),
        half_gap=expand(x, y),
        inverse_speed_squared=[a, b],
        speed=expand(1 / sqrt(b), 1 / sqrt(a)),
        effective_rest=expand(m / b, n / a),
        far_squared=expand(c, h2),
        remainder=bound,
        kinetic_error_upper=bound * LIMIT**6 / (12 * m**3) + PAD,
    )


def predict(fit, k):
    """Enclose the fitted current and the model discrepancy on the slow interval."""
    m, n = fit["inertia"]
    a, b = fit["inverse_speed_squared"]
    lo, hi = expand(k / sqrt(n * n + b * k * k), k / sqrt(m * m + a * k * k))
    error = None
    if 0 < k <= LIMIT:
        error = fit["remainder"] * k**5 / (2 * (m * m + a * k * k) ** 1.5) + PAD
    return dict(fit=[lo, hi], error_upper=error)


def read(mounted=False):
    raw = Path(s.__file__).with_suffix(".json").read_bytes()
    src = json.loads(raw)
    if mounted:
        check(s.read(True), src)
    info, links = s.wiring(mounted)
    for key in ("release", "seed", "manifest_sha256", "archive_sha256"):
        assert info[key] == src[key]
    assert list(s.PATH) == src["path"] and src["origin"] == 40
    assert src["local_counts_per_sweep"] == 6 and src["stops"][:2] == [1, 2]
    assert src["trials"] == s.TRIALS
    panels = {}
    for f in (-1, 0):
        data = src["panels"][str(f)]
        pair = data["home"][:2]
        fit = infer(*pair, data["order"])
        sector, pos, _ = s.book(links, f)
        assert (43, 40) in [sector.edges[j] for j in sector.layers[0]]
        assert len(sector.layers) == 6
        tests = []
        for k in ANGLES:
            forecast = predict(fit, k)
            rates = current.ports(sector, pos, current.prepare(f, k, 1))
            lo, hi = current.current(rates)
            marked = rates[2] - rates[0]
            a, b = forecast["fit"]
            allowance = forecast["error_upper"] or 0
            tests.append(
                dict(
                    k=k,
                    **forecast,
                    rates=rates,
                    observed=[lo, hi],
                    marked=marked,
                    overlaps_fit=max(lo, a) <= min(b, hi),
                    overlaps_with_allowance=max(lo, a - allowance) <= min(b, hi),
                )
            )
        panels[str(f)] = dict(home=pair, **fit, checks=tests)
    return dict(
        release=src["release"],
        manifest_sha256=src["manifest_sha256"],
        source_sha256=sha256(raw).hexdigest(),
        holders=[43, 40],
        absolute_error=current.ERROR,
        slow_limit=LIMIT,
        panels=panels,
        absolute_rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
