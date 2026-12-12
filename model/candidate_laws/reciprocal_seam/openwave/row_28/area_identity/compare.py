"""Compare inverse modular responses to proper and optical shell laws."""

import argparse
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import sys
from unittest.mock import patch

from ..static_cap import replay
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "response.json"
REFERENCE = "a75cb104049e7c431d2f4a49ab1211560319e885c425f061a3135258b49c36ac"
DIV = 10**6
CORNERS = 3 * 1280


def conditioned(w, u):
    """Inverse of diag(1/w) on flux changes summing to zero."""
    mean = np.average(u, weights=w)
    d = w * (u - mean)
    return (u - mean) @ d


def measure(caps, model, centre, row):
    assert centre["name"] == row["centre"]
    cap = caps.Cap(model, centre["centre"], 2 * np.arcsin(np.sqrt(row["nominal"])))
    assert len(cap.faces) == row["faces"] and abs(row["share"] - cap.share) < 1e-9
    side = np.cross(centre["centre"], centre["tangent"])
    angle = cap.polar / cap.edge
    profile = np.exp(-0.5 * (angle / 0.4) ** 2) * np.maximum(0, 1 - angle**2) ** 2
    u = profile * (model.dirs[cap.faces] @ side)
    u -= u.mean()
    area = model.area[cap.faces]
    dt = replay.disk(area, cap.polar, model.light["c_light"])
    w = area / (2 * np.pi * dt)
    assert (w > 0).all()
    free = w @ (u * u)
    flat = conditioned(w, u)
    assert 0 < flat <= free + 1e-12
    # An independent inverse on basis vectors e_i - e_last.
    A = np.diag(1 / w[:-1]) + 1 / w[-1]
    v = u[:-1] - u[-1]
    np.testing.assert_allclose(flat, v @ np.linalg.solve(A, v), rtol=1e-10)
    modes = cap.reduce()
    assert modes.gauge and modes.rho_floor == 1e-10
    x = modes.shifts_q(u)
    assert np.max(abs(x - modes.shifts_q(u + 1))) < 1e-10
    live = modes.resolved
    resp = (x[live] ** 2 / (modes.cos[live] * modes.eps[live])).sum()
    # For sin < 10^-10, cos > 0.999 and eps > 2 log(10^10).
    extra = x[~live] @ x[~live] / 45.0
    assert row["temperature"][0] - 1e-7 <= resp / free <= row["temperature"][0] + 1e-7
    assert row["temperature"][1] <= (resp + extra) / free + 1e-7
    n = int(round(cap.share * CORNERS))
    assert abs(cap.share * CORNERS - n) < 1e-8
    # One extra division outward on each side. No claim of certified roundoff.
    return dict(
        centre=centre["name"],
        nominal=row["nominal"],
        corners=n,
        unresolved=int(sum(~live)),
        pure_lower_bound=cap.pure_modes,
        gain=float(f"{free / flat:.8f}"),
        low=int(np.floor(resp / flat * DIV)) - 1,
        high=int(np.ceil((resp + extra) / flat * DIV)) + 1,
    )


def acquire(archive):
    assert replay.sha(replay.OUT) == REFERENCE
    ref = json.loads(replay.OUT.read_bytes())
    wiring, source = replay.wire(archive)
    assert ref["archive_sha256"] == source and ref["run_manifest_sha256"] == replay.PIN
    with (
        patch.dict(sys.modules),
        patch.object(sys, "path", [str(replay.LDC), *sys.path]),
    ):
        for m in ref["instruments"]:
            sys.modules.pop(m, None)
        import caps
        import chart
        import screen
        import vacuum

        for m in (caps, chart, screen, vacuum):
            assert replay.sha(Path(m.__file__)) == ref["instruments"][m.__name__]
        readings = {}
        for name in ("L3_registered", "L3_full"):
            model = screen.screen_model(chart.build(wiring, full=name == "L3_full"))
            places = {p["name"]: p for p in screen.centres(model)}
            readings[name] = [
                measure(caps, model, places[r["centre"]], r)
                for r in ref["charts"][name]["rows"]
            ]
    return dict(
        release=replay.RELEASE,
        manifest_sha256=replay.PIN,
        archive_sha256=source,
        prior_sha256=REFERENCE,
        readings=readings,
    )


def interval(rows, mode, ppm, fixed=None):
    """Exact rational b interval. Omit the open right singular point for proper."""
    assert mode in ("proper", "optical") and 0 <= ppm < DIV
    low = F(0)
    pole = F(CORNERS, max(r["corners"] for r in rows)) if mode == "proper" else None
    high = pole
    if fixed is not None:
        if fixed < 0 or (pole is not None and fixed >= pole):
            return None
        low = high = F(fixed)
    for i, j in product(rows, repeat=2):
        if i["centre"] != j["centre"]:
            continue
        a = (i["low"] * (DIV - ppm)) ** 2
        b = (j["high"] * (DIV + ppm)) ** 2
        m, n = i["corners"], j["corners"]
        slope = (a * m - b * n) if mode == "optical" else (b * m - a * n)
        rhs = CORNERS * (b - a)
        if slope < 0:
            low = max(low, F(rhs, slope))
        elif slope > 0:
            h = F(rhs, slope)
            high = h if high is None else min(high, h)
        elif rhs < 0:
            return None
    if (high is not None and high < low) or (pole is not None and low >= pole):
        return None
    return low, high


def margin(rows, mode, fixed=None):
    left, right = -1, DIV - 1
    while right - left > 1:
        mid = (left + right) // 2
        if interval(rows, mode, mid, fixed) is None:
            left = mid
        else:
            right = mid
    assert interval(rows, mode, right, fixed) is not None
    return right


def compare(rows):
    def panel(data):
        return dict(
            optical=margin(data, "optical"),
            proper=margin(data, "proper"),
            proper_unit=margin(data, "proper", 1),
            flat=margin(data, "optical", 0),
        )

    return dict(
        all_centres=panel(rows),
        separate={
            k: panel([r for r in rows if r["centre"] == k])
            for k in sorted({r["centre"] for r in rows})
        },
    )


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--create", action="store_true")
    p.add_argument("--archive", type=Path)
    args = p.parse_args()
    data = acquire(args.archive)
    data["extra_error_ppm"] = {k: compare(r) for k, r in data["readings"].items()}
    if args.create:
        with OUT.open("x") as fp:
            json.dump(data, fp, indent=2)
            fp.write("\n")
    assert data == json.loads(OUT.read_bytes())
    print(json.dumps(data["extra_error_ppm"], indent=2))


if __name__ == "__main__":
    main()
