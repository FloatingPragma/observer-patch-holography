"""Unequally spaced mirror check on the five-ping Arc receiver series."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import echo, geometry, law, receive, series


BASE = Path(__file__).parent
RESULT = BASE / "width.json"


def receivers(active):
    """Recover both stations and confirm that the listed crossings match the inputs."""
    log, data, left = receive.load("series", 0)
    _, _, right = receive.load("series", 15)
    if left["active_sha256"] != right["active_sha256"] or active["receipts"] != dict(
        home=left, relay=right
    ):
        raise ValueError("inconsistent series receipts")
    source, relay = log["faces"][0], log["faces"][15]
    h = data["rate"]
    shots = [
        [int(i + 1), int(j), float(h[i, j, 3])]
        for i, j in zip(*np.nonzero(h[:, :, 3]), strict=True)
    ]
    if shots != active["shots"]:
        raise ValueError("different shot record")
    for key, detector, sites, threshold in (
        ("back", "tx", source[1:], series.radar.RETURN),
        ("receive", "rx", relay[:2], series.radar.TRIGGER),
    ):
        listener = series.Listen(detector, threshold)
        for r in h[:, :, 1]:
            listener.accept(r[sites[0]] - r[sites[1]])
        if listener.crossings != active[key]:
            raise ValueError("incorrect threshold crossings")
        np.testing.assert_allclose(
            listener.samples, active[detector], atol=1e-9, rtol=0
        )
    for name, site in (("emit", source[1]), ("turn", relay[0])):
        if np.flatnonzero(h[:, site, 3]).tolist() != active[name]:
            raise ValueError("wrong drive event")
    if active["receive"] != active["turn"] or len(active["back"]) != 5:
        raise ValueError("missing turn or return")
    surf = geometry.chart(log["faces"])
    # Recheck all clock columns, including the retrospective endpoint alternative.
    ids = np.column_stack([active["emit"], active["back"]])
    unit = np.sqrt(surf.area / surf.area.sum())
    mid = h[:, :, 1] @ unit
    clock = dict(
        q=(h[:, :, 0] @ unit)[series.OFFSET :],
        p=mid[series.OFFSET :],
        clock=h[series.OFFSET :, source[0], 2],
    )
    recomputed = echo.read_clock(clock, ids - series.OFFSET)
    pin = np.sqrt(1.5) / (2 * surf.radius)
    recomputed["end_ratio"] = np.log(
        law.H * pin / 2 - mid[ids - 1] / (h[:, :, 2] @ unit)[ids - 1]
    )
    for key, matrix in recomputed.items():
        check = matrix[np.isfinite(matrix).all(1)]
        np.testing.assert_allclose(
            check, marks(active["forecast"][key]), atol=1e-10, rtol=0
        )
    x, y = surf.xyz[source], surf.xyz[relay]

    def midpoint(v):
        return v.sum(0) / np.linalg.norm(v.sum(0))

    chart = dict(
        sender=source,
        relay=relay,
        angles=np.arccos(np.clip(x @ y.T, -1, 1)).tolist(),
        dipole_midpoint_angle=float(np.arccos(midpoint(x[1:]) @ midpoint(y[:2]))),
    )
    return chart


def marks(trials):
    """Read only the measured phase pairs used by the original forecasts."""
    out = np.full((5, 2), np.nan)
    for held, trial in zip((1, 3, 4), trials, strict=True):
        if trial is None:
            continue
        for item, pair in zip((0, 2, held), trial["pairs"], strict=True):
            if np.isfinite(out[item]).any() and not np.array_equal(pair, out[item]):
                raise ValueError("different readings for one pulse")
            out[item] = pair
    good = np.isfinite(out).all(1)
    if not good[:4].all():
        raise ValueError("missing calibration or fourth echo")
    return out[good]


def fit(pairs):
    """General fixed delay family with unknown midpoint origin and angle."""
    t = np.mean(pairs, axis=1)
    v = np.diff(pairs, axis=1)[:, 0] / 2
    origin = t.mean()
    m = t - origin
    design = np.column_stack([np.cosh(m), np.sinh(m), np.cosh(v)])
    f = np.sinh(v)
    a, b, q = np.linalg.lstsq(design, f, rcond=None)[0]
    p2 = a * a - b * b
    valid = bool(a > 0 and p2 > q * q + 1e-13 and abs(q) < 1)
    return dict(
        q=float(q),
        p_squared=float(p2),
        width_over_pi=float(2 * np.arccos(q / np.sqrt(p2)) / np.pi) if valid else None,
        angle=float(np.arctan(np.sqrt(p2 - q * q))) if valid else None,
        residual_rms=float(np.sqrt(np.mean((design @ [a, b, q] - f) ** 2))),
        condition=float(np.linalg.cond(design)),
    )


def panel(pairs):
    """Compare actual half-times to the antipodal-width interpolation."""
    pairs = np.asarray(pairs, dtype=float)
    t = np.mean(pairs, axis=1)
    v = np.diff(pairs, axis=1)[:, 0] / 2
    if np.any(v <= 0) or np.any(np.diff(t) <= 0):
        raise ValueError("bad phase order")
    f = np.sinh(v)
    a, b = np.linalg.solve(np.column_stack([np.cosh(t), np.sinh(t)])[[0, 2]], f[[0, 2]])
    projected = a * np.cosh(t) + b * np.sinh(t)
    held = [1, *range(3, len(t))]
    angle = float(np.arctan(np.sqrt(a * a - b * b))) if a > abs(b) else None
    return dict(
        n=len(t),
        pairs=pairs.tolist(),
        midpoint=t.tolist(),
        half_time=v.tolist(),
        fixed_width_angle=angle,
        held_indices=[i + 1 for i in held],
        fixed_width_residual=(f - projected)[held].tolist(),
        half_time_residual=(v - np.arcsinh(projected))[held].tolist(),
        triples=[fit(pairs[i : i + 3]) for i in range(len(t) - 2)],
        full=fit(pairs),
    )


def audit():
    raw = (BASE / "series.json").read_bytes()
    data = json.loads(raw)
    active = data["active"]
    chart = receivers(active)
    clocks = {name: panel(marks(rows)) for name, rows in active["forecast"].items()}
    trips = np.array([active["emit"], active["back"]]).T
    np.testing.assert_allclose(
        np.array(clocks["writes"]["pairs"]),
        (trips - series.OFFSET - 77) * np.pi / 51,
        atol=1e-13,
    )
    # An address-independent timer can manufacture the same ideal answer.
    d = 51
    emit = trips[:, 0] - series.OFFSET
    timer = np.column_stack([emit, emit + 6])
    analytic = np.log(np.tan(np.pi * (timer - d) / (2 * d)))
    return dict(
        series_sha256=sha256(raw).hexdigest(),
        active_sha256=active["receipts"]["home"]["active_sha256"],
        events={k: active[k] for k in ("emit", "receive", "turn", "back")},
        muted={k: data["muted"][k] for k in ("receive", "turn", "back")},
        chart=chart,
        clocks=clocks,
        synthetic_timer=panel(analytic),
    )


if __name__ == "__main__":
    import argparse
    from ..diamonds.compare import verify

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = audit()
    if parser.parse_args().write:
        RESULT.write_text(json.dumps(result, allow_nan=False, indent=2) + "\n")
    else:
        verify(json.loads(RESULT.read_text()), result)
    for name, p in result["clocks"].items():
        print(
            name,
            p["fixed_width_angle"],
            np.round(p["half_time_residual"], 5),
            p["full"],
        )
