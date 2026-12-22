"""Screen, modular interval and conditional bulk predictions on the same receipts."""

import json
from pathlib import Path

import numpy as np

from ..unison.round_screen import bands, chords, field, response
from . import comparison, expansion, optical, phase, probe, receive


def screen(log, tape, surface):
    k, y, p, z, d, launch = bands.project(log, tape, surface, bands.modes(surface))
    stream = np.stack([y, p, z, d])
    if launch.any():
        raise ValueError("expected no impulse")
    panel = field.panel(k, surface.radius, [stream])
    return [r for r in panel["rows"] if r["passes"] == [log["passes"]]]


def interval(g, du, counts, hands):
    """Only the first and last wave-derived bins enter the fitted modular interval."""
    L, v, r, pred, _ = expansion.project(g, du)
    left = np.arctan2(v[1], v[0]) - np.pi / 2
    u = (np.arange(len(g) + 1) - 0.5) * du - left
    if min(u) <= 0 or max(u) >= np.pi:
        raise ValueError("outside proposed half circle")
    x = np.log(np.tan(u / 2))
    expected = np.diff(x) / L
    np.testing.assert_allclose(expected, du / pred, rtol=1e-11, atol=1e-12)
    actual, da, bias, dc = comparison.spin(counts, du)
    # Hand signs are held out of both endpoint measurements.
    starts, ends, axis, yes = phase._events(hands)
    keep = ends - starts >= 2
    score = phase._panel(
        dict(
            modular=phase.MU * expected,
            fixed=np.full(len(g), phase.MU * expected.mean()),
            empirical=actual * du * phase.MU,
        ),
        starts[keep],
        ends[keep],
        axis[keep],
        yes[keep],
    )

    def clocks(a, err):
        delta = a * du - expected
        held = slice(1, -1)
        return dict(
            increments=(a * du).tolist(),
            elapsed=float(a.sum() * du),
            elapsed_se=float(np.linalg.norm(err) * du),
            max_running_error=float(max(abs(np.cumsum(delta)))),
            held=comparison.score(a[held], err[held], 1 / pred[held]),
        )

    return dict(
        norm=float(L),
        first_optical=float(u[0]),
        last_optical=float(u[-1]),
        modular_ticks=(np.diff(x) / (2 * np.pi)).tolist(),
        elapsed=float(sum(expected)),
        free=clocks(actual, da),
        biased=clocks(bias, dc),
        long=score,
    )


def bulk(log, tape, surface, du, counts, g):
    """The latitudes and descendant rule are a proposed extension of the readings."""
    offset = int(np.flatnonzero(np.any(tape["rate"][:, :, 3], axis=1))[0])
    data = response.audit(log, tape, offset)
    pin = optical.step(tape)
    xyz = surface.xyz
    tetra = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])
    ids = np.argmax(tetra @ xyz.T, axis=1)
    ages = np.array([0, len(g) - 1, len(g) // 2])
    a, _, c, _ = comparison.spin(counts, du)

    def fit(width):
        u = np.pi / 2 + (ages - ages[-1]) * width
        parts = chords.compare(data, xyz[ids], np.log(np.tan(u / 2)), positive=True)
        inv = np.array(parts["inverse_real"])
        result = {}
        for label, raw in dict(
            wave=g, free=1 / a, biased=1 / c, static=np.ones_like(g)
        ).items():
            if label == "static":
                scales = raw
            else:
                L = expansion.project(raw, width)[0]
                scales = L * np.sin(width / 2) / np.tanh(L * width / (2 * raw))
            gains = np.repeat(scales[ages], [4, 2, 2])
            result[label] = chords.audit(inv / np.outer(gains, gains))
        doubled = dict(
            data, close=[dict(x, power=2 * x["power"]) for x in data["close"]]
        )
        control = chords.compare(
            doubled, xyz[ids], np.log(np.tan(u / 2)), positive=True
        )
        result["double_slope_input"] = dict(
            inverse_change=float(np.max(abs(inv - np.array(control["inverse_real"])))),
            max_descendant_error=control["max_descendant_error"],
        )
        result["max_descendant_error"] = parts["max_descendant_error"]
        result["rank_eigenvalues"] = parts["first_eigenvalues"]
        return result

    # At a different conversion the inferred angular mass and both spin rates
    # change. Store the nominal chart result and vary only optical labels as a diagnostic.
    return dict(
        active_bins=(ages + 1).tolist(),
        tetrahedron=ids.tolist(),
        calibration=du,
        pin=pin,
        channels=data,
        nominal=fit(du),
        optical_labels_only=fit(pin["du"]),
    )


def evaluate(name):
    log, tape, hands, receipts, lab = receive.load(name)
    s, du, active, counts, waves = receive.laboratory(log, lab)
    g = probe.read(s, waves) ** (-0.5)
    result = dict(receipts=receipts, interval=interval(g, du, counts, hands[active]))
    if name == "quiet":
        result["complete_screen"] = screen(log, tape, s)
    if name in ("horizon", "late"):
        result["sky"] = bulk(log, tape, s, du, counts, g)
    return result


if __name__ == "__main__":
    data = {n: evaluate(n) for n in receive.RUNS}
    for item in data["quiet"]["complete_screen"]:
        print(item["degree"], item["reports"], item["wave"], item["frozen"])
    for n in ["quiet", "vacuum", "horizon", "late", "rise", "outward", "frozen"]:
        i = data[n]["interval"]
        print(
            n,
            i["elapsed"],
            i["free"]["elapsed"],
            i["free"]["elapsed_se"],
            i["long"]["modular"]["nats_over_static_bound"],
        )
        if "sky" in data[n]:
            for mode in ("wave", "free", "biased", "static"):
                b = data[n]["sky"]["nominal"][mode]
                print(mode, b["curvature"], b.get("relative_error"))
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )
