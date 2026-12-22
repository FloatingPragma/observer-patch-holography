"""Conditional field energy from delivered contacts and first opening differences."""

import json
from pathlib import Path
import numpy as np

from ...chime import ports
from ...unison_loom import reader, connection
from .. import records, response

HERE = Path(__file__).parent
RELAY = HERE.parent / "relay"
H = 1 / 3
COLUMNS = ("K", "V", "Hstar", "work", "remainder")


def dot(x, y):
    return float(np.vdot(x, y).real / 5)


def weights(info):
    return 6 / np.bincount(np.asarray(info["faces"]).ravel())


def potential(rate, w):
    return float(w @ (1 - (rate[..., 0] + rate[..., 2]) / 5))


def evolve(info, contrast, current, *, reference=False, central=None):
    """No field snapshots, later signs, pole fit or inferred continuum."""
    chart = reader.layout(info)
    w = weights(info)
    phase = np.sqrt(1 / 3) * contrast / 2
    if reference:
        mesh = connection.Mesh(info)
        np.testing.assert_array_equal(mesh.ends, chart.pair)
        c = np.expm1(1j * phase)[:, None, None]
        U = np.eye(5) + c * ports.P[chart.port] + c.conj() * ports.Q[chart.port]

        def observe(U):
            loops, b = mesh.evaluate(U)
            V = float(np.sum(w * (1 - np.trace(loops, axis1=1, axis2=2).real / 5)))
            return V, b
    else:
        U = reader.pulses(ports.H[chart.port], phase)

        def observe(U):
            rate, b = reader.loops_and_gradient(chart, U)
            return potential(rate, w), b

    E = np.zeros_like(U)
    V, B = observe(U)
    results = [(0, V, V, 0, 0)]
    for f in current:
        injection = f[:, None, None] * connection.Y
        if reference:
            U, P = mesh.step(U, E, f, B)
            work = dot((E + P) / 2, injection)
        else:
            P = E + injection - H * B
            U = U @ reader.drift(P)
            work = float(f @ (connection.central(E) + connection.central(P)) / 12)
        Vnew, Bnew = observe(U)
        remainder = Vnew - V - H / 2 * dot(P, B + Bnew)
        if central is not None:
            central.append(connection.central(P).copy())
        kinetic = dot(P, P) / 2
        energy = kinetic + Vnew - H / 2 * dot(P, Bnew)
        results.append((kinetic, Vnew, energy, work, remainder))
        E, B, V = P, Bnew, Vnew
    return np.array(results)


def panel(info, tape, stop):
    _, end, gain, _ = response.observed(info, tape)
    contrast = tape["lo"][0] - tape["hi"][0]
    f = gain[:stop]
    rows = evolve(info, contrast, f)
    check = evolve(info, contrast, f, reference=True)
    shifted = evolve(info, np.nextafter(contrast, np.copysign(np.inf, contrast)), f)
    drift = np.diff(rows[:, 2]) - rows[1:, 3] - rows[1:, 4]

    def gap(x):
        return float(np.max(np.abs(x)))

    err = dict(
        reference=gap(check - rows), rounded=gap(shifted - rows), balance=gap(drift)
    )
    if max(err.values()) > 1e-7 or np.any(rows[:, 2] <= 0):
        raise ValueError(err)
    readings = (tape["lo"] + tape["hi"]) / 2
    work = ((readings[:stop] + readings[1 : stop + 1]) * f).sum(1) / 12
    w = weights(info)
    traces = np.array([potential(y, w) for y in tape["rate"][: stop + 1]])
    return dict(series=rows.tolist(), errors=err), end[:stop], f, work, traces


def compare(cases, release, stop):
    a, b, c = [cases[x] for x in ("a", "b", "sham")]
    assert a[0] == c[0]
    for m, n in zip(a[1:], c[1:]):
        np.testing.assert_array_equal(m, n)
    np.testing.assert_array_equal(a[1][:-1], b[1][:-1])
    assert np.any(a[1][-1] != b[1][-1])
    delta = a[2] - b[2]
    assert (np.flatnonzero(np.any(delta, axis=1)) + 1).tolist() == [release, stop]
    diff = np.array(a[0]["series"]) - np.array(b[0]["series"])
    np.testing.assert_array_equal(diff[:release], 0)
    residual = float(np.max(abs(a[4] - b[4] - diff[:, 1])))
    if residual > 1e-7:
        raise ValueError("loop difference")
    work = a[3] - b[3]
    se = np.sqrt((delta**2).sum(1) / 24)
    np.testing.assert_allclose(work[se == 0], diff[1:, 3][se == 0], atol=1e-7, rtol=0)
    i = release - 1
    return dict(
        release=release,
        first_gain=stop,
        arms={k: v[0] for k, v in cases.items()},
        release_difference=diff[release].tolist(),
        last_equal_difference=diff[stop - 1].tolist(),
        first_gain_difference=diff[-1].tolist(),
        loop_error=residual,
        release_meter=float(work[i]),
        release_se=float(se[i]),
    )


def run():
    paired = json.loads((RELAY / "result.json").read_bytes())
    root = RELAY / "sample"
    assert records.booking.digest(root / "manifest.json") == paired["manifest"]
    settings = paired["cases"]
    data = {k: {} for k in settings}
    for name, info, tape in records.cases(root):
        _, key, arm = name.split("/")
        data[key][arm] = panel(info, tape, settings[key]["first_gain"])
    return dict(
        manifest=paired["manifest"],
        columns=COLUMNS,
        cases={
            k: compare(p, settings[k]["release"], settings[k]["first_gain"])
            for k, p in data.items()
        },
    )


if __name__ == "__main__":
    result = run()
    (HERE / "result.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
    for k, d in result["cases"].items():
        print(
            k,
            np.round(d["release_difference"], 6),
            round(d["last_equal_difference"][2], 6),
            round(d["release_meter"] / d["release_se"], 3),
        )
