"""Predict negative-work labels without using the work-meter errors."""

import json
import numpy as np

from ...chime import ports
from ...unison_loom import connection, reader
from .read import HERE, paired, prices, work, score, ENDPOINTS

COUNT = 3 * 3 * 3 * 14
N = 24


def predict(info, contrast, f, alternate=False):
    layout = reader.layout(info)
    mesh = connection.Mesh(info)
    np.testing.assert_array_equal(layout.pair, mesh.ends)
    z = contrast / np.sqrt(12)
    if alternate:
        U = reader.pulses(ports.H[layout.port], z)
    else:
        c = np.expm1(1j * np.sqrt(connection.S) * contrast / 2)[:, None, None]
        U = np.eye(5) + c * ports.P[layout.port] + c.conj() * ports.Q[layout.port]
    E = np.zeros_like(U)
    field = [np.zeros(len(layout.pair))]
    for gain in f:
        if alternate:
            _, gradient = reader.loops_and_gradient(layout, U)
            E += gain[:, None, None] * reader.Y - reader.H * gradient
            U = U @ reader.drift(E)
        else:
            U, E = mesh.step(U, E, gain)
        field.append(E[:, :3, :3].trace(axis1=1, axis2=2).imag)
    old, new = np.array(field[:-1]), np.array(field[1:])
    return np.stack([(f * (2 * old + f)).sum(1) / 12, (f * (old + new)).sum(1) / 12])


def covariances(f, mesh, joint):
    T = len(f)
    lag = np.eye(T, k=-1)
    H = np.vstack((2 * lag, lag + np.eye(T))) / 12
    L = H @ np.tri(T)
    modes = f @ prices.kick_matrix(mesh)
    return dict(
        opening=3 * (H @ H.T) * np.tile(f @ f.T, (2, 2)),
        loop=(39 / 25) * (L @ L.T) * np.tile(modes @ modes.T, (2, 2)),
        joint=joint,
    )


def contributions(weights, x, K):
    T = len(weights)
    upper = K.reshape(2, T, 2, T).max((0, 2))
    return {
        k: score(weights @ v, weights @ C @ weights, COUNT)
        for k, v, C in (
            ("first", x[0], K[:T, :T]),
            ("mid", x[1], K[T:, T:]),
            ("upper", x.max(0), upper),
        )
    }


def report(info, tape):
    _, f, mesh = work.currents(info, tape)
    f = f[:N]
    y, Z = prices.instruments(tape)
    _, joint, _, _, meters = paired(mesh, f, y[:N], Z[:N])
    H = covariances(f, mesh, joint)
    contrast = tape["lo"][0] - tape["hi"][0]
    chart = {k: info[k] for k in ("neighbors", "faces", "ballots", "partners", "level")}
    model = predict(chart, contrast, f)
    upper = model.max(0)
    change = 0
    for trial in (
        predict(chart, contrast, f, True),
        predict(chart, np.nextafter(contrast, np.copysign(np.inf, contrast)), f),
    ):
        change = max(change, float(abs(trial - model).max()))
        assert change <= 0.0001 and np.array_equal(trial.max(0) < 0, upper < 0)
    var = joint.diagonal().reshape(2, N).sum(0)
    w = np.where(var > 0, np.maximum(0, -upper) / np.maximum(var, 1e-12), 0.0)
    row = dict(
        selected=(np.flatnonzero(w) + 1).tolist(),
        weights=w.tolist(),
        shift=change,
        first=(model[0] @ w).item(),
        mid=(model[1] @ w).item(),
        upper=(upper @ w).item(),
        predictions=model.tolist(),
    )
    for key, K in H.items():
        x = np.stack([meters[i][key][0] for i in ENDPOINTS])
        for i, k in enumerate(ENDPOINTS):
            s = slice(i * N, (i + 1) * N)
            np.testing.assert_allclose(K[s, s], meters[k][key][1], atol=1e-9)
        row[key] = contributions(w, x, K)
    return row


def total(rows):
    out = dict(
        selected=sum(len(d["selected"]) for d in rows),
        weight=sum(sum(d["weights"]) for d in rows),
    )
    for k in (*ENDPOINTS, "upper"):
        out[k] = sum(d[k] for d in rows)
    for m in ("opening", "loop", "joint"):
        out[m] = {}
        for k in (*ENDPOINTS, "upper"):
            out[m][k] = score(
                sum(d[m][k]["value"] for d in rows),
                sum(d[m][k]["se"] ** 2 for d in rows),
                COUNT,
            )
    return out


def run():
    rows = {key: report(i, t) for key, i, t in work.records.cases(work.ROOT)}
    return dict(
        manifest=work.records.booking.digest(work.ROOT / "manifest.json"),
        cases=rows,
        pooled=total(list(rows.values())),
        omit=total([v for k, v in rows.items() if "246191" not in k]),
    )


if __name__ == "__main__":
    data = run()
    (HERE / "model.json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    for k in ("pooled", "omit"):
        print(k, data[k])
