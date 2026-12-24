"""Check the recorded second-variation test by independent calculations."""

from hashlib import sha256
import json

import numpy as np
from scipy.linalg import expm
from scipy.stats import chi2, ncx2

from ...chime import ports
from ...unison_loom import connection, reader
from . import sector


def source():
    pin = "L2-826093"
    root = sector.source.records.generate.HERE
    manifest = (root / "spindle.json").read_bytes()
    assert (
        sha256(manifest).hexdigest()
        == "60387bd7af392ac3c32bea115c64988114cf914d4c637d4ad2f3a92346c12aee"
    )
    _, info, tape = sector.source.extract(
        ("sample", pin, root / "sample" / "spindle", json.loads(manifest)[pin])
    )
    return pin, info, tape


def test_curvatures_on_supplied_settings():
    # These are checks on the mathematical detector, with no simulated answers.
    _, info, tape = source()
    m = reader.layout(info)
    U = reader.pulses(ports.H[m.port], (tape["lo"][0] - tape["hi"][0]) / np.sqrt(12))
    edges = connection.Mesh(info)
    gains = sector.source.words(info, m)[0]
    U, _ = edges.step(U, np.zeros_like(U), gains[:, 2] - gains[:, 0])
    W = edges.loops(U)
    ab = connection.channels(W)[:, [0, 2]]

    # Vary the ring by the ordinary matrix exponential on its right.
    def differential(T):
        r = 0.0005
        delta = 2 * np.eye(5) - expm(1j * r * T) - expm(-1j * r * T)
        return (W @ delta).trace(axis1=1, axis2=2).real / (r * r * np.trace(T @ T).real)

    basis = np.eye(5)

    def pair(i, j):
        x = np.outer(basis[i], basis[j])
        return x + x.T

    k3 = sum(differential(pair(i, j)) for i, j in [(0, 1), (0, 2), (1, 2)]) / 3
    k2 = differential(pair(3, 4))
    np.testing.assert_allclose(k2, differential(np.diag([0, 0, 0, 1, -1])), atol=1e-8)
    K = differential(-1j * connection.Y)
    np.testing.assert_allclose(
        ab @ sector.LINEAR.T, np.column_stack((k3, k2, K, k3 - k2)), atol=5e-8, rtol=0
    )


def test_one_delivery():
    key, info, tape = source()
    stored = json.loads((sector.HERE / "sector.json").read_bytes())["cases"][key]
    actual = sector.moments(info, tape)
    triples = tape["rate"][:, :, 0] / 3
    doubles = tape["rate"][:, :, 2] / 2
    for label, (start, stop) in sector.WINDOWS.items():
        cut = slice(start - 1, stop)
        x = triples[cut].ravel()
        y = doubles[cut].ravel()
        vec = np.stack([x, y, (2 * x + 3 * y) / 5, x - y])
        row = stored[label]
        check = sector.metrics(actual[label])
        assert x.size == row["n"] == check["n"]
        for name in row:
            np.testing.assert_allclose(row[name], check[name], rtol=1e-10, atol=1e-9)
        np.testing.assert_allclose(row["means"], vec.mean(1))
        np.testing.assert_allclose(np.dot(x - y, x - y) * 12 / 13, row["chi"])
        cov = np.cov(vec[:2], bias=True) - (1 - 1 / len(x)) * np.diag([1 / 3, 3 / 4])
        np.testing.assert_allclose(cov[np.triu_indices(2)], row["covariance"])
        selected = []
        for t in range(3, len(triples), 2):
            if t < start or (stop and t > stop):
                continue
            k = 2 * triples[t - 2 : t + 1] + 3 * doubles[t - 2 : t + 1]
            selected.extend(k[1, k[0] + k[2] < 0] / 5)
        assert len(selected) == row["selected"]
        if selected:
            np.testing.assert_allclose(np.mean(selected), row["selected_mean"])


def test_group_controls():
    data = json.loads((sector.HERE / "sector.json").read_bytes())
    assert len(data["cases"]) == 180
    assert np.isclose(sector.NOISE[2, 2], 97 / 300)
    assert np.isclose(sector.NOISE[3, 3], 13 / 12)
    for level, expected in (("L2", (133, 26)), ("L3", (4, 3))):
        cases = [v for k, v in data["cases"].items() if k.startswith(level)]
        reject = reverse = 0
        for record in cases:
            t = record["2+"]
            reject += int(t["equality"] > sector.CUT)
            assert t["n"] == sum(
                record[w]["n"] for w in ("2-8", "9-24", "25-64", "65+")
            )
            for w in record.values():
                if not w["n"]:
                    continue
                assert w["blank"] < sector.CUT
                if w["selected"]:
                    assert w["selected_mean"] + sector.Z * w["selected_se"] > 0
            a, b = record["2-8"], record["65+"]
            if (
                b["n"]
                and a["means"][3] > sector.Z * a["se"][3]
                and b["means"][3] < -sector.Z * b["se"][3]
            ):
                reverse += 1
                assert all(r["means"][2] > sector.Z * r["se"][2] for r in (a, b))
        assert (reject, reverse) == expected
        for w, p in data["panels"][level].items():
            rows = [v[w] for v in cases if v[w]["n"]]
            assert sum(r["n"] for r in rows) == p["n"]
            np.testing.assert_allclose(
                np.average(
                    [r["means"] for r in rows], axis=0, weights=[r["n"] for r in rows]
                ),
                p["means"],
            )
            np.testing.assert_allclose(sum(r["chi"] for r in rows), p["chi"])
            assert chi2.sf(p["chi"], p["n"]) <= np.exp(-p["equality"]) + 1e-100
            if p["rms_low"]:
                lam = p["n"] * p["rms_low"] ** 2 * 12 / 13
                assert ncx2.sf(p["chi"], p["n"], lam) < sector.ALPHA
