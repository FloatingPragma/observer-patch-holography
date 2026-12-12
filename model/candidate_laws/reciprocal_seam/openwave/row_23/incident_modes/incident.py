"""Independent calibrated probes and a strict-pair phase comparison on Level 202."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[2] / "particles/observer_census/free_modes"
LDC = HERE.parents[6] / "large-defect-collider"
ARCHIVE = Path(
    "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r3000"
)
OUTPUT = HERE / "readings.json"
DIV = 10**12


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def hit(z):
    return [round((1 + a) * DIV / 2) for a in (float(z.real), float(z.imag))]


def acquisition(archive, ldc):
    m = json.loads((STUDY / "modes.json").read_text())
    raw = archive / "face-field/manifest.json"
    assert sha(archive / "manifest.json") == m["manifest_sha256"]
    assert sha(raw) == m["chart_sha256"]
    a = json.loads(raw.read_text())
    edges = [r[:2] for r in a["chart_edges_and_initial_outward_thirds"]]
    faces = a["declared_faces_by_offset"]
    C = np.zeros((193, 27), int)
    for j, face in enumerate(faces):
        for x, y in zip(face, face[1:] + face[:1], strict=True):
            C[edges.index(sorted([x, y])), j] = 1 if x < y else -1
    lam, u = np.linalg.eigh(C.T @ C)
    u *= np.sign(u[np.argmax(abs(u), axis=0), np.arange(27)])
    assert max(abs(lam - np.array([m["lambda"] for m in m["modes"]]))) < 1e-11
    den = 10**11
    cases = {}

    def case(v):
        return dict(denominator=str(den), numerators=list(map(str, v)), steps=6)

    for i in range(27):
        initial = C @ np.rint(u[:, i] * den / np.sqrt(lam[i])).astype(np.int64)
        cases[str(i)] = case(initial)
        cases["rev" + str(i)] = case(-initial)
    photo = STUDY / "photon/readings.json"
    assert [0, 43] in json.loads(photo.read_text())["all_matched_openings"]
    transfer = np.zeros(len(edges), np.int64)
    transfer[71] = -3 * den
    cases["source"] = case(transfer)
    engine = ldc / "docs/LSS/electric-field.js"
    assert sha(engine) == m["collider_electric_field_sha256"]
    payload = dict(engine=str(engine.resolve()), faces=faces, edges=edges, cases=cases)
    y = json.loads(
        subprocess.check_output(
            ["node", STUDY / "photon/receiver.mjs"], input=json.dumps(payload).encode()
        )
    )

    def scaled(key):
        return np.asarray(y[key], float) / (den * 9.0 ** np.arange(7)[:, None])

    responses = np.stack([scaled(str(i)) for i in range(27)])
    for i in range(27):
        assert np.array_equal(responses[i], -scaled("rev" + str(i)))
    light = np.arccos(1 - lam / 18)
    for j, phi in enumerate(light):
        t = np.arange(7)
        expect = np.cos((t + 0.5) * phi) / np.cos(0.5 * phi)
        assert np.max(abs(responses[j] - expect[:, None] * responses[j, 0])) < 5e-10
    # Ground fluctuations on each electric contact.
    omega = np.sqrt(lam * (1 - lam / 36))
    coeff = (C @ u) * np.sqrt(18 / (2 * omega))
    table = []
    for site in m["sharp"]["strict_seams"]:
        e, q = site["edge"], site["nonzero"]
        kick = q / 54
        # Direct word propagation with moved and unchanged phases at
        # the same local field, averaged over oscillator quadratures.
        nodes, w = np.polynomial.hermite.hermgauss(32)
        x = np.sqrt(2) * nodes
        w /= np.sqrt(np.pi)
        field = x[:, None] * coeff[e]
        terms = np.exp(1j * ((field + q) ** 2 - field**2 - q * q) / 108)
        vacuum = w @ terms
        excited = (w * x * x) @ terms
        zero = np.exp(1j * q * q / 108) * np.prod(vacuum)
        assert (
            abs(zero - np.exp(1j * q * q / 108 - 0.5 * kick**2 * np.sum(coeff[e] ** 2)))
            < 1e-12
        )

        def respond(t):
            return hit(zero * np.exp(1j * ((t + q) ** 2 - t * t - q * q) / 108))

        trials = []
        for j in range(27):
            t = responses[j, 0, e]
            excess = (w * (x * x - 1)) @ (field[:, j] ** 2)
            trials.append(
                [
                    round(float(t) * DIV),
                    respond(t),
                    respond(-t),
                    round(float(excess) * DIV),
                    hit(zero * excited[j] / vacuum[j]),
                ]
            )
        remote = [[round(float(t) * DIV), respond(t)] for t in scaled("source")[:, e]]
        table.append(
            dict(
                edge=e,
                owners=edges[e],
                jump=q,
                blank=hit(zero),
                modes=trials,
                remote=remote,
            )
        )
    return dict(
        manifest=m["manifest_sha256"],
        design=sha(HERE / "DESIGN.md"),
        lines=sha(STUDY / "modes.json"),
        pulse=sha(photo),
        engine=sha(engine),
        divisions=DIV,
        targets=table,
    )


def read(data):
    assert data["design"] == sha(HERE / "DESIGN.md")
    assert data["lines"] == sha(STUDY / "modes.json")
    source = json.loads((STUDY / "modes.json").read_text())
    modes = source["modes"]
    assert data["manifest"] == source["manifest_sha256"]
    assert data["pulse"] == sha(STUDY / "photon/readings.json")
    assert data["engine"] == source["collider_electric_field_sha256"]
    assert data["divisions"] == DIV
    assert [t["edge"] for t in data["targets"]] == [7, 31, 71, 114, 130, 163]
    assert all(len(t["modes"]) == 27 and len(t["remote"]) == 7 for t in data["targets"])

    def z(pair):
        return complex(*(2 * v / DIV - 1 for v in pair))

    for site in data["targets"]:
        b = z(site["blank"])
        good = []
        assert abs(b) > 0.9
        assert abs(np.angle(b) - 1 / 12) < 3e-12
        row = next(
            s for s in source["sharp"]["strict_seams"] if s["edge"] == site["edge"]
        )
        assert (
            list(map(int, site["owners"])) == row["owners"]
            and site["jump"] == row["nonzero"]
        )
        for j, (raw, left, right, var, one) in enumerate(site["modes"]):
            field = raw / DIV
            if site["edge"] not in modes[j]["source_edges"]:
                assert abs(field) < 2e-10 and var == 0 and abs(z(one) - b) < 2e-11
                assert z(left) == z(right) == b
                continue
            g = np.angle(z(left) / z(right)) / (2 * field)
            ratio = 1 - z(one) / b
            if abs(field) > 1e-5 and var / DIV > 1e-6:
                good.append(
                    (
                        j + 1,
                        g,
                        np.sqrt(2 * ratio.real / (var / DIV)),
                        ratio.real / field**2,
                    )
                )
            assert abs(ratio - (site["jump"] / 54) ** 2 * var / DIV / 2) < 4e-12
        e = site["edge"]
        if not good:
            assert e in (7, 31)
            continue
        g = good[0][1]
        assert len(good) == 25
        assert abs(g - site["jump"] / 54) < 1e-9
        forecast = 0
        for j, (raw, left, right, var, one) in enumerate(site["modes"]):
            phi = modes[j]["radians_per_sample"]
            lam = modes[j]["lambda"]
            assert abs(18 * (1 - np.cos(phi)) - lam) < 1e-11
            illumination = 18 * lam / (3 * np.sin(phi)) * (raw / DIV) ** 2
            assert abs(illumination - var / DIV) < 2e-9
            forecast = max(
                forecast,
                abs(b * np.exp(1j * g * raw / DIV) - z(left)),
                abs(b * np.exp(-1j * g * raw / DIV) - z(right)),
                abs(b * (1 - g**2 * var / DIV / 2) - z(one)),
            )
        print("held", e, forecast)
        assert forecast < 3e-10
        assert abs(good[-1][3] / good[0][3] - 1) > 1
        assert max(abs(abs(a) - abs(g)) for _, x, y, _ in good for a in (x, y)) < 1e-5
        print(e, len(good), np.min(good, axis=0), np.max(good, axis=0))
        err = max(abs(z(v) - b * np.exp(1j * g * t / DIV)) for t, v in site["remote"])
        print("remote", e, err, [round(x[0] / DIV, 6) for x in site["remote"]])
        assert err < 2e-9


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    p.add_argument("--read", action="store_true")
    p.add_argument("--archive", type=Path, default=ARCHIVE)
    p.add_argument("--ldc", type=Path, default=LDC)
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    data = (
        json.loads(OUTPUT.read_text())
        if args.read
        else acquisition(args.archive, args.ldc)
    )
    read(data)
    if args.write:
        with OUTPUT.open("x") as f:
            json.dump(data, f, separators=(",", ":"))
            f.write("\n")
    else:
        assert json.loads(OUTPUT.read_text()) == data
