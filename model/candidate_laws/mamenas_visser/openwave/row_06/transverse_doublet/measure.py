"""Acquire transverse-helicity, physical-axis, and native-seam signed records."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return import (
    instrument,
)
from model.candidate_laws.mamenas_visser.openwave.row_06.coherent_ring.measure import (
    align_source,
)


HERE = Path(__file__).resolve().parent
N = 2**20
SEEDS = (860613, 860629)


def triad(axis):
    h = np.asarray(axis, float).copy()
    h /= np.linalg.norm(h)
    x = np.eye(3)[np.argmin(abs(h))]
    x -= (x @ h) * h
    x /= np.linalg.norm(x)
    return x, np.cross(h, x), h


def eigensystem(axis):
    values, vec = np.linalg.eigh(1j * law.hat(axis))
    np.testing.assert_allclose(values, [-1, 0, 1], atol=2e-13, rtol=0.0)
    return vec[:, ::-1]


def probabilities(a):
    p = np.asarray(a, float).copy()
    if p.min() < -2e-11 or abs(float(p.sum()) - 1) > 2e-11:
        raise ValueError(f"Invalid Born distribution {p}")
    p[abs(p) < 1e-14] = 0.0
    return p / p.sum()


def draw(rng, n, p):
    return rng.multinomial(n, probabilities(p))


def selections():
    excerpt, optical, _, _ = instrument.loaded_source()
    _, raw, modes, _, _ = instrument.source(excerpt, 4, optical["contrast"])
    h = np.real(modes[:, 0])
    basis = eigensystem(h)
    raw_p = abs(basis.conj().T @ raw) ** 2
    tag, survive, clocks, ring, circle, host, *_ = align_source()
    np.testing.assert_allclose(
        abs(np.vdot(circle, eigensystem(host)[:, 0])), 1, atol=1e-12, rtol=0.0
    )
    charged = {
        "origin": "charged tag 1, 64 accepted clocks, hub axial donation",
        "tag": tag,
        "stops": clocks,
        "site": int(ring[0]),
        "sector": 0,
        "axis": host.tolist(),
        "outcomes": {
            "hub_plus_axial": [0, survive / 4],
            "hub_minus_axial": [0, survive / 4],
            "hub_plus_other": [None, survive / 4],
            "hub_minus_other": [None, survive / 4],
            "source_refused": [None, 1 - survive],
        },
    }
    return {
        "L13_port4": {
            "origin": "unfiltered cell 0, port 4 on the L13 source tape",
            "source_sha256": optical["cell_excerpt_sha256"],
            "site": 4,
            "sector": int(instrument.rest.sphere.first_word(excerpt)[4]),
            "axis": h.tolist(),
            "outcomes": {
                "raw_plus": [0, float(raw_p[0])],
                "raw_axial": [None, float(raw_p[1])],
                "raw_minus": [2, float(raw_p[2])],
            },
        },
        "charged_exterior": charged,
    }


def prep_bank(rng, stock, procedure):
    tags = stock["outcomes"]
    freq = draw(rng, N, [v[1] for v in tags.values()])
    return {
        label: (int(n) if index is None else procedure(index, int(n)))
        for (label, (index, _)), n in zip(tags.items(), freq, strict=True)
    }


def angular_panel(rng, source_vecs, target_vecs, index, starts):
    # Alice at the chosen axis, Bob repeats there, then resolves the original axis.
    align = abs(source_vecs.conj().T @ target_vecs) ** 2
    reread = abs(target_vecs.conj().T @ target_vecs) ** 2
    dim = len(align)
    result = np.zeros((3, 3, 3), dtype=np.int64)
    labels = (0, 1, 2) if dim == 3 else (0, 2)
    i = labels.index(index)
    for j, cases in enumerate(draw(rng, starts, align[i])):
        for k, repeated in enumerate(draw(rng, cases, reread[j])):
            result[labels[j], labels[k], list(labels)] = draw(
                rng, repeated, align[:, k]
            )
    return result.tolist()


def turns(stock):
    block = stock["sector"]
    segment = slice(3 * block, 3 * block + 3)
    return [
        (e, law.seam_kraus(e, np.sqrt(2))[block][segment, segment].real)
        for seam in law.LABELLING
        if stock["site"] in seam
        for e in (seam, seam[::-1])
    ]


def seam_panel(rng, basis, turn, index, starts, compensate):
    contexts = {}
    for sign, n in zip(("idle", "active"), draw(rng, starts, [0.5, 0.5]), strict=True):
        physical = turn if sign == "active" else np.eye(3)
        meter = physical @ basis if compensate else basis
        contexts[sign] = draw(
            rng, n, abs(meter.conj().T @ (physical @ basis[:, index])) ** 2
        ).tolist()
    return contexts


def run_stock(rng, stock):
    x, y, h = triad(stock["axis"])
    basis = eigensystem(h)
    axes = {"parallel": h, "x": x, "y": y, "sixty": h / 2 + np.sqrt(3) * x / 2}
    angular = {}
    for name, axis in axes.items():
        signed = eigensystem(axis)
        # Pauli reference in its own two-dimensional Hilbert space. An independent
        # spatial convention fixes its arbitrary transverse phase.
        pauli = np.array(
            [
                [axis @ h, axis @ x - 1j * (axis @ y)],
                [axis @ x + 1j * (axis @ y), -axis @ h],
            ]
        )
        _, reference = np.linalg.eigh(pauli)
        for device, original, read in [
            ("material", basis, signed),
            ("pauli", np.eye(2), reference[:, ::-1]),
        ]:
            angular[f"{name}/{device}"] = prep_bank(
                rng,
                stock,
                lambda index, n: angular_panel(rng, original, read, index, n),
            )
    edges = turns(stock)
    seam = {}
    for e, rotor in edges:
        for label, compensate in (("fixed", False), ("transported", True)):
            seam[f"{e[0]}-{e[1]}/{label}"] = prep_bank(
                rng,
                stock,
                lambda index, n: seam_panel(rng, basis, rotor, index, n, compensate),
            )
    polarizations = {
        "x": x,
        "y": y,
        "dplus": (x + y) / np.sqrt(2),
        "dminus": (x - y) / np.sqrt(2),
        "cplus": (x + 1j * y) / np.sqrt(2),
        "cminus": (x - 1j * y) / np.sqrt(2),
    }
    calibrators = {}
    for name, vec in polarizations.items():
        appointments = draw(rng, N, np.full(len(edges), 1 / len(edges)))
        banks = []
        for (_, rotor), n in zip(edges, appointments, strict=True):
            choices = draw(rng, n, [0.5, 0.5])
            banks.append(
                [
                    draw(rng, k, abs(basis.conj().T @ (u @ vec)) ** 2).tolist()
                    for k, u in zip(choices, (np.eye(3), rotor), strict=True)
                ]
            )
        calibrators[name] = banks
    plane = np.column_stack((x, y))
    hit = np.mean(
        [np.outer(plane.T @ rotor.T @ h, plane.T @ rotor.T @ h) for _, rotor in edges],
        axis=0,
    )
    return {"angular": angular, "seams": seam, "calibrators": calibrators}, {
        "edge_order": [e for e, _ in edges],
        "native_zero_effect": hit.tolist(),
        "eigenvalues": np.linalg.eigvalsh(hit).tolist(),
        "mean_circular_zero": float(np.trace(hit) / 2),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    stocks = selections()
    counts = {}
    analytic = {}
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        counts[str(seed)] = {}
        for name, stock in stocks.items():
            counts[str(seed)][name], analytic[name] = run_stock(rng, stock)
    summary = {
        "regime": "dynamic",
        "local_grade": "open",
        "full_criterion": "HOLD",
        "starts_per_setting": N,
        "seeds": list(SEEDS),
        "coordinates": law.port_vectors()[0].tolist(),
        "stocks": stocks,
        "analytic": analytic,
    }
    data = (json.dumps(counts, sort_keys=True, separators=(",", ":")) + "\n").encode()
    text = json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if opts.write:
        (HERE / "counts.json.gz").write_bytes(gzip.compress(data, mtime=0))
        (HERE / "results.json").write_text(text)
    elif (
        gzip.decompress((HERE / "counts.json.gz").read_bytes()) != data
        or (HERE / "results.json").read_text() != text
    ):
        raise SystemExit("Signed histories or acquisition terms differ")
    print(
        "Reproduced transverse doublet, repeated axes, ten native seams and six calibrators on both sources."
    )


if __name__ == "__main__":
    main()
