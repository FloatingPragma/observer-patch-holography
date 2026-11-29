"""Finite waiting-window modular readings under the unchanged native generator.

Regeneration diagonalizes four 3840-dimensional real symmetric matrices. The
bounded replay reads deposited compressed effects and recalculates the source
contrasts. Spectral and rounding diagnostics are numerical; the algebraic
finite-window conservation bound is independent of diagonalization.
"""

import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from matched_einstein_limit.source_implication.directional_stress import bridge
from matched_einstein_limit.source_implication.shared_radar.measure import preparations
from .spectral_certificate import certify, reading_error

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
WINDOWS = (0, 16, 256, 4096, 65536, 1048576)


def source():
    states = preparations()
    x = states["equilibrium"]
    angles = json.loads(
        (Path(bridge.__file__).parent.parent / "signed_transfers.json").read_text()
    )["tests"]
    rotation = (states["plus"] - states["minus"]) / 2
    directions = {}
    for row in angles:
        name = "pairing" if row["source"] == "collar" else "ordinary"
        directions[name] = states[name] - x + row["angle_per_unit"] * rotation
    k = []
    for block in x:
        eigen, axes = np.linalg.eigh(block)
        assert eigen.min() > 0.019
        k.append((axes * (-np.log(eigen))) @ axes.conj().T)
    return x, np.array(k), directions


def pair(effects, state):
    return float(np.einsum("bij,bji->", effects, state).real)


def compress(matrix, groups):
    return np.mean(
        [matrix[4 * j : 4 * j + 4, 4 * j : 4 * j + 4] for j in groups], axis=0
    )


def fingerprint():
    paths = [
        Path(__file__),
        HERE / "spectral_certificate.py",
        HERE / "DESIGN.md",
        Path(bridge.__file__),
        Path(bridge.native.__file__),
        Path(bridge.native.iso.ranging.__file__),
        Path(bridge.native.iso.ranging.formation.__file__),
        Path(bridge.native.iso.ranging.formation.emission.__file__),
        Path(bridge.native.iso.ranging.formation.emission.LAW.__file__),
        Path(bridge.__file__).parent.parent / "full_algebra/station.py",
        Path(bridge.__file__).parent.parent / "full_algebra/results.json",
        Path(bridge.__file__).parent.parent / "signed_transfers.json",
        Path(bridge.__file__).parent.parent / "shared_radar/measure.py",
    ]
    return {
        str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in paths
    }


def generate():
    x, k, directions = source()
    board = bridge.native.iso.pairing.formation.federation(1)
    route = bridge.native.iso.pairing.formation.region(board)
    rings = bridge.beam.screens(board, route)
    # Original ten launches. Additional remote addresses interrogate locality.
    ordinary_ports = list(rings[0]) + list(rings[1])
    distances = {int(route[0]): 0}
    todo = [int(route[0])]
    while todo:
        p = todo.pop(0)
        for q in board.neighbours[p]:
            if int(q) not in distances:
                distances[int(q)] = distances[p] + 1
                todo.append(int(q))
    remote = sorted(distances, key=lambda p: (-distances[p], p))[:2]
    launch_ports = ordinary_ports + remote
    starts = bridge.beam.indices(launch_ports)
    effects = {}
    diagnostics = {}
    for q in (-1, 1):
        qs = []
        ds = []
        for odd in (False, True):
            begin = time.monotonic()
            twice_h = bridge.native.generator(board, route, q, odd)
            h = twice_h.astype(float) / 2
            cache = Path(f"/tmp/oph_native_stress_eigen_{q}_{int(odd)}.npz")
            old = Path("/tmp/oph_native_stress_eigen_minus_even.npz")
            if q == -1 and not odd and old.exists():
                z = np.load(old)
                energy, v = z["e"] / 2, z["v"]
            elif cache.exists():
                z = np.load(cache)
                energy, v = z["e"], z["v"]
            else:
                energy, v = np.linalg.eigh(h.toarray())
                np.savez(cache, e=energy, v=v)
            eigen_residual = float(np.linalg.norm(h @ v - v * energy, ord="fro"))
            orthogonality = float(
                np.linalg.norm(v.T @ v - np.eye(len(energy)), ord="fro")
            )
            assert eigen_residual < 1e-9 and orthogonality < 1e-9
            energy, v, spectral_bound = certify(twice_h, energy, v)
            kernel = np.einsum(
                "ab,pbk->pak", k[int(odd)], v.reshape(-1, 4, len(energy)), optimize=True
            ).reshape(v.shape)
            ke = v.T @ kernel
            w = v[starts].T
            delta = energy[:, None] - energy[None, :]
            out = []
            support = []
            for window in WINDOWS:
                if window:
                    phase = delta * (window / 2)
                    factor = np.sinc(phase / np.pi) * np.exp(1j * phase)
                else:
                    factor = 1
                y = (ke * factor) @ w
                initial = w.T @ y
                coarse = compress(initial, range(10))
                far = [compress(initial, [j]) for j in (10, 11)]
                out.append(np.stack([coarse, *far]))
                # Off-diagonal orbital propagation from the original ten launches.
                # A head-only operator has no such block into a different port.
                if window:
                    ys = v @ y[:, :40]
                    mask = np.ones(board.n, dtype=bool)
                    mask[ordinary_ports] = False
                    far_transfer = float(
                        np.linalg.norm(ys.reshape(board.n, 4, 40)[mask], ord=None)
                    )
                else:
                    far_transfer = 0.0
                support.append(far_transfer)
                print(
                    f"q={q}, parity={int(odd)}, T={window}: modular completion computed",
                    flush=True,
                )
            qs.append(np.stack(out))
            ds.append(
                {
                    "spectral_certificate": spectral_bound,
                    "eigen_residual_F": eigen_residual,
                    "orthogonality_residual_F": orthogonality,
                    "minimum_noncluster_gap_diagnostic": float(
                        np.min(np.abs(delta)[np.abs(delta) > 1e-8])
                    ),
                    "native_head_to_other_port_HS": support,
                    "elapsed_seconds": time.monotonic() - begin,
                }
            )
            del kernel, ke, delta, v
        effects[str(q)] = np.stack(qs, axis=1)
        diagnostics[str(q)] = ds
    np.savez_compressed(HERE / "effects.npz", **effects)
    return {
        "source_units": "natural-log record cost per signed preparation transfer; native exchange exposure for T",
        "windows": list(WINDOWS),
        "calibration": "ordinary source direction only; held pairing is not fitted",
        "reference": "K=-log X of the original full head register, not -log of an averaged density",
        "launch_ports": ordinary_ports,
        "remote_control_ports": remote,
        "numerical_diagnostics": diagnostics,
        "sha256": fingerprint(),
    }


def summarize(meta):
    x, k, d = source()
    base = {name: pair(k, di) for name, di in d.items()}
    osc = float(
        max(np.linalg.eigvalsh(b).max() for b in k)
        - min(np.linalg.eigvalsh(b).min() for b in k)
    )
    rows = {}
    with np.load(HERE / "effects.npz") as archive:
        for charge in (-1, 1):
            values = archive[str(charge)]
            records = []
            for j, window in enumerate(WINDOWS):
                effect = values[j, :, 0]
                ordinary = pair(effect, d["ordinary"])
                collar = pair(effect, d["pairing"])
                gain = base["ordinary"] / ordinary if abs(ordinary) > 1e-15 else None
                held = gain * collar if gain is not None else None
                # Changing only the initial orbital location keeps the source fixed.
                remote_reference = [pair(values[j, :, p] - effect, x) for p in (1, 2)]
                source_norms = {
                    name: float(sum(np.linalg.norm(block, ord="nuc") for block in di))
                    for name, di in d.items()
                }
                certificates = meta["numerical_diagnostics"][str(charge)]
                budgets = [
                    reading_error(
                        z["spectral_certificate"],
                        window,
                        float(max(np.linalg.eigvalsh(b).max() for b in k)),
                        float(np.sqrt(960) * np.linalg.norm(k)),
                        3840,
                    )
                    for z in certificates
                ]
                op_error = max(z["operator_norm_error_upper"] for z in budgets)
                eo = source_norms["ordinary"] * op_error
                ec = source_norms["pairing"] * op_error
                cross = base["ordinary"] * collar - base["pairing"] * ordinary
                cross_error = abs(base["ordinary"]) * ec + abs(base["pairing"]) * eo
                remote = [
                    float(np.linalg.norm(values[j, :, p] - effect)) for p in (1, 2)
                ]
                records.append(
                    {
                        "window": window,
                        "ordinary_modular_slope": ordinary,
                        "pairing_modular_slope": collar,
                        "ordinary_gain": gain,
                        "predicted_pairing_entropy": held,
                        "pairing_entropy_residual": held - base["pairing"]
                        if held is not None
                        else None,
                        "remote_orbital_effect_HS_changes": remote,
                        "remote_reference_reading_deltas": remote_reference,
                        "finite_window_error_budgets": budgets,
                        "source_slope_error_bounds": {"ordinary": eo, "pairing": ec},
                        "common_gain_cross_residual": cross,
                        "common_gain_cross_error_bound": cross_error,
                        "common_gain_cross_separation_lower": abs(cross) - cross_error,
                        "exact_conservation_rate_operator_bound": None
                        if window == 0
                        else osc / window,
                    }
                )
            np.testing.assert_allclose(values[0, :, 0], k, atol=2e-11, rtol=0)
            rows[str(charge)] = records
    # Complete three-outcome instrument. Randomize a parity-tagged product
    # Pauli term in K; retain the zero outcome on a parity mismatch.
    paulis = [
        np.eye(2),
        np.array([[0, 1], [1, 0]]),
        np.array([[0, -1j], [1j, 0]]),
        np.diag([1, -1]),
    ]
    coefficients = np.array(
        [
            [
                [float(np.trace(np.kron(a, b) @ block).real / 4) for b in paulis]
                for a in paulis
            ]
            for block in k
        ]
    )
    per_sector = np.abs(coefficients).sum(axis=(1, 2))
    normalization = float(per_sector.sum())
    stocks = {"reference": x, **{name: x + 1e-7 * di for name, di in d.items()}}
    outcome_laws = {}
    for charge, records in rows.items():
        by_window = {}
        with np.load(HERE / "effects.npz") as archive:
            for j, window in enumerate(WINDOWS):
                effect = archive[charge][j, :, 0]
                arm = {}
                for name, stock in stocks.items():
                    assert min(np.linalg.eigvalsh(b).min() for b in stock) > 0.019
                    sector_weights = np.trace(stock, axis1=1, axis2=2).real
                    retained = float(sector_weights @ per_sector / normalization)
                    mean = pair(effect, stock) / normalization
                    probs = [(retained - mean) / 2, 1 - retained, (retained + mean) / 2]
                    assert min(probs) > -1e-13 and abs(sum(probs) - 1) < 1e-13
                    arm[name] = probs
                by_window[str(window)] = arm
        outcome_laws[charge] = by_window
    return {
        "source_entropy_slopes": base,
        "source_modular_oscillation": osc,
        "tracers": rows,
        "changed_law_spectator_control": {
            "ordinary_slope": base["ordinary"],
            "pairing_slope": base["pairing"],
            "held_entropy_residual": 0,
            "all_windows": "K commutes with H_blank tensor I_heads exactly",
        },
        "complete_product_Pauli_instrument": {
            "outcomes": [-1, 0, 1],
            "cost_multiplier": normalization,
            "source_step": 1e-7,
            "probabilities": outcome_laws,
        },
        "spectral_limit_scope": "No infinite-time convergence or exact smallest-gap certificate is inferred from clustered floating eigenvalues; all reported readings are finite-window values.",
        "blank_identity_contrast": {
            name: float(np.trace(di, axis1=1, axis2=2).real.sum())
            for name, di in d.items()
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write:
        meta = generate()
        meta["result"] = summarize(meta)
        meta["effects_sha256"] = hashlib.sha256(
            (HERE / "effects.npz").read_bytes()
        ).hexdigest()
        (HERE / "results.json").write_text(json.dumps(meta, indent=2) + "\n")
        print(json.dumps(meta["result"], indent=2))
    else:
        meta = json.loads((HERE / "results.json").read_text())
        assert meta["sha256"] == fingerprint(), (
            "Source changed; explicit regeneration required"
        )
        assert (
            meta["effects_sha256"]
            == hashlib.sha256((HERE / "effects.npz").read_bytes()).hexdigest()
        )
        result = summarize(meta)

        def compare(a, b):
            if isinstance(a, dict):
                assert a.keys() == b.keys()
                for key in a:
                    compare(a[key], b[key])
            elif isinstance(a, list):
                assert len(a) == len(b)
                for x, y in zip(a, b, strict=True):
                    compare(x, y)
            elif isinstance(a, float):
                np.testing.assert_allclose(a, b, atol=2e-12, rtol=2e-11)
            else:
                assert a == b, (a, b)

        compare(result, meta["result"])
        print(json.dumps(result, indent=2))
        print("Native finite-window modular source replay passed")


if __name__ == "__main__":
    main()
