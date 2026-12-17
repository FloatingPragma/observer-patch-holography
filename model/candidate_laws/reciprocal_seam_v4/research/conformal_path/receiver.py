"""Replay the registered wiring. Predict one detector's clicks from another's."""

import argparse
import hashlib
import importlib.util
import json
import tempfile
from pathlib import Path

import numpy as np

from .history import (
    KAPPA,
    LINK,
    H,
    error_bound,
    ordered,
    pair_readings,
    pullback,
    transfer,
)

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2] / "reciprocal_seam/runs"
MOUNT = Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
RELEASE = "20261203-electric-seams-v1"
SEED = 2026120113
PRIMES = {1: [101, 103, 107], 2: [109, 137], 3: [103], 4: [101, 103, 109, 113]}
N = 1024
LAST = 32


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bind(wiring, mounted):
    """Check the enrolment bit at BOTH ends against the archived primary rows."""
    level = wiring["level"]
    manifest = RUNS / "manifest.json"
    index = json.loads(manifest.read_bytes())
    assert index["release"] == RELEASE and int(wiring["seed"]) == SEED
    entry = next(
        row for row in index["runs"] if row["level"] == level and row["seed"] == SEED
    )
    path = RUNS / entry["archive"]
    assert digest(path) == entry["archive_sha256"]
    with np.load(path, allow_pickle=False) as archive:
        rows = archive["primary_rows"]
        assert (
            hashlib.sha256(rows.tobytes()).hexdigest() == entry["primary_rows_sha256"]
        )
        neighbors, reverse = archive["neighbors"], archive["reverse"]
        assert np.array_equal(neighbors.ravel(), wiring["peers"])
        assert np.array_equal(reverse.ravel(), wiring["back"])
        offers = (rows[:, 7, None] >> np.arange(3)) & 1
        assert np.array_equal(
            (offers & offers[neighbors, reverse]).ravel(), wiring["enrolled"]
        )
    result = {
        "release": RELEASE,
        "index": digest(manifest),
        "seed": SEED,
        "level": level,
        "archive": digest(path),
        "primary": entry["primary_rows_sha256"],
    }
    if mounted:
        ref = MOUNT / RELEASE / "observations" / f"level{level}/manifest.json"
        obj = json.loads(ref.read_bytes())
        assert obj["release"] == RELEASE and int(obj["seed"]) == SEED
        assert obj["files"][f"level{level}/" + path.name]["sha256"] == result["archive"]
        assert digest(ref.parent / path.name) == result["archive"]
        result["mounted_manifest"] = digest(ref)
    return result


def possible_degrees(degrees):
    totals = {0}
    for degree in degrees:
        totals |= {n + degree for n in totals}
    return set(range(1, sum(degrees) // 2 + 1)) & totals


def factors(corners, left, right, primes):
    """Exact rational irreducibility by reduction at denominator-safe primes."""
    from flint import nmod_mat, nmod_poly

    n = len(corners)
    lap = np.zeros((n, n), dtype=np.int64)
    for a, b in ((left, right), (right, left)):
        np.add.at(lap, (a, a), 1)
        np.add.at(lap, (a, b), -1)
    possible = set(range(1, (n - 1) // 2 + 1))
    receipts = []
    for prime in primes:
        assert prime > 1 and all(prime % x for x in range(2, int(np.sqrt(prime)) + 1))
        diagonal = [6 * pow(int(c), -1, prime) for c in corners]
        matrix = nmod_mat(((np.array(diagonal)[:, None] * lap) % prime).tolist(), prime)
        reduced, remainder = divmod(matrix.charpoly(), nmod_poly([0, 1], prime))
        assert remainder == 0
        _, pieces = reduced.factor()
        product = nmod_poly([1], prime)
        deg = []
        for f, k in pieces:
            product *= f**k
            deg.extend([f.degree()] * k)
        assert product == reduced and sum(deg) == n - 1
        possible &= possible_degrees(deg)
        receipts.append(
            {"prime": prime, "degrees": sorted(deg), "remaining": len(possible)}
        )
    if possible:
        raise ArithmeticError("Irreducibility undecided")
    return receipts


def load_module(directory, name):
    spec = importlib.util.spec_from_file_location(
        "receiver_" + name, directory / f"{name}.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def clicks(field, index, last, thermal=False):
    """Single fresh pair. K is read on two preparations at each matched stop."""
    kick = field.kick(index)
    coeff = field.mode_kick(kick)
    weights = field.weights(coeff)
    dc2 = field.shares(kick[:, None])["dG2"][0]
    times = np.arange(last + 1)
    gamma, phase = field.series(weights, times)
    if thermal:
        gamma = field.series(weights / np.tanh(field.phi / 2), times)[0]
    k = np.exp((-gamma - 1j * (phase + times * field.h * dc2 / 2)) / KAPPA)
    readings = np.column_stack(((1 + k.real) / 2, (1 - k.imag) / 2))
    if not thermal:
        # A separate route uses the classical step and the vacuum Gram form.
        decay, arg = field.gram(kick, last, dc2)
        check = np.exp((decay + 1j * (arg - times[1:] * field.h * dc2 / 2)) / KAPPA)
        np.testing.assert_allclose(k[1:], check, atol=2e-12, rtol=0)
    return readings


def covariance(field, index, last):
    """Independent face step applied to the ordered initial q,Phi correlations."""
    row = field.C.getrow(index).toarray().ravel()
    x, z, _ = field.vacuum()
    e = KAPPA * (field.C @ (x @ row)).astype(complex)
    b = KAPPA * (z.T @ row - 0.5j * row) / field.A
    values = []
    for _ in range(last + 1):
        values.append(e[index])
        e, b = field.step(e, b)
    return np.array(values)


def replay(field, pairs):
    chart = field.chart
    assert [tuple(p["owners"]) for p in pairs] == [(1, 3), (10, 11), (25, 66)]
    source1, source2, held = (p["seam"] for p in pairs)
    assert field.h == H and all(abs(p["displacement"]) == LINK for p in pairs)
    bridge = int(np.flatnonzero(chart.bridge)[0])
    report = {
        "corners": chart.corners.tolist(),
        "endpoints": chart.seams.tolist(),
        "faces": np.stack([chart.left, chart.right], axis=1).tolist(),
        "seams": [source1, source2, held, bridge],
        "filter_length": N,
        "last_prediction": LAST,
    }
    tables = {}
    for thermal in (False, True):
        name = "calibration" if thermal else "vacuum"
        tables[name] = {}
        for index in (source1, source2, held, bridge):
            limit = LAST if index in (bridge, held) else N + LAST
            readings = clicks(field, index, limit, thermal)
            tables[name][str(index)] = readings.tolist()
            if not thermal:
                actual = covariance(field, index, limit - 1)
                err = max(abs(ordered(readings) - actual))
                assert err < 2e-9
                report.setdefault("max_covariance_error", {})[str(index)] = float(err)
    return report, tables


def infer(report, tables):
    """Only chart calibrations and two source probabilities enter the prediction."""
    left, right = np.array(report["faces"]).T
    a = np.array(report["corners"]) / 6
    c = (np.eye(len(a))[left] - np.eye(len(a))[right]) / np.sqrt(a)
    w, u = np.linalg.eigh(c.T @ c)
    angles = 2 * np.arcsin(H * np.sqrt(w[1:]) / 2)
    rows = c @ u[:, 1:]
    first, second, target, bridge = report["seams"]
    length = report["filter_length"]
    last = report["last_prediction"]
    results = []
    for index in (first, second):
        weights, cond = pullback(angles, rows[index], rows[target], length)
        minimal = np.exp(-1j * np.outer(angles, np.arange(2 * len(angles))))
        sv = np.linalg.svd(np.vstack([minimal.real, minimal.imag]), compute_uv=False)
        item = {
            "source": index,
            "short_ratio": float(sv[-1] / sv[0]),
            "long_condition": float(cond),
            "l1": float(np.linalg.norm(weights, 1)),
        }
        for name, readings in tables.items():
            source = np.array(readings[str(index)])
            estimated = ordered(source)
            predicted = pair_readings(transfer(estimated, weights, last - 1))
            answer = np.array(readings[str(target)])[1:]
            # Same number of records and the wrong time order.
            wrong = pair_readings(transfer(estimated.conj(), weights, last - 1))
            vmin = float(np.min(np.linalg.norm(2 * source - 1, axis=1)))
            item[name] = {
                "prediction_at_last": predicted[-1].tolist(),
                "max_error": float(abs(predicted - answer).max()),
                "reverse_error": float(abs(wrong - answer).max()),
                "bridge_covariance": float(max(abs(ordered(readings[str(bridge)])))),
                "visibility_min": vmin,
                "bound_for_1e-12": float(
                    error_bound(1e-12, vmin - 1e-9, item["l1"], last)
                ),
            }
        results.append(item)
    return results


def run(collider, mounted, output):
    folder = collider / "science/pair_field"
    ch = load_module(folder, "chart")
    md = load_module(folder, "model")
    wasm = collider / "docs/LSS/engine/lss.wasm"
    assert digest(wasm) == json.loads((HERE / "columns.json").read_bytes())["sha256"]
    data = {"kernel": digest(wasm), "charts": []}
    with tempfile.TemporaryDirectory() as tmp:
        for level, primes in PRIMES.items():
            wiring = ch.load_wiring(level, tmp)
            entry = bind(wiring, mounted)
            chart = ch.build_chart(wiring)
            pairs = ch.strict_pairs(wiring, chart)
            cert = factors(chart.corners, chart.left, chart.right, primes)
            entry.update(
                {
                    "owners": chart.n,
                    "component": chart.V,
                    "seams": chart.S,
                    "modes": chart.F - 1,
                    "bridge_seams": int(chart.bridge.sum()),
                    "visible_owners": len(np.unique(chart.seams[~chart.bridge])),
                    "births": len(pairs),
                    "active_births": int(
                        sum(not chart.bridge[p["seam"]] for p in pairs)
                    ),
                    "irreducibility": cert,
                }
            )
            data["charts"].append(entry)
            if level == 1:
                report, tables = replay(md.Field(chart), pairs)
                data["experiment"] = report
                data["receivers"] = infer(report, tables)
                (output / "probabilities.json").write_text(
                    json.dumps(tables, separators=(",", ":")) + "\n"
                )
            print(level, entry["modes"], entry["visible_owners"], flush=True)
    (output / "history.json").write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    run(args.collider.resolve(), args.mounted, args.output)
