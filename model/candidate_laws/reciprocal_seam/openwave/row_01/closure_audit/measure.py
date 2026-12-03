"""An active charge echo on two post-release detector supports."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP
from ...row_02.herald import quiet_return, single_pair_laws
from ..regional_moments import PAULI, calibrated_turns, oriented_cell_frames


HERE = Path(__file__).resolve().parent
ROW2 = HERE.parents[1] / "row_02"
OUT = HERE / "result.json"
N = 72
SLICES = 1024
DRAWS = 65536
SEED = 202612030101
ARMS = {"near": ((0, 1),), "far_quiet": ((1, 2),),
        "far_relay_control": ((0, 1), (1, 2)), "parked": ()}
STOCKS = {"native_charged": WEAK_DOWN, "native_neutral": WEAK_UP,
          "prepared_third_control": 1}


def source_receipts():
    files = [ROW2 / p for p in ("core-bookings.json", "coasting.json")]
    raw = [p.read_bytes() for p in files]
    core, coast = map(json.loads, raw)
    pin = hashlib.sha256(raw[0]).hexdigest()
    assert pin == coast["selected_sources_receipt_sha256"]
    birth = next(x for x in core["selected_pairs"] if x["endpoints"][0] == 1597149965)
    route = next(x for x in coast["sources"] if x["candidate"] == birth["endpoints"][0])
    assert route["route"] == [1597149965, 1597149957, 1597149959]
    assert route["herald"] == birth["endpoints"][1]
    for left, right in zip(route["route"], route["route"][1:]):
        rec = [next(c for c in route["matched_native_later_contacts"][str(a)] if c["peer"] == b)
               for a, b in ((left, right), (right, left))]
        assert rec[0]["rank"] == rec[1]["rank"] > birth["formation_rank"]
        assert all(x["own_load"] == x["peer_load"] == 1 for x in rec)
    initial = [DOUBLE if load == 2 else VACANT for load in birth["formation_loads"]]
    pair = single_pair_laws(initial)["formed"]
    assert all(2*pair[i, j] == int(i + j == 1) for i in range(3) for j in range(3))
    assert quiet_return() == 47
    return {
        "run": core["release"], "route": route["route"], "original_partner": route["herald"],
        "birth_rank": birth["formation_rank"], "each_native_herald_probability": "1/2",
        "inputs_sha256": [hashlib.sha256(b).hexdigest() for b in raw],
    }


def compiler():
    slow, fast = oriented_cell_frames()
    v, w = (np.asarray(frame, dtype=float).T.copy() for frame in (slow, fast))
    for f in (v, w):
        f /= np.linalg.norm(f, axis=1)[:, None]
    weights = 1/12 - w[:, 2]/4
    gates = []
    for u, n in zip(v, w, strict=True):
        x, y, z = u
        cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        h = np.zeros((7, 7), complex)
        h[1:4, 1:4] = (np.eye(3) - np.outer(u, u) - 1j*cross)/2
        h[4:6, 4:6] = -(np.eye(2) + np.einsum("i,ijk->jk", n, PAULI))/2
        h[6, 6] = -1
        np.testing.assert_allclose(h @ h @ h, h, atol=2e-14)
        gates.append(h)
    gates = np.array(gates)
    weak_commands, _, charges = calibrated_turns()
    q = np.einsum("p,pij->ij", weights, gates)
    # Link the compiler to the pulse and charge calibration, not to a fit.
    for k, h in enumerate(gates):
        np.testing.assert_allclose(expm(1j * np.pi * h / 6)[4:6, 4:6],
                                   weak_commands[2*k], atol=2e-14)
    np.testing.assert_allclose(q, np.diag(np.array(charges)/3), atol=2e-14)
    return gates, weights, q


def compiled_turn(t, gates, weights):
    step = np.eye(7, dtype=complex)
    for a, h in zip(t * weights / SLICES, gates, strict=True):
        # The port spectrum is contained in {-1, 0, 1}.
        step = (np.eye(7) + 1j*np.sin(a)*h + (np.cos(a)-1)*(h@h)) @ step
    return np.linalg.matrix_power(step, SLICES)


def path_echo(word, port, turn, initial):
    ket = np.zeros((7,)*3, complex)
    ket[initial] = 1
    end = ket
    for a, b in word:
        end = np.swapaxes(end, a, b)
    end = np.moveaxis(np.tensordot(turn, end, axes=(1, port)), 0, port)
    for a, b in reversed(word):
        end = np.swapaxes(end, a, b)
    z = end[initial]
    assert abs(np.linalg.norm(end)-1) < 2e-11
    return z, float(max(0, 1-abs(z)**2))


def measurement():
    source = source_receipts()
    gates, weights, q = compiler()
    times = np.linspace(0, 6*np.pi, N+1)
    actual = [compiled_turn(t, gates, weights) for t in times]
    targets = [expm(1j*t*q) for t in times]
    errors = [float(np.linalg.norm(u-v, ord=2)) for u, v in zip(actual, targets, strict=True)]
    terms = gates * weights[:, None, None]
    # First-order unitary product bound, scaled by the number of steps.
    bound = 0.5 * times[-1]**2 / SLICES * sum(
        np.linalg.norm(a@b-b@a, ord=2)
        for i,a in enumerate(terms) for b in terms[:i])
    assert max(errors) <= bound and bound < .20
    rng = np.random.default_rng(SEED)
    series = {}
    rows = len(ARMS)*len(STOCKS) + 1
    bins = 2 * (N+1) * rows
    axis_width = float(np.sqrt(2*np.log(2*bins/.01)/DRAWS))
    for arm, word in ARMS.items():
        port = 1 if arm in ("near", "parked") else 2
        for state, stock in STOCKS.items():
            initial = (stock, WEAK_UP, WEAK_UP)
            echo = [path_echo(word, port, u, initial) if word else (1+0j, 0.)
                    for u in actual]
            z, failures = map(np.asarray, zip(*echo, strict=True))
            # An independent route oracle identifies which register met the port turn.
            initial_owner = {"near": 0, "far_quiet": 1, "far_relay_control": 0}.get(arm)
            ideal = np.array([u[initial[initial_owner], initial[initial_owner]] if word else 1
                              for u in targets])
            assert np.max(abs(z - ideal)) <= bound
            series[f"{arm}/{state}"] = (z, ideal, failures.tolist())
    half = np.exp(-1j * times / 2)
    series["supplied_sharp_half_reference"] = (half, half, None)
    receipts = {}
    for name, (z, ideal, failures) in series.items():
        expected = np.stack((z.real, z.imag), axis=-1)
        plus = rng.binomial(DRAWS, np.clip((1+expected)/2, 0, 1))
        x, y = (2*plus/DRAWS-1).T
        sampled = x + 1j*y
        assert np.max(abs(sampled-z)) <= np.sqrt(2)*axis_width
        closed = abs(ideal[0] - ideal[-1]) < 1e-12
        winding = None
        if closed:
            polygon = np.r_[sampled[:-1], sampled[0]]
            # Ideal arc curvature bounded by |Q|max^2, plus sampling and compiler.
            tube = bound + np.sqrt(2)*axis_width + (times[1]-times[0])**2/8
            assert np.min(abs(polygon)) > .95 and tube < .3
            # A short chord stays inside the smaller-arc fan while avoiding zero.
            assert np.max(abs(np.diff(polygon))) < .4
            winding = round(np.sum(np.angle(polygon[1:]/polygon[:-1]))/(2*np.pi))
            assert winding == round(np.diff(np.unwrap(np.angle(ideal))).sum()/(2*np.pi))
        receipts[name] = {
            "x_y_plus_counts": plus.tolist(), "winding": winding,
            "first_last_x": [float(x[0]), float(x[-1])],
            "max_same_material_return_failure_probability": max(failures) if failures else None,
        }
    for arm, expected in (("near", -3), ("far_quiet", 0), ("far_relay_control", -3), ("parked", 0)):
        assert receipts[f"{arm}/native_charged"]["winding"] == expected
    assert receipts["near/prepared_third_control"]["winding"] == 1
    assert receipts["supplied_sharp_half_reference"]["first_last_x"] == [1., -1.]
    return {
        "law": "Reciprocal Seam", "source": source, "draws_per_phase_and_quadrature": DRAWS,
        "minus_counts": "draws minus plus", "seed": SEED,
        "phase_settings_full_period_radians": times.tolist(), "trotter_slices": SLICES,
        "maximum_operator_compilation_error": max(errors), "commutator_error_bound": float(bound),
        "simultaneous_99_absolute_quadrature_bound": axis_width,
        "receipts": receipts,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    cfg = p.parse_args()
    result = json.loads(json.dumps(measurement()))
    if cfg.verify:
        prior = json.loads(OUT.read_text())
        # BLAS-dependent sub-ulp checks are scalars, all pointer counts are exact.
        for name in ("maximum_operator_compilation_error", "commutator_error_bound"):
            assert abs(prior.pop(name) - result.pop(name)) < 1e-12
        for record in result["receipts"]:
            key = "max_same_material_return_failure_probability"
            a, b = prior["receipts"][record].pop(key), result["receipts"][record].pop(key)
            assert (a == b) or (a is not None and b is not None and abs(a-b) < 1e-12)
        assert prior == result
    else:
        OUT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    print("Active charge echo checked, including the native quiet relay and the addressed relay control.")


if __name__ == "__main__":
    main()
