"""Two local weak-stock instruments and delayed joins of their Bell records."""


import argparse
from hashlib import sha256
import json
from math import cos, log, pi, sin, sqrt
from pathlib import Path

if not __package__:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[5]))
from model.candidate_laws.reciprocal_seam_history.inputs import archive_data

import numpy as np

from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP, charged_write


HERE = Path(__file__).resolve().parent
OUT = HERE / "observer-entanglement-suite.json"
STARTS = 1 << 19
SEED = 202612031020
BASIS = ((0., pi / 2), (pi / 4, -pi / 4))
CHSH = np.array([[1, 1], [1, -1]])
PACKET = np.dtype([("event", "<u4"), ("setting", "u1"), ("click", "u1")])
Z = np.diag([1., -1.])
X = np.array([[0., 1.], [1., 0.]])


def source():
    raw = (archive_data() / "tagged-recoil-join.json").read_bytes()
    item = json.loads(raw)["material_source_and_paired_collar"]
    assert item["footprint"] == 4293383343
    original, partner = item["source_and_partner"]
    retained = tuple(item["isolated_parked_original_partner_port"])
    capture = tuple(item["far_capture_station_port"])
    assert retained == (partner, 2) and capture == (1431127802, 3)
    sites = [tuple(s) for s in item["guide_native_ports_in_order"]]
    j0, j1 = sites.index((original, 0)), sites.index(capture)
    duration, recorded = item["vacancy_guide_receiver_probabilities"][1]
    assert duration == 12 and len(sites) == 24
    k = 2 * pi * np.arange(len(sites)) / len(sites)
    amplitude = np.mean(np.exp(1j * ((j1 - j0) * k - duration * (17 - np.cos(k)))))
    np.testing.assert_allclose(abs(amplitude)**2, recorded, atol=3e-13, rtol=0)

    # Read the strict write instead of declaring a Bell vector independently.
    rows = charged_write(DOUBLE, VACANT)
    weak = (WEAK_UP, WEAK_DOWN)
    vectors = []
    for coin in sorted(set(k[0] for k in rows)):
        block = {key[1:]: value for key, value in rows.items() if key[0] == coin}
        assert len(block) == 2 and len({key[0] for key in block}) == 1
        collar = next(iter(block))[0]
        # A holds the original supplier. B captures the mobile component.
        v = np.array([float(block.get((collar, b, a), 0)) for a in weak for b in weak])
        vectors.append(v / np.linalg.norm(v))
    rho = np.outer(vectors[0], vectors[0])
    for v in vectors:
        np.testing.assert_allclose(np.outer(v, v), rho, atol=1e-15, rtol=0)
    return rho, recorded, {"receipt_sha256": sha256(raw).hexdigest(),
                           "footprint": item["footprint"], "mobile_launch": [original, 0],
                           "observer_A_retained": list(retained), "observer_B_capture": list(capture),
                           "herald_exposure": duration, "herald_probability": recorded,
                           "archived_native_inputs": item["native_input_sha256"]}


def effects():
    all_effects = []
    for angles in BASIS:
        bank = []
        for theta in angles:
            # An ideal local real rotation followed by a weak-code Z pointer.
            axis = cos(theta) * Z + sin(theta) * X
            bank.append([(np.eye(2) + sign * axis) / 2 for sign in (1, -1)])
        all_effects.append(bank)
    return np.array(all_effects)


def analytic(rho):
    """Born law from strictly local instruments, cross-checked by a second formula."""
    E = effects()
    joint = np.zeros((2, 2, 2, 2))
    for x, y, a, b in np.ndindex(joint.shape):
        local_a = np.kron(E[0, x, a], np.eye(2))
        local_b = np.kron(np.eye(2), E[1, y, b])
        np.testing.assert_allclose(local_a @ local_b, local_b @ local_a, atol=1e-15, rtol=0)
        p = np.trace(local_b @ local_a @ rho @ local_a @ local_b)
        q = np.trace(local_a @ local_b @ rho @ local_b @ local_a)
        assert abs(p - q) < 1e-14
        joint[x, y, a, b] = p
    signs = np.array([[1., -1.], [-1., 1.]])
    corr = (joint * signs).sum(axis=(2, 3))
    pa, pb = joint.sum(axis=3), joint.sum(axis=2)
    np.testing.assert_allclose(joint.sum(axis=(2, 3)), 1, atol=1e-14, rtol=0)
    np.testing.assert_allclose(pa, .5, atol=1e-14, rtol=0)
    np.testing.assert_allclose(pb, .5, atol=1e-14, rtol=0)
    coherent = abs(rho[1, 2]) > 0
    expected = [[-cos(a - b) if coherent else -cos(a) * cos(b) for b in BASIS[1]] for a in BASIS[0]]
    np.testing.assert_allclose(corr, expected, atol=1e-14, rtol=0)
    return joint, {"correlations": corr.tolist(), "absolute_CHSH": float(abs((corr * CHSH).sum())),
                   "local_marginals_all_settings": [.5, .5],
                   "same_Z_both_controls_probability_of_opposite_clicks": float(rho[1, 1] + rho[2, 2])}


def tally(a, b):
    assert np.array_equal(a["event"], b["event"])
    label = (a["setting"].astype(int) * 8 + b["setting"] * 4 + a["click"] * 2 + b["click"])
    return np.bincount(label, minlength=16).reshape(2, 2, 2, 2)


def from_copies(a, incoming):
    """Only click and setting are copied; an event key attaches them to a record."""
    ids = incoming["event"].argsort()
    arrived = incoming[ids]
    assert np.array_equal(a["event"], arrived["event"])
    return tally(a, arrived)


def counts(rng, p_capture, born, order):
    ready_rng, setting_a, setting_b, detector_a, detector_b, route_rng = [np.random.default_rng(s) for s in rng.spawn(6)]
    ready = np.flatnonzero(ready_rng.random(STARTS) < p_capture)
    a = np.empty(len(ready), dtype=PACKET)
    b = np.empty(len(ready), dtype=PACKET)
    a["event"], b["event"] = ready, ready
    # Both settings are drawn locally after its trial's herald. Readiness has
    # no dependence on either choice. All ready trials have both records.
    x = setting_a.integers(0, 2, size=len(ready), dtype=np.uint8)
    y = setting_b.integers(0, 2, size=len(ready), dtype=np.uint8)
    a["setting"], b["setting"] = x, y
    ga, gb = detector_a.random(len(ready)), detector_b.random(len(ready))
    if order == "A_first":
        pa = born[x, 0, 0, :].sum(axis=1)
        ka = (ga >= pa).astype(np.uint8)
        pb = born[x, y, ka, 0] / born[x, y, ka, :].sum(axis=1)
        kb = (gb >= pb).astype(np.uint8)
    else:
        pb = born[0, y, :, 0].sum(axis=1)
        kb = (gb >= pb).astype(np.uint8)
        pa = born[x, y, 0, kb] / born[x, y, :, kb].sum(axis=1)
        ka = (ga >= pa).astype(np.uint8)
    a["click"], b["click"] = ka, kb
    local_a = np.bincount(2*x + ka, minlength=4).reshape(2, 2)
    local_b = np.bincount(2*y + kb, minlength=4).reshape(2, 2)

    # Outgoing copies can take different routes and arrive in arbitrary order.
    arrival_a = b[route_rng.permutation(len(b))]
    arrival_b = a[route_rng.permutation(len(a))]
    shared = from_copies(a, arrival_a)
    np.testing.assert_array_equal(shared, from_copies(b, arrival_b).transpose(1, 0, 3, 2))
    np.testing.assert_array_equal(shared.sum(axis=(1, 3)), local_a)
    np.testing.assert_array_equal(shared.sum(axis=(0, 2)), local_b)

    by_set = shared.sum(axis=(2, 3))
    # One 99% family bound over fewer than 256 Bernoulli proportions in the suite.
    radius = np.sqrt(log(2 * 256 / .01) / (2 * by_set))
    same = shared[:, :, 0, 0] + shared[:, :, 1, 1]
    average = 2 * same / by_set - 1
    S = float(abs((average * CHSH).sum()))
    error = float(2 * radius.sum())
    pa = shared[:, :, 0, :].sum(axis=2) / by_set
    pb = shared[:, :, :, 0].sum(axis=2) / by_set
    assert np.all(abs(pa - .5) < radius) and np.all(abs(pb - .5) < radius)
    exact_corr = 2 * (born[:, :, 0, 0] + born[:, :, 1, 1]) - 1
    assert np.all(abs(average - exact_corr) < 2 * radius)
    # A's y value and B's x value do not exist in their local packet ledgers.
    # The comparison indexed by both choices is explicitly made after delivery.
    local_b0 = float(local_b[0, 0] / local_b[0].sum())
    denom = int(shared[1, 0, 0].sum())
    b_given_plus = float(shared[1, 0, 0, 0] / denom)
    plus_error = sqrt(log(2 * 256 / .01) / (2 * denom))
    conditional = float(born[1, 0, 0, 0] / born[1, 0, 0].sum())
    assert abs(b_given_plus - conditional) < plus_error

    snippets = [{"event": int(a[i]["event"]),
                 "A_private": [int(x[i]), int(ka[i])], "B_private": [int(y[i]), int(kb[i])],
                 "after_copy_A_and_B_agree": [[int(x[i]), int(ka[i])], [int(y[i]), int(kb[i])]]}
                for i in range(6)]
    return {"simulation_factorization": order, "prepared_starts": STARTS, "heralded_trials": len(ready),
            "no_herald": STARTS - len(ready), "local_A_before_copy": local_a.tolist(),
            "local_B_before_copy": local_b.tolist(), "joined_X_Y_A_B_counts": shared.tolist(),
            "examples_from_protocol": snippets,
            "separate_sorted_packet_sha256": [sha256(p.tobytes()).hexdigest() for p in (a,b)],
            "same_join_at_both_observers_after_independently_shuffled_delivery": True,
            "correlations": average.tolist(), "CHSH": S, "CHSH_joint_99_interval": [S-error, S+error],
            "marginal_A_plus_by_joint_setting": pa.tolist(), "marginal_B_plus_by_joint_setting": pb.tolist(),
            "max_A_plus_difference_by_remote_choice": float(np.max(abs(pa[:,0]-pa[:,1]))),
            "max_B_plus_difference_by_remote_choice": float(np.max(abs(pb[0,:]-pb[1,:]))),
            "record_probability_radius_by_joint_setting": radius.tolist(),
            "B_local_plus_at_Y0_before_copy": local_b0,
            "B_plus_given_X1_Y0_Aplus_after_copy": b_given_plus,
            "B_conditioned_probability_joint_99_radius": plus_error}


def run():
    rho, captured, provenance = source()
    children = np.random.SeedSequence(SEED).spawn(4)
    panels = {}
    for label, prep in (("coherent",rho), ("dephased_control",np.diag(np.diag(rho)))):
        born, exact = analytic(prep)
        rows = [counts(children.pop(0), captured, born, order) for order in ("A_first", "B_first")]
        for reading in rows:
            lo, hi = reading["CHSH_joint_99_interval"]
            assert (lo > 2) if label == "coherent" else (hi < 2)
        panels[label] = {"exact": exact, "readings": rows}
    return {"scope": "Commissioned local rotations, readouts and packet deliveries on a weak tag from a registered Level 202 booking. This is a two-qubit simulation, not an archived Bell run or a proof of native spacelike separation.",
            "source": provenance, "local_axis_angles_in_radians": BASIS,
            "click_encoding": ["plus", "minus"], "local_packet_fields": ["trial_id", "setting", "click"],
            "seed": SEED, "by_preparation": panels}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    report = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.verify:
        assert report == OUT.read_text()
        print("Verified heralds, independent local packets, matching joins, and coherent versus dephased CHSH.")
    else:
        OUT.write_text(report)
