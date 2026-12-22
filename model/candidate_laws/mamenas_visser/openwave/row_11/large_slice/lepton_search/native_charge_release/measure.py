"""One dated two-owner contact. Compare regional receive, send and source-tag records."""
import argparse
import json
from math import comb
from pathlib import Path

import numpy as np

from .. import spectator_work_meter as work
from ..electron_spin_charge import charge_readout

LAB = work.lab
RESULT = Path(__file__).with_name("records.json")
TOL = 2e-12


def probability(v):
    return float(np.vdot(v, v).real)


def stock(sector, orb):
    v = np.zeros(6, complex)
    v[3 * sector:3 * sector + 3] = orb
    return v


def current_reading(source, peer, direction, turn, family, x):
    """Resolve signed pointer, both endpoint inventories and X tag at the same booking."""
    a, b = source, peer
    a0, b0 = (int(np.argmax(abs(v)) >= 3) for v in (a, b))
    incoming = np.outer(a, b)
    if family == "posted":
        arms = [(turn @ incoming @ turn.T, turn)]
    else:
        arms = [((incoming + incoming.T) / 2, np.eye(6)),
                (turn @ (incoming - incoming.T) @ turn.T / 2, turn)]
    flux = np.zeros(3)
    tagged_arrival = tagged_preload = 0.
    # A dedicated three-position counting pointer couples to B on entry and
    # exit. Its calibration is the unit difference between B's two inventories.
    # Flat complex amplitudes are resolved with both independent region meters.
    for wave, transported in arms:
        pointer = np.zeros((6, 6, 3), complex)
        pointer[:, :3, 1 - b0] = wave[:, :3]
        pointer[:, 3:, 2 - b0] = wave[:, 3:]
        witness = transported @ stock(1, x)
        for index, count in enumerate((-1, 0, 1)):
            slot = pointer[:, :, index]
            flux[index] += probability(slot)
            for da in (0, 1):
                for db in (0, 1):
                    prob = probability(slot[3*da:3*da+3, 3*db:3*db+3])
                    if count != db - b0 or count != a0 - da:
                        assert prob < TOL
            if count == direction and count:
                arrived = slot @ witness.conj() if direction == 1 else witness.conj() @ slot
                tagged_arrival += probability(arrived)
            if not count and b0:
                tagged_preload += probability(slot @ witness.conj())
    np.testing.assert_allclose(flux.sum(), 1., atol=TOL, rtol=0)
    return {"signed_current_minus_zero_plus": flux.tolist(),
            "joint_directed_current_and_transported_X_tag": tagged_arrival,
            "X_reader_click_at_preloaded_B_with_zero_current": tagged_preload}


def odd_meter(active, spectator):
    # Independently compare the two orbital qutrits at one owner.
    return (1 - abs(np.vdot(active, spectator))**2) / 2


def collective(frames, stocks, posted):
    active_a, active_b = LAB.PORTS
    ia, ib = 9, 2
    p_odd = (np.eye(9) - np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)) / 2
    native_turns = [LAB.sim.rotation(*LAB.PORTS, n)[3:, 3:] for n in range(9)]
    region_changes = []
    for turn in native_turns:
        local = np.kron(turn, np.eye(3))
        delta = local.conj().T @ p_odd @ local - p_odd
        balance = np.kron(delta, np.eye(9)) + np.kron(np.eye(9), delta)
        norm = np.max(np.abs(np.linalg.eigvalsh(delta)))
        residual = np.max(np.abs(np.linalg.eigvalsh(balance)))
        np.testing.assert_allclose(residual, 2 * norm, atol=TOL)
        region_changes.append({"region_operator_norm": norm, "balance_operator_norm": residual})
    tests = {}
    for k, label in enumerate(("X", "Y", "Z")):
        source, peer = frames[0, active_a, :, k], stocks[1, active_b]
        chance = (1 - abs(np.vdot(source, peer))**2) / 2
        weights = [comb(8, n) * chance**n * (1-chance)**(8-n) for n in range(9)]
        before = np.array([odd_meter(source, stocks[0, ia]), odd_meter(peer, stocks[1, ib])])
        after = np.array([[odd_meter(u@source, stocks[0, ia]), odd_meter(u@peer, stocks[1, ib])]
                          for u in native_turns])
        tests[label] = {"before_odd_rates_A_B": before.tolist(),
                        "posted_odd_rate_changes_A_B": (after[posted]-before).tolist(),
                        "fresh_booking_mean_odd_rate_changes_A_B": (weights@after-before).tolist(),
                        "fresh_booking_negative_sign_chance": chance}
    fixed = np.array([tests[s]["posted_odd_rate_changes_A_B"][1] for s in tests])
    np.testing.assert_allclose(fixed, fixed[0], atol=TOL)
    return {"local_ports_A_B": [[active_a, ia], [active_b, ib]], "source_launches": tests,
            "all_nine_settings_operator_balance": region_changes,
            "original_word_worst_case_balance_error": region_changes[posted]["balance_operator_norm"]}


def work_coin(turn):
    # Read two external five-rung stores separately. The registered seam is
    # diagonal on the ordered eigenphase ruler, even for a superposed launch.
    shifts = []
    for sector in range(2):
        block = turn[3*sector:3*sector+3, 3*sector:3*sector+3]
        vals, basis = np.linalg.eig(block)
        if np.allclose(block, np.eye(3)):
            basis = np.eye(3)
        else:
            basis = basis[:, np.argsort(np.angle(vals))]
        np.testing.assert_allclose(basis.conj().T @ basis, np.eye(3), atol=TOL)
        diagonal = basis.conj().T @ block @ basis
        lift = work.store_lift(diagonal)
        start = np.arange(3)*5 + 2
        outside = np.arange(15) % 5 != 2
        shifts.append(float(np.linalg.norm(lift[np.ix_(outside,start)], 2)**2))
    pulse = work.store_lift(np.eye(3)[::-1])[2*5, 2]
    np.testing.assert_allclose(abs(pulse)**2, 1, atol=TOL)
    return {"maximum_probability_per_store_of_changed_rung_by_sector": shifts,
            "meter_control_ground_to_top_and_store_minus_two_probability": abs(pulse)**2}


def measure():
    owners, words, stocks, digest = work.enrolled()
    _, _, frames = LAB.first_internal(owners)
    rec = json.loads(LAB.RECEIPT.read_bytes())
    banks = np.frombuffer(bytes.fromhex(rec["capture"]["sign1"]), "u1").reshape(2,33)
    assert banks[0,31] == banks[1,31]
    posted = int(banks[0,31]).bit_count()
    assert posted == 2 and list((words >> [8,10]) & 1) == [1,1]
    x, y = frames[0,8,:,:2].T
    peer = stocks[1,10]
    turns = [LAB.sim.rotation(*LAB.PORTS,n) for n in range(9)]
    results = {}
    for title, a, b, direction in (
            ("archived_X_preloaded", stock(1,x), stock(1,peer), 1),
            ("marked_Y_preloaded", stock(1,y), stock(1,peer), 1),
            ("X_peer_clear", stock(1,x), stock(0,peer), 1),
            ("Y_peer_clear", stock(1,y), stock(0,peer), 1),
            ("source_blank_peer_clear", stock(0,x), stock(0,peer), 1),
            ("source_blank_preloaded", stock(0,x), stock(1,peer), 1),
            ("reverse_X_launch", stock(0,peer), stock(1,x), -1)):
        for service in ("posted", "retained"):
            runs = [current_reading(a,b,direction,turn,service,x) for turn in turns]
            unchanged = [("signed_current_minus_zero_plus", r["signed_current_minus_zero_plus"]) for r in runs]
            for name, value in unchanged:
                np.testing.assert_allclose(value, runs[posted][name], atol=TOL)
            results[f"{title}/{service}"] = runs[posted]
    for k, v in results.items():
        if k.endswith("/posted"):
            np.testing.assert_allclose(v["signed_current_minus_zero_plus"], [0,1,0], atol=TOL)
    for k, expected in (("X_peer_clear",.5),("Y_peer_clear",0.),("source_blank_peer_clear",0.),
                        ("source_blank_preloaded",0.),("archived_X_preloaded",0.),("reverse_X_launch",.5)):
        np.testing.assert_allclose(results[k+"/retained"]["joint_directed_current_and_transported_X_tag"],
                                   expected, atol=TOL)
    return {"capture_sha256": digest, "archive_uri": rec["uri"], "archive_etag": rec["etag"],
            "rows": list(LAB.ROWS), "ports": list(LAB.PORTS), "sweep": 1,
            "owner_sector_words": [int(w) for w in words],
            "original_gateway_byte": int(banks[0,31]), "negative_count": posted,
            "dated_service_and_control_probabilities": results,
            "calibrated_native_coulomb_clock": charge_readout(x),
            "regional_orbital_comparison": collective(frames, stocks, posted),
            "two_separate_endpoint_work_stores": work_coin(turns[posted]),
            "instrument_branches_checked":len(results)*len(turns)}


def rounded(obj):
    if isinstance(obj, dict):
        return {k:rounded(v) for k,v in obj.items()}
    if isinstance(obj, list):
        return [rounded(v) for v in obj]
    if isinstance(obj, (float,np.floating)):
        value = round(float(obj), 10)
        return value or 0.
    return obj


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    record = rounded(measure())
    if args.check:
        assert record == json.loads(RESULT.read_bytes())
        print("Verified original capture, 126 instrument settings and regional current bounds.")
    else:
        RESULT.write_text(json.dumps(record,indent=2)+"\n")
