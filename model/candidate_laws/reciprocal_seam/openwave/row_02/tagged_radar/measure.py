"""Two calibrated radars reading a local load-and-charge transponder."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

from ...row_29.forced_step import forced_step as archives
from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from model.experiments.joined_seam.replay import LOADS

HERE = Path(__file__).resolve().parent
RER = HERE.parents[5]
SEED = 2026120113
SITES = (25, 66)
INTERVAL, LEG = 64, 30
FLOOR = 0.001


def tagged(pointer):
    return tuple(pointer) == (1, -3)


def port(chart, owner):
    seam = next(int(s) for s in chart.outward(owner)[1] if not chart.bridge[s])
    face = int(chart.plus[seam])
    return seam, chart.C[:, face].toarray().ravel()


def source_records(data):
    graph, reverse, rows, field = (data[k] for k in ["neighbors", "reverse", "primary_rows", "electric"])
    ranks = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    def pair(left, right):
        s = int(np.flatnonzero(graph[left] == right)[0])
        back = int(reverse[left, s])
        assert graph[right, back] == left and ranks[left, s] == ranks[right, back]
        word, peer_word = int(rows[left, 4 + s]), int(rows[right, 4 + back])
        assert word >> 4 == peer_word >> 4 and word & 3 == (peer_word >> 2) & 3
        flux = int(field[left, s])
        assert flux == -int(field[right, back]) and flux != -128
        return {"owners": [left, right], "slots": [s, back], "rank": int(ranks[left, s]),
                "joint_words": [word, peer_word], "outward_changes": [flux, -flux]}
    birth = pair(*SITES)
    later = pair(25, 1)
    assert [word >> 4 for word in birth["joint_words"]] == [1, 1]
    assert [word >> 4 for word in later["joint_words"]] == [0, 0]
    assert later["rank"] > birth["rank"] and later["outward_changes"] == [0, 0]
    before = [[int(rows[a, 0]), int(field[a, 5])] for a in SITES]
    born = [[1, before[k][1] + birth["outward_changes"][k]] for k in range(2)]
    settled = [[int(rows[a, 1]), int(field[a, 6])] for a in SITES]
    assert before == [[2, -3], [0, 0]] and born == settled == [[1, -3], [1, 0]]
    assert (later["joint_words"][0] & 3) == 1
    compatible = [(t.left, t.right) for t in repair_terms(6, 0)
                  if t.flux == birth["outward_changes"][0]]
    assert set(compatible) == {(5, 4)}
    return {"birth": birth, "later_quiet_contact": later, "prebirth": before,
            "heralded": born, "settled": settled}


def challenge(stepper, chart, background, anchor, gates, sign, epoch):
    # The three columns start with the same accumulated history and local clock.
    electric = np.repeat(background[0][:, None], 3, axis=1)
    magnetic = np.repeat(background[1][:, None], 3, axis=1)
    source_seam, kick = port(chart, anchor)
    electric[:, :2] += sign * kick[:, None]
    destinations = [(name, *port(chart, name)) for name in gates]
    reception, returned, value = None, None, None
    for offset in range(INTERVAL):
        if reception is None and offset <= LEG:
            for site, seam, reply in destinations:
                incoming = electric[seam, 0] - electric[seam, 2]
                if abs(incoming) >= FLOOR:
                    reception = {"owner": site, "clock": epoch + offset, "sign": int(np.sign(incoming))}
                    electric[:, 0] += reception["sign"] * reply
                    break
        echo = electric[source_seam, 0] - electric[source_seam, 1]
        if (returned is None and reception is not None and
                epoch + offset <= reception["clock"] + LEG and abs(echo) >= FLOOR):
            returned, value = epoch + offset, round(float(echo), 9)
        if not destinations:
            assert echo == 0
        stepper.step(electric, magnetic)
    result = {"launch": epoch, "launch_sign": sign, "accepted_at": reception,
              "received_at_home": returned, "elapsed": None if returned is None else returned - epoch,
              "signed_echo": value}
    return (electric[:, 0].copy(), magnetic[:, 0].copy()), result


def run(ldc):
    directory = ldc / "science/sphere_light"
    sys.path.insert(0, str(directory))
    import chart as charts
    import light

    wiring = charts.load_wiring(subprocess.check_output(["node", str(directory / "export_wiring.mjs"), "1"]))
    for name, expected in zip(("peers", "back", "enrolled"), archives.archive(1)):
        np.testing.assert_array_equal(wiring[name], expected)
    chart = charts.build(wiring)
    stepper = light.Stepper(chart)
    archive = RER / archives.RUNS / f"level1-seed{SEED}.npz"
    with np.load(archive, allow_pickle=False) as data:
        source = source_records(data)
        initial_field = data["electric"][chart.seam_a, chart.seam_slot].astype(float)
    assert np.all(initial_field != -128)
    swap = swap_term(5, 4)
    moved = [[LOADS[s], CHARGE_THIRDS[s]] for s in (swap.left, swap.right)]
    assert moved == source["settled"][::-1]
    pair_seam = int(chart.seam_of[3 * SITES[0] + source["birth"]["slots"][0]])
    assert chart.seam_a[pair_seam] == 25
    cases = {}
    census = {}
    for anchor in (0, 40):
        samples = {}
        for arm in ("retained", "displaced", "withheld_birth"):
            pointers = source["prebirth"] if arm == "withheld_birth" else source["settled"]
            # In shot 0 this birth has zero seam increment; withholding it preserves the field reference.
            assert source["birth"]["outward_changes"] == [0, 0]
            background = initial_field.copy(), np.zeros(chart.F)
            samples[arm] = []
            for i, sign in enumerate((1, -1, 1)):
                if arm == "displaced" and i == 1:
                    pointers = moved
                    background[0][pair_seam] += swap.flux - swap.prior_flux
                gates = [a for a, ptr in zip(SITES, pointers) if tagged(ptr)]
                background, sample = challenge(stepper, chart, background, anchor, gates, sign, INTERVAL * i)
                samples[arm].append(sample)
        assert len({r["elapsed"] for r in samples["retained"]}) == 1
        assert all(r["elapsed"] is not None for arm in ("retained", "displaced") for r in samples[arm])
        assert all(r["elapsed"] is None for r in samples["withheld_birth"])
        cases[str(anchor)] = samples
        # On this tiny chart survey every possible transponder mounting with the same seam rule.
        signatures = {}
        for address in np.flatnonzero(chart.member):
            if not any(not chart.bridge[s] for s in chart.outward(address)[1]):
                continue
            _, sample = challenge(stepper, chart, (initial_field, np.zeros(chart.F)), anchor, [int(address)], 1, 0)
            signatures[int(address)] = sample["elapsed"]
        census[anchor] = signatures
    all_sites = sorted(census[0].keys() & census[40].keys())
    def pair(a):
        return [census[0][a], census[40][a]]
    fingerprints = {str(a): pair(a) for a in all_sites}
    for idx, site in enumerate(SITES):
        assert pair(site) == [cases[str(a)]["displaced"][idx]["elapsed"] for a in (0, 40)]
    assert pair(25) != pair(66)
    nearby = [a for a in all_sites if all(t is not None and abs(t-u) <= 1 for t,u in zip(pair(a),pair(25)))]
    return {"scope": "Fixed-mount optical calibration. Gate pointers are supplied from each preparation and remain fixed between interventions; only the field evolves during the three challenges.",
            "release": "20261203-electric-seams-v1", "level": 1, "seed": SEED, "electric_shot": 0,
            "release_manifest_sha256": hashlib.sha256((RER / archives.RUNS / "manifest.json").read_bytes()).hexdigest(),
            "archive_sha256": hashlib.sha256(archive.read_bytes()).hexdigest(),
            "source": source, "displaced_gate_pointers": moved, "control_transfer_thirds": int(swap.flux),
            "threshold": FLOOR, "max_leg": LEG, "challenge_separation": INTERVAL,
            "stations": cases, "survey": {"addresses_with_a_nonbridge_port": len(all_sites),
                "exact_aliases_of_25": [a for a in all_sites if pair(a) == pair(25)],
                "aliases_within_one_tick_each": nearby, "receiver_0_and_40_ticks": fingerprints}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path, default=RER.parent / "large-defect-collider")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    out = run(args.ldc.resolve())
    file = HERE / "readings.json"
    if args.write:
        file.write_text(json.dumps(out, indent=2) + "\n")
    elif out != json.loads(file.read_text()):
        raise ValueError("Repeat range records differ")
    print({a: [[r["elapsed"] for r in rows] for rows in cases.values()] for a,cases in out["stations"].items()})
    print({k: v for k,v in out["survey"].items() if k != "receiver_0_and_40_ticks"})


if __name__ == "__main__":
    main()
