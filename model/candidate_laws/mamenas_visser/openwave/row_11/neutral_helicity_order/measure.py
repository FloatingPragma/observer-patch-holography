"""Read charged daughter arrows under conjugate neutral transfer on the held face."""

import argparse
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...row_09.native_energy_transfer.__main__ import branches
from ...row_24.current_coincidence.extended_routes import sectors
from ..heralded_parent_order.measure import comparison
from ..matched_axis_order import measure as prior


HERE = Path(__file__).resolve().parent
HELD, FACE = prior.HELD, prior.FACE
TOL = 2e-12
FAMILY = 2**17
SEEDS = (113027, 113033)
SECTOR_WORDS = tuple(product((0, 1), repeat=3))
ONE_MARK = tuple(SECTOR_WORDS.index(x) for x in ((1, 0, 0), (0, 1, 0), (0, 0, 1)))
FAR = ONE_MARK[2]
ORDER_WORD = FACE.WORDS.index((-1, -1, 1))
SITE_WORD = FACE.WORDS.index((1, -1, 1))
MODES = {"upper": 2, "lower": 0}


def projector(ray):
    return np.outer(ray, ray.conj())


def source_law(modes, label):
    """Run the two-port transfer for the requested calibrated neutral line."""
    law = FACE.law
    donor = MODES[label]
    source = projector(np.kron(modes[:, donor], modes[:, 1]))
    effects = [projector(ray) for ray in modes.T] + [law.SECTORS[1]]
    rows = []
    selected = np.kron(effects[1], effects[donor])
    for instruments in branches():
        out = law.channel(instruments, source)
        probabilities = [[law.probability(out, np.kron(a, b)) for b in effects] for a in effects]
        rows.append(probabilities)
        kept = selected @ out @ selected
        received = np.trace(kept.reshape(6, 6, 6, 6), axis1=0, axis2=2)
        np.testing.assert_allclose(received, effects[donor] / 4, atol=TOL, rtol=0)
    tape = np.array(rows)
    np.testing.assert_allclose(tape[:, 1, donor], [0.25, 0.25], atol=TOL, rtol=0)
    np.testing.assert_allclose(tape.sum(), 1, atol=TOL, rtol=0)
    return tape


def face_effects(modes, basis, turns):
    """Calculate the exact joint read and a separate sector-only circuit."""
    effects = {}
    for mode, neutral in MODES.items():
        for arm in prior.ARMS:
            resolved = []
            charge_only = []
            for ray in basis.T:
                stocks = (np.pad(ray, (3, 0)), modes[:, neutral], modes[:, 1])
                law = prior.instrument(stocks, turns, basis, arm)
                marked = law[:, :9].reshape(8, 3, 3).sum(axis=-1)
                start = np.einsum("a,b,c->abc", *stocks)
                independently_read = np.array([sectors(FACE.run_word(start, word, turns, arm))
                                               for word in FACE.WORDS])
                np.testing.assert_allclose(independently_read[:, ONE_MARK], marked, atol=TOL, rtol=0)
                np.testing.assert_allclose(independently_read.sum(), 1, atol=TOL, rtol=0)
                resolved.append(law)
                charge_only.append(independently_read)
            effects[mode, arm] = {"joint": np.array(resolved), "sectors": np.array(charge_only)}
    return effects


def check_conjugation(modes, basis, turns, effects):
    np.testing.assert_allclose(projector(modes[:, 2]).conj(), projector(modes[:, 0]), atol=TOL, rtol=0)
    np.testing.assert_allclose(projector(modes[:, 1]).conj(), projector(modes[:, 1]), atol=TOL, rtol=0)
    for a, b in zip(basis.T, basis.T[::-1], strict=True):
        np.testing.assert_allclose(projector(a).conj(), projector(b), atol=TOL, rtol=0)
    for turn in turns.values():
        np.testing.assert_allclose(turn.imag, 0, atol=TOL, rtol=0)
    for arm in prior.ARMS:
        upper = effects["upper", arm]
        lower = effects["lower", arm]
        expected = upper["joint"][::-1].copy()
        expected[:, :, :9] = expected[:, :, :9].reshape(3, 8, 3, 3)[..., ::-1].reshape(3, 8, 9)
        np.testing.assert_allclose(lower["joint"], expected, atol=TOL, rtol=0)
        np.testing.assert_allclose(lower["sectors"], upper["sectors"][::-1], atol=TOL, rtol=0)
        np.testing.assert_allclose(lower["sectors"][1], upper["sectors"][1], atol=TOL, rtol=0)
        np.testing.assert_allclose(lower["sectors"][:, :, FAR].sum(axis=-1), 3/8, atol=TOL, rtol=0)
        np.testing.assert_allclose(upper["sectors"][:, :, FAR].sum(axis=-1), 3/8, atol=TOL, rtol=0)
    for read, table in effects["lower", "flag_before_final"].items():
        np.testing.assert_allclose(table, effects["upper", "flag_before_final"][read], atol=TOL, rtol=0)


def radius(starts):
    return np.sqrt(np.log(2 * FAMILY / .01) / (2 * starts)) + TOL


def observe(material, basis, prep_rng, read_rng, source, effects, neutral):
    attempts, accepted = prior.face_banks(material, basis, prep_rng)
    tapes = []
    hits = []
    for n, effect in zip(accepted, effects, strict=True):
        emission = prior.bank(read_rng, source, int(n))
        outcomes = np.array([prior.bank(read_rng, effect, int(m)) for m in emission[:, 1, neutral]])
        assert outcomes.sum() == emission[:, 1, neutral].sum()
        tapes.append({"source": emission.tolist(), "face": outcomes.tolist()})
        hits.append(outcomes.sum(axis=0))
    return {"parent_records": attempts, "admitted_parents": accepted.tolist(), "records": tapes}, np.array(hits), accepted


def far_order(hits, admitted):
    selected = hits[:, :, 6:9]
    counts = selected.sum(axis=-1)
    assert counts.min() > 0
    rates = selected / counts[:, :, None]
    native = comparison(selected.sum(axis=1) / admitted[:, None], radius(admitted))
    matched = comparison(rates.mean(axis=1), radius(counts).mean(axis=1))
    return {"per_admitted_parent": native, "equal_sign_weight_given_arrival": matched,
            "arrivals_by_sign": counts.tolist()}


def summarize(stations):
    lower_arrow = 1.
    lower_equalized = 1.
    lower_axial_read = 1.
    lower_charge_witness = 1.
    axial_charge_bound = 0.
    far_gap_bound = 0.
    flagged_daughter_bound = 0.
    for station in stations:
        held = station["arms"]
        for mode, rank in (("upper", [0, 1, 2]), ("lower", [2, 1, 0])):
            order = held[mode]["coherent"]["order"]
            for metric in ("per_admitted_parent", "equal_sign_weight_given_arrival"):
                check = order[metric]
                assert list(check["rankings"]) == [tuple(rank)]
                intervals = check["direction_intervals"]
                witness = min((-intervals[key][1] if mode == "upper" else intervals[key][0])
                              for key in ("0->1", "1->2"))
                if metric == "per_admitted_parent":
                    lower_arrow = min(lower_arrow, witness)
                else:
                    lower_equalized = min(lower_equalized, witness)
            assert not held[mode]["flag_before_final"]["order"]["per_admitted_parent"]["arrows"]
            assert not held[mode]["flag_before_final"]["order"]["equal_sign_weight_given_arrival"]["arrows"]
        for arm in prior.ARMS:
            up, low = (held[mode][arm] for mode in MODES)
            a, b = (np.array(row["signed_sector_frequencies"]) for row in (up, low))
            e = np.array(up["sector_radius_99"]) + np.array(low["sector_radius_99"])
            far_a, far_b = (np.array(row["total_far_rate"]) for row in (up, low))
            far_gap_bound = max(far_gap_bound, float(np.max(abs(far_a-far_b) + e)))
            assert max(abs(far_a-far_b) - e) < TOL
            u, v = (np.array(row["joint_frequencies"]) for row in (up, low))
            f = np.array(up["joint_radius_99"]) + np.array(low["joint_radius_99"])
            if arm == "coherent":
                axial_charge_bound = max(axial_charge_bound, float(np.max(abs(a[1]-b[1]) + e[1])))
                assert np.max(abs(a[1] - b[1])) < e[1]
                child_margin = abs(u[1, ORDER_WORD, 6] - v[1, ORDER_WORD, 6]) - f[1]
                charge_margin = abs(a[0, SITE_WORD, FAR] - b[0, SITE_WORD, FAR]) - e[0]
                lower_axial_read = min(lower_axial_read, float(child_margin))
                lower_charge_witness = min(lower_charge_witness, float(charge_margin))
            else:
                flagged_daughter_bound = max(flagged_daughter_bound, float(np.max(abs(u-v) + f[:, None, None])))
                assert np.all(abs(u-v) < f[:, None, None])
    assert min(lower_arrow, lower_equalized, lower_charge_witness, lower_axial_read) > 0
    return {"minimum_adjacent_arrow_99": lower_arrow,
            "minimum_adjacent_equalized_arrow_99": lower_equalized,
            "minimum_axial_parent_daughter_difference_99": lower_axial_read,
            "maximum_axial_parent_sector_difference_99": axial_charge_bound,
            "minimum_circular_parent_sector_difference_99": lower_charge_witness,
            "maximum_total_far_difference_99": far_gap_bound,
            "maximum_flagged_daughter_difference_99": flagged_daughter_bound}


def run():
    raw = (HELD.HERE / "sources.json.gz").read_bytes()
    source_donors = json.loads(gzip.decompress(raw))["levels"]
    (modes, _), (charged, _) = FACE.references()[0]
    basis = charged[3:]
    turns = {(i, sign): sum(FACE.law.seam_kraus(tuple(FACE.PORTS[p] for p in pair),
                                              np.sqrt(2) if sign < 0 else 0))
             for i, pair in enumerate(FACE.PAIRS) for sign in FACE.SIGNS}
    sources = {mode: source_law(modes, mode) for mode in MODES}
    np.testing.assert_allclose(sources["upper"], HELD.actual_source("emitted")[3], atol=TOL, rtol=0)
    effects = face_effects(modes, basis, turns)
    check_conjugation(modes, basis, turns, effects)
    levels = {}
    for level, windows in source_donors.items():
        material = []
        for window in windows:
            for cell in window["donors"]:
                port, _, stocks = FACE.recovered(cell)
                material.append(([level, cell["cell"], port], stocks[0]))
        stations = []
        for seed in SEEDS:
            prep_rng, read_rng = map(np.random.default_rng, np.random.SeedSequence([seed, int(level)]).spawn(2))
            arms = {mode: {} for mode in MODES}
            for (mode, arm), law in effects.items():
                rows = {}
                for read, probabilities in law.items():
                    tape, hits, admitted = observe(material, basis, prep_rng, read_rng, sources[mode],
                                                   probabilities, MODES[mode])
                    rows[read] = tape
                    frequencies = hits / admitted[:, None, None]
                    errors = radius(admitted)
                    assert np.all(abs(frequencies-probabilities/2) < errors[:, None, None])
                    if read == "joint":
                        rows["joint_frequencies"] = frequencies.tolist()
                        rows["joint_radius_99"] = errors.tolist()
                        rows["order"] = far_order(hits, admitted)
                    else:
                        rows["signed_sector_frequencies"] = frequencies.tolist()
                        rows["sector_radius_99"] = errors.tolist()
                        rows["total_far_rate"] = (hits[:, :, FAR].sum(axis=1)/admitted).tolist()
                arms[mode][arm] = rows
            stations.append({"seed": seed, "arms": arms})
        levels[level] = stations
    assert len(levels) * len(SEEDS) * len(effects) * 3 * (8 * (14 + 8 + 3) + 1) <= FAMILY
    return {"source_sha256": sha256(raw).hexdigest(),
            "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "preparation_shots": prior.SHOTS, "family": FAMILY, "ports": FACE.PORTS,
            "contact_words": FACE.WORDS, "sector_words": SECTOR_WORDS,
            "source_laws": {key: value.tolist() for key, value in sources.items()},
            "summary": summarize([station for stations in levels.values() for station in stations]),
            "levels": levels}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    raw = HELD.encoded(result)
    path = HERE / "records.json.gz"
    if args.write:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    elif gzip.decompress(path.read_bytes()) != raw:
        raise SystemExit("Neutral helicity records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
