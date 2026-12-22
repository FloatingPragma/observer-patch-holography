"""Search the realized level-202 single-contact menu for passive daughter edges."""

import argparse
from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation.reader import peer
from model.experiments.mamenas_visser_formation.reference import Y, operators
from ...clock_readout import angle_read, analyzers, histogram, projector

HERE = Path(__file__).resolve().parent
LEVEL = 202
SEEDS = (489157, 489173)
RAMSEY = 2**26
TRIALS = 2**22
FAMILY = 4096
POPCOUNT = np.array([i.bit_count() for i in range(256)])
FRAMES = law.port_vectors()


@cache
def orientation(p, q):
    if p == q:
        return "identical"
    u, v = FRAMES[0][[p, q]]
    if np.allclose(u, -v, rtol=0, atol=1e-14):
        return "antipodal"
    return "neighbor" if u @ v > 0 else "nonneighbor"


@cache
def spectrum(p, q, booked):
    turn = sim.rotation(p, q, booked)
    contrast = np.sqrt(min(2.0, booked / 2))
    refs = []
    for sector, frame in enumerate(FRAMES):
        u, v = frame[[p, q]]
        analytic = law.THETA * np.linalg.norm(
            contrast * (u + v) / 4 + contrast**2 * np.cross(u, v) / 8
        )
        i = 3 * sector
        values, vectors = np.linalg.eig(turn[i : i + 3, i : i + 3])
        phase = -np.angle(values)
        order = np.argsort(phase)
        np.testing.assert_allclose(
            phase[order], [-analytic, 0, analytic], atol=2e-12, rtol=0
        )
        vectors = vectors[:, order]
        if analytic > 1e-10:
            np.testing.assert_allclose(
                vectors.conj().T @ vectors, np.eye(3), atol=2e-12, rtol=0
            )
        refs.append((np.pad(vectors, ((i, 3 - i), (0, 0))), float(analytic)))
    return refs


def archive_input(path):
    with np.load(path, allow_pickle=False) as tape:
        meta = json.loads(str(tape["metadata"]))
        assert (meta["level"], meta["radius"], meta["sweeps"], meta["arm"]) == (
            202,
            16,
            48,
            "native",
        )
        return {
            "owners": tuple(int(a) for a in tape["owners"]),
            "words": tape["words"],
            "sign_banks": tape["sign_banks"],
        }, int(meta["center"])


def ordered_gate(cfg, geometry, owner, slot):
    other, back = peer(cfg, LEVEL, owner, slot)
    p, q = geometry(owner)[slot], geometry(other)[back]
    return other, (p, q) if owner < other else (q, p)


def scan(tape, cfg, geometry):
    owners = tape["owners"]
    index = {owner: i for i, owner in enumerate(owners)}
    counts = POPCOUNT[tape["sign_banks"]]
    total, marked, positions = Counter(), Counter(), Counter()

    def add(scope, p, q, row, opposite):
        positions[scope] += 1
        for booked, count in enumerate(np.bincount(row, minlength=9)):
            if count:
                key = (scope, p, q, booked)
                total[key] += int(count)
                if opposite:
                    marked[key] += int(count)

    for i, owner in enumerate(owners):
        word = int(tape["words"][i])
        for seam, (p, q) in enumerate(law.LABELLING):
            add("internal", p, q, counts[:, i, seam], ((word >> p) ^ (word >> q)) & 1)
        for slot, p in enumerate(geometry(owner)):
            other, back = peer(cfg, LEVEL, owner, slot)
            if other in index and other < owner:
                continue
            q = geometry(other)[back]
            if other in index:
                np.testing.assert_array_equal(
                    tape["sign_banks"][:, i, 30 + slot],
                    tape["sign_banks"][:, index[other], 30 + back],
                )
            other_word = int(sim.source_words(LEVEL, (other,), "native")[0])
            a, b = (p, q) if owner < other else (q, p)
            add(
                "gateway",
                a,
                b,
                counts[:, i, 30 + slot],
                ((word >> p) ^ (other_word >> q)) & 1,
            )

    summary = {scope: Counter() for scope in positions}
    witnesses = {}
    for (scope, p, q, m), n in sorted(total.items()):
        (_, clear), (_, charged) = spectrum(p, q, m)
        active = clear > 1e-10
        one_fits = active and clear < 2 * charged
        two_fit = active and clear <= charged
        assert not two_fit
        label = "silent" if not active else "one_fits" if one_fits else "neither_fits"
        bucket = summary[scope]
        bucket["booked_banks"] += n
        bucket[label] += n
        opposite = marked[scope, p, q, m]
        bucket["opposite_sector_banks"] += opposite
        bucket[f"opposite_sector_{label}"] += opposite
        if active and opposite:
            witnesses.setdefault((orientation(p, q), min(4, m)), (p, q, m))
    return {
        "owners": len(owners),
        "sweeps": len(counts),
        "unique_contacts": positions,
        "summary": summary,
        "ordered_cases": [
            [scope, p, q, m, n, marked[scope, p, q, m]]
            for (scope, p, q, m), n in sorted(total.items())
        ],
    }, witnesses


def donor_stock(tape, cfg, geometry, owner):
    position = tape["owners"].index(owner)
    word = int(tape["words"][position])
    assert word.bit_count() == 1
    port = word.bit_length() - 1
    stock = Y.astype(complex)
    masks = tape["sign_banks"][:, position]
    for time, row in enumerate(masks):
        order = range(30) if time % 2 == 0 else reversed(range(30))
        for i in order:
            p, q = law.LABELLING[i]
            if port in (p, q):
                stock = sim.rotation(p, q, int(POPCOUNT[row[i]])) @ stock
        for slot, p in enumerate(geometry(owner)):
            if p == port:
                _, (a, b) = ordered_gate(cfg, geometry, owner, slot)
                stock = sim.rotation(a, b, int(POPCOUNT[row[30 + slot]])) @ stock
    np.testing.assert_allclose(np.vdot(stock, stock), 1, atol=2e-12, rtol=0)
    return port, stock


def calibration(case, rng):
    p, q, m = case
    refs = spectrum(*case)
    output = []
    for rays, gap in refs:
        low, middle = rays[:, :2].T
        density = projector((low + middle) / np.sqrt(2))
        out = law.channel(operators(p, q, m, 8), density)
        banks = {
            axis: histogram(
                rng,
                [law.probability(out, e) for e in analyzers(low, middle, axis)],
                RAMSEY,
            )
            for axis in ("X", "Y")
        }
        lo, hi = angle_read(banks, FAMILY)
        interval = [-hi, -lo]
        assert interval[0] < gap < interval[1]
        output.append({"gap": gap, "interval_99": interval, "quadratures": banks})
    clear, marked = (row["interval_99"] for row in output)
    margin = 2 * (clear[0] - marked[1])
    assert margin > 0
    return {
        "case": case,
        "clear_marked_readings": output,
        "two_neutral_deficit_lower_99": margin,
        "one_neutral_inside_full_charged_drop": clear[1] < 2 * marked[0],
    }


def contact_records(case, stock, rng, incoming_clear):
    (clear, _), (marked, _) = spectrum(*case)
    turn = sim.rotation(*case)
    choice = abs(marked.conj().T @ stock) ** 2
    admitted = rng.multinomial(TRIALS, choice / choice.sum())
    tables = []
    for parent, shots in enumerate(admitted):
        prepared = np.outer(marked[:, parent], clear[:, incoming_clear])
        out = []
        for sign in (1, -1):
            read = turn @ ((prepared + sign * prepared.T) / 2) @ turn.T
            left = marked.conj().T @ read @ clear.conj()
            right = clear.conj().T @ read @ marked.conj()
            out.append(abs(np.stack([left, right.T])) ** 2)
        probability = np.array(out)
        np.testing.assert_allclose(probability.sum(), 1, atol=2e-12, rtol=0)
        expected = np.zeros(probability.shape)
        expected[:, :, parent, incoming_clear] = 0.25
        np.testing.assert_allclose(probability, expected, atol=2e-12, rtol=0)
        tables.append(
            rng.multinomial(int(shots), expected.ravel()).reshape(expected.shape)
        )
    observed = np.array(tables)
    assert observed.sum() == TRIALS
    transfer = int(observed[:, :, 1].sum())
    excited = int(observed[:, :, 1, :, 1:].sum())
    assert transfer and excited == transfer * int(incoming_clear != 0)
    return {
        "incoming_clear_line": incoming_clear,
        "charged_parent_admissions": admitted.tolist(),
        "balanced_transfers": transfer,
        "transfers_with_positive_clear_line": excited,
        "qualified_daughter_events": 0,
        "counts_by_parent_sign_location_daughter_neutral": observed.tolist(),
    }


def run(protocol):
    cfg = sim.read_protocol(protocol)
    geometry = sim.certified_gateways(cfg, LEVEL)
    wide = HERE.parent / "long_slice" / "wide_trajectory.npz"
    first, center_a = archive_input(wide)
    prior = HERE.parent / "level202_slice" / "records.json.gz"
    root_seven = json.loads(gzip.decompress(prior.read_bytes()))["windows"][1]
    assert root_seven["root_face"] == 7
    center_b = int(root_seven["source"])
    layout = sim.build_slice(cfg, LEVEL, center_b, 5 + 16, geometry)
    second = sim.evolve(layout, LEVEL, 5, 16, sim.wide_draws(LEVEL))
    primary, cases = scan(first, cfg, geometry)
    held, held_cases = scan(second, cfg, geometry)
    candidates = sorted(
        case for kind, case in cases.items() if kind == ("nonneighbor", 1)
    )
    assert len(candidates) == 1
    contact = candidates[0]
    assert held_cases.keys() == cases.keys()
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        control_rng = np.random.default_rng(np.random.SeedSequence([seed, 1]))
        meters = [calibration(case, rng) for case in cases.values()]
        assert any(row["one_neutral_inside_full_charged_drop"] for row in meters)
        tallies = []
        for tape, center in ((first, center_a), (second, center_b)):
            port, stock = donor_stock(tape, cfg, geometry, center)
            tallies.append(
                {
                    "owner": str(center),
                    "port": port,
                    **contact_records(contact, stock, rng, incoming_clear=0),
                }
            )
        _, stock = donor_stock(first, cfg, geometry, center_a)
        control = contact_records(contact, stock, control_rng, incoming_clear=1)
        labs.append(
            {
                "seed": seed,
                "clock_menu": meters,
                "cold_contact": tallies,
                "preloaded_clear_control": control,
            }
        )
    min_gap = min(
        row["two_neutral_deficit_lower_99"] for lab in labs for row in lab["clock_menu"]
    )
    transfers = sum(
        row["balanced_transfers"] for lab in labs for row in lab["cold_contact"]
    )
    return {
        "source_sha256": sha256(wide.read_bytes()).hexdigest(),
        "held_address_roster_sha256": sha256(prior.read_bytes()).hexdigest(),
        "held_sign_words_sha256": sha256(second["sign_banks"].tobytes()).hexdigest(),
        "held_observer_clicks_sha256": sha256(
            second["click_words"].tobytes()
        ).hexdigest(),
        "center_a": str(center_a),
        "center_b": str(center_b),
        "summary": {
            "measured_clock_classes": len(cases),
            "minimum_two_neutral_deficit_lower_99": min_gap,
            "selected_one_neutral_budget_contact": contact,
            "balanced_cold_transfers": transfers,
            "cold_trials": len(labs) * 2 * TRIALS,
            "qualified_daughter_events": 0,
            "preloaded_positive_clear_transfers": sum(
                lab["preloaded_clear_control"]["transfers_with_positive_clear_line"]
                for lab in labs
            ),
        },
        "wide": primary,
        "held": held,
        "stations": labs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = run(args.protocol)
    data = (json.dumps(report, indent=2, allow_nan=False) + "\n").encode()
    path = HERE / "results.json.gz"
    if args.write:
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    elif gzip.decompress(path.read_bytes()) != data:
        raise SystemExit("The level-202 seam search receipts differ")
    print(json.dumps(report["summary"], indent=2))


if __name__ == "__main__":
    main()
