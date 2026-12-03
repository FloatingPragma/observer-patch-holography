"""Compare the joint work reading with the multiplicities of the same source's records.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import log, prod
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

from ...experiments.neutral_current.native_preparation import NativePreparation, TABLE_HASH, build_table
from ...particles.source_intervention import journals
from ...thermal_probes.work.work_probe import observed
from ..row_02.herald import require
from ..row_02.tagged_energy import conditional_endpoint, transducer, UP, DOWN
from ..row_26.boundary_survey import ARCHIVE, CENTER, EXPECTED_HASH, SEAMS, WORDS
from .overlap_meter import INPUT
from model.experiments.joined_seam.replay import DOUBLE, VACANT

HERE = Path(__file__).resolve().parent
RESULT = HERE / "completion-meter.json"
OWNERS = (1, 3)
SOURCES = tuple(owner for seam in SEAMS for owner in seam)
MULTIPLICITIES = (1, 5, 1)


def freeze(value):
    if isinstance(value, list):
        return tuple(map(freeze, value))
    return value


def weak_control(word):
    """Remote partners read their own weak ports on fresh copies of the registered 11 arm."""
    z = (UP, DOWN)
    x = ((UP+DOWN)/sp.sqrt(2), (UP-DOWN)/sp.sqrt(2))
    axes = {"matched_Z":(z,z), "matched_X":(x,x), "crossed_ZX":(z,x)}
    gate, _, blank = transducer()
    collar = sp.Matrix([1,1])/sp.sqrt(2)
    orders = []
    for end, start, peer, own, other in word["birth_record"]:
        require(end == 1 and start == own and {own,other} == {0,2}, "Invalid named birth")
        orders.append([DOUBLE if q == 2 else VACANT for q in (own,other)])
    require([r[2] for r in word["birth_record"]] == [25,0], "Different remote partners")
    generator = np.random.default_rng(2026120245)
    results = {}
    for name, (left_axis,right_axis) in axes.items():
        weights, sources = [], []
        for first,second in product(left_axis,right_axis):
            rho = sp.kronecker_product(conditional_endpoint(orders[0],first),
                                       conditional_endpoint(orders[1],second))
            sources.append(rho)
            loaded = sp.diag(sp.zeros(1),sp.kronecker_product(collar*collar.H, rho))
            spent = (blank.H*gate*loaded*gate.H*blank)[0]
            weights.append(sp.simplify(spent))
        require(sum(sources,sp.zeros(4))/4 == sp.eye(4)/4, "Unconditioned region differs")
        expected = [0,sp.S.Half,sp.S.Half,0] if name.startswith("matched") else [sp.Rational(1,4)]*4
        require(weights == expected,"Incorrect work response on the heralded source")
        trials = generator.multinomial(65536,[.25]*4)
        spent = generator.binomial(trials,np.array(weights,dtype=float))
        results[name] = {"source_word_11_heralded_trials":trials.tolist(), "gap_spent":spent.tolist(),
                         "probability_per_herald":list(map(str,weights))}
    return {"remote_partners":[25,0],"unconditioned_local_weak_reference":"I4/4",
            "modular_generator_on_conditional_support":"log(4) I4",
            "opposite_herald_fraction_half_to_three_quarters":{
                "connected_change_of_driven_cost_gaps":"1/8", "modular_change_nats":"0"},
            "paired_replay_seed":2026120245,"panels":results,
            "scope":"Separate matched-copy Z or X detectors at the two remote birth partners. Portfolios are conditioned on their reports, with each individual sign kept balanced. Summing over both reports restores the same undriven local ensemble."}


def acquire(folder, tables):
    with np.load(ARCHIVE, allow_pickle=False) as saved:
        require(sha256(ARCHIVE.read_bytes()).hexdigest() == EXPECTED_HASH, "Different base release")
        native = NativePreparation(folder, tables or build_table(folder), level=1, seed=int(saved["seed"]), release="20261201-coupled-v2")
        require(np.array_equal(native.untreated, saved["primary_rows"]), "Different material release")
        survey = saved["first_receipts"]
    with np.load(INPUT, allow_pickle=False) as comparison:
        historic_rows, historic_journals = comparison["rows"], comparison["receipts"]
    exe = folder / "scheduled"
    subprocess.run(["c++","-std=c++17","-O3",ARCHIVE.parent / "scheduled.cpp","-o",exe], check=True)
    appointed = {tuple(q for bit in bits for q in (2*bit, 2-2*bit)): i for i,bits in enumerate(WORDS)}
    out = []
    for preparation in product(range(3), repeat=4):
        settings = {key:(q,-1,-1,-1) for key,q in zip(SOURCES,preparation,strict=True)}
        rows = native.run(settings)
        history, commits = journals(native, rows, exe, folder)
        home = ((history[CENTER, list(SOURCES)] >> 2) & 3).tolist()
        require(home == list(preparation), "Receiver did not obtain the source word")
        # Only the transported value (bits 2 and 3) may vary in each first receipt.
        require(np.array_equal(history & 0xfff3, survey & 0xfff3) and
                np.array_equal(rows[:,7:14],native.untreated[:,7:14]), "Optical appointment changed")
        word = appointed.get(preparation)
        if word is not None:
            require(np.array_equal(rows,historic_rows[word]) and
                    np.array_equal(history,historic_journals[word]), "Different source-work preparation")
        reader = observed(lambda owner: (tuple(native.graph[owner]), rows[owner]))
        sealed, provenance = [], []
        for owner in OWNERS:
            initial, final, services = reader(owner)
            births = [(int(peer), q, other) for _,peer,q,other,decision in services if decision == 1]
            require(len(births) <= 1, "Multiple strict births at a station")
            sealed.append(final)
            # A final vacancy/double/held single or one fully oriented named birth.
            provenance.append([final, initial, *births[0]] if births else [final, initial])
        out.append({"input":home,"input_multiplicity":prod(MULTIPLICITIES[q] for q in home),
                    "release":sealed,"birth_record":provenance,"registered_word":word,"commits":commits})
    return {"base_kernel":native.kernel_hash, "registrations":out}


def derive(source):
    records = source["registrations"]
    require(len(records) == 81 and len({tuple(r["input"]) for r in records}) == 81 and
            sum(r["input_multiplicity"] for r in records) == 7**4, "Incomplete sharp-source census")
    targets = sorted((r for r in records if r["registered_word"] is not None),key=lambda r:r["registered_word"])
    work = json.loads((HERE/"connected-work.json").read_text())
    require([r["release"] for r in targets] == work["paired_native_terminal_loads"] and
            work["source_word_reader"] == CENTER and work["reverse_stroke_cost_in_apparatus_gaps"]["difference"] == "1/32",
            "Work meter uses a different source")
    families = {"ordinary_four_site_preparation":records,
                "fixed_sharp_source_total_four":[r for r in records if sum(r["input"]) == 4],
                "two_complementary_seams":targets}
    scores = {}
    for name, family in families.items():
        panels = {}
        for aperture in ("input","release","birth_record"):
            require(len({freeze(r[aperture]) for r in targets}) == 4,
                    "Aperture does not distinguish all portfolio words")
            counts = Counter()
            for row in family:
                counts[freeze(row[aperture])] += row["input_multiplicity"]
            n = [counts[freeze(row[aperture])] for row in targets]
            ratio = Fraction(n[1]*n[2], n[0]*n[3])
            total = sum(counts.values())
            # Change only the four appointed physical input probabilities.
            # Each input has one fine preparation in every reference above.
            step = Fraction(1,16*total)
            tangent = log(ratio)
            def entropy_shift(sign):
                p = np.array(n)/total
                q = p+sign*float(step)*np.array([1,-1,-1,1])
                return float(np.sum(p*np.log(p)-q*np.log(q)))
            minus, plus = entropy_shift(-1), entropy_shift(1)
            panels[aperture] = {"word_multiplicities_00_01_10_11":n,
                "exp_eight_times_connected_modular_contrast":str(ratio),
                "connected_modular_contrast_nats":log(ratio)/8,
                "implied_gain_nats_per_apparatus_gap":4*log(ratio),
                "fixed_optical_geometry_entropy_tangent_nats":tangent,
                "two_sided_probability_step":str(step),
                "entropy_changes_minus_plus_nats":[minus,plus]}
        scores[name] = {"source_columns":sum(r["input_multiplicity"] for r in family),"apertures":panels}
    return {"level":1,"observer":CENTER,"source_sites":list(SOURCES),"meter_sites":list(OWNERS),
            "seed":2026120113,"input_sha256":sha256(INPUT.read_bytes()).hexdigest(),
            "work_sha256":sha256((HERE/"connected-work.json").read_bytes()).hexdigest(),"table_sha256":TABLE_HASH,
            "changed_arrival_versions_or_ingress":0,"receiver_origin_pairs_per_release":80**2,
            "commits_per_release":sorted({r["commits"] for r in records}),
            "connected_driven_cost_apparatus_gaps":"1/32", "reference_comparisons":scores,
            "native_birth_remote_herald_control":weak_control(targets[3]),
            "scope":"Counts of equally weighted input slots with 76 spectator preparations, native ballots and enrollment fixed. Sharp material settlement sees the input loads. The count is a preparation reference, not a proof of a physical Gibbs or vacuum reference.",
            **source}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--acquire",action="store_true")
    cli.add_argument("--verify",action="store_true")
    cli.add_argument("--tables",type=Path)
    args = cli.parse_args()
    if args.acquire:
        with TemporaryDirectory() as work:
            measured = acquire(Path(work),args.tables)
    else:
        previous = json.loads(RESULT.read_text())
        measured = {k:previous[k] for k in ("base_kernel","registrations")}
    result = derive(measured)
    if args.verify:
        require(result == json.loads(RESULT.read_text()), "Completion score differs from the deposited result")
        print("Verified the source multiplicities, same-source work and regional readouts.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
