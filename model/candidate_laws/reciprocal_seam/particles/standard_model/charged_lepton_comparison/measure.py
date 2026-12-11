"""Replay the face and charged-flight comparisons and test the two independent lepton spacings."""
import argparse
from fractions import Fraction as F
from itertools import combinations
import json
from math import cos, floor, pi, sqrt
from pathlib import Path
import subprocess

import numpy as np
from scipy.linalg import eigvalsh_tridiagonal
import sympy as sp

from .face import MANIFEST, digest, read_face

HERE = Path(__file__).resolve().parent
STUDY = Path("model/candidate_laws/reciprocal_seam/openwave/row_02/electron_weighing")
PR = "943558474fb0192427ef546e48f0a3e9fa771ee3"
BALANCE_PR = "d877413d171e32a0db8a9ab177a2a04e4fffa24e"
WORDS = "90b8d9bbff8dae99c60afd1bddc31b5eb91e4126d5193d27a011cf6ed4e61ea4"
HISTORICAL = "65227738cf94125d9d795f996941efe260d80925"
MASSES = tuple(map(F, ("0.51099895069", "105.6583755", "1776.93")))
ERRORS = tuple(map(F, ("0.00000000016", "0.0000023", "0.09")))


def span(triple):
    a, b, c = triple
    return (c-a)/(b-a)


def span_box(boxes):
    # For a < b < c the spacing ratio increases with a and c and decreases with b.
    a, b, c = boxes
    assert a[1] < b[0] and b[1] < c[0]
    return (span((a[0], b[1], c[0])), span((a[1], b[0], c[1])))


def certified_modes(diagonal, lower_diagonal=None, count=None):
    """Enclose each tridiagonal eigenvalue using exact sign counts at rational endpoints."""
    n = len(diagonal)
    estimates = eigvalsh_tridiagonal(np.array(diagonal, dtype=float), np.full(n-1, -0.5))
    if count is not None:
        estimates = estimates[:count]

    def below(diag, x):
        previous, current, changes = F(0), F(1), 0
        for d in diag:
            term = (d-x)*current - previous/4
            assert term != 0
            changes += int((term > 0) != (current > 0))
            previous, current = current, term
        return changes

    intervals = []
    for j, estimate in enumerate(estimates):
        cut = F(floor(estimate * 10**8), 10**8)
        lo, hi = cut - F(1, 10**8), cut + F(2, 10**8)
        assert below(lower_diagonal if lower_diagonal is not None else diagonal, lo) == j
        assert below(diagonal, hi) == j+1
        intervals.append((lo, hi))
    return intervals


def all_triples(levels, target_box):
    comparisons = []
    for i, j, k in combinations(range(len(levels)), 3):
        bounds = span_box((levels[i], levels[j], levels[k]))
        comparisons.append(dict(modes=[i,j,k], ratio_bounds=list(map(float, bounds)),
                                overlaps=not (bounds[1] < target_box[0] or bounds[0] > target_box[1])))
    return comparisons


def flight(words, target_box):
    panels = {}
    for name in ("balanced", "wound"):
        # Integrate the electric work from each actual oriented endpoint comparison.
        v = [F(0)]
        for j, crossing in enumerate(words[name]["crossings"]):
            forward, backward = crossing["forward"], crossing["backward"]
            assert forward["owners"] == backward["owners"][::-1] == words["path"][j:j+2]
            assert forward["amplitude_halves"] == backward["amplitude_halves"] == 2
            f, g = map(F, forward["outward_thirds"])
            assert g-f == 3 and list(map(F, backward["outward_thirds"])) == [-g, -f]
            v.append(v[-1] + (g*g-f*f)/36)
        n = len(v)
        assert n == 6
        diagonal = [u + (F(1,2) if i in (0,n-1) else 1) for i,u in enumerate(v)]
        levels = certified_modes(diagonal)
        if name == "balanced":
            assert all(u == 0 for u in v)
            for j, (lo, hi) in enumerate(levels):
                assert float(lo) < 1-cos(j*pi/n) < float(hi)
        # The ratios are forecasts of the finite release. No timed detections are generated here.
        tests = all_triples(levels, target_box)
        panels[name] = dict(path_offsets=words["path"], relative_electric_work=list(map(float,v)),
                            line_intervals=[list(map(float,x)) for x in levels], triples=tests,
                            largest_upper_bound=max(t["ratio_bounds"][1] for t in tests),
                            compatible=sum(t["overlaps"] for t in tests))
    return panels


def lowest_ring_lines():
    # The parked ten-owner ring reads V(10w+r) from the charge's recorded winding and holder.
    def potential(i):
        w, r = divmod(i, 10)
        return F(10*w*w + 2*w*r + r, 2)

    result = {}
    for name, gamma in (("printed_c4", F(1,2)), ("double_electric_gain", F(1))):
        size = 25
        diag = [gamma*potential(i) for i in range(-size,size+1)]
        lower = diag.copy()
        # Splitting each cut bond costs at most 1/2 on each of its two ends.
        lower[0] -= F(1,2)
        lower[-1] -= F(1,2)
        levels = certified_modes(diag, lower, count=3)
        # V is even and nondecreasing in |i|. Exterior diagonal minus a row-sum bound.
        assert gamma*potential(size+1) - F(3,2) > levels[-1][1]
        result[name] = dict(three_lowest_line_intervals=[list(map(float,x)) for x in levels],
                            ratio_bounds=list(map(float,span_box(levels))))
    return result


def replay_face(face, collider):
    run = subprocess.run(["node", str(HERE/"three_receivers.mjs"), str(collider)],
                         input=json.dumps(face), capture_output=True, text=True)
    if run.returncode:
        raise RuntimeError(run.stderr)
    return json.loads(run.stdout)


def intact_pair(balance_research, site_collider, target):
    relative = STUDY.parent / "archived_charge_balance"
    folder = balance_research / relative
    subprocess.run(["git","-C",str(balance_research),"diff","--quiet",BALANCE_PR,"--",str(relative)], check=True)
    wiring = folder.parent.parent / "row_30/collective-wiring.json"
    balance = subprocess.check_output(["node", str(folder/"two-arm-balance.mjs"), str(site_collider),
                                       str(wiring), "--verify", str(folder/"two-arm-balance.json")])
    generated = subprocess.check_output(["node",str(folder/"pair/pair_words.mjs"),str(balance_research),str(site_collider)])
    receipt = json.loads(generated)
    assert receipt == json.loads((folder/"pair/words.json").read_bytes()) and receipt["manifest_sha256"] == MANIFEST
    # Each local balance reads its two stocks, signed swap column, and oriented field.
    rows = receipt["words"]
    labels = [r["word"]["stocks"] for r in rows]
    assert len(rows) == 6 and len({tuple(w) for w in labels}) == 6
    h = sp.zeros(6)
    for i, row in enumerate(rows):
        assert sorted(labels[i]) == [0,4,5]
        h[i,i] = sum(sp.Rational(f)**2 for f in row["word"]["field"])/36
        for service in row["services"]:
            assert service["swap"]["signed_halves"] == service["quiet"]["signed_halves"] == 2
            # With two unlike singles and one vacancy, unequal loads mean the contact contains the vacancy.
            h[i,i] += 8*int(0 in service["quiet"]["after"]) + sp.Rational(1,2)
            h[labels.index(service["next"]),i] -= sp.Rational(1,2)
    assert h == h.T
    roots = h.charpoly().as_poly().intervals(eps=sp.Rational(1,10**12))
    assert len(roots) == 6 and all(multiplicity == 1 for _,multiplicity in roots)
    levels = [tuple(map(F, interval)) for interval,_ in roots]
    numerical = np.linalg.eigvalsh(np.array(h,dtype=float))
    assert np.allclose(numerical,[float((lo+hi)/2) for lo,hi in levels],rtol=0,atol=1e-11)
    tests = all_triples(levels,target)
    return dict(research_revision=BALANCE_PR, two_arm_field_and_charge_replay=json.loads(balance),
                archived_detectors=json.loads(subprocess.check_output(
                    ["python3",str(folder/"archive_pan/read.py"),"--law-dir",str(balance_research/STUDY.parents[2])])),
                pair_owners=receipt["owners"], pair_words_sha256=digest(folder/"pair/words.json"),
                line_intervals=[list(map(float,x)) for x in levels], triples=tests,
                compatible=sum(t["overlaps"] for t in tests))


def report(observations, collider, site_collider, research, balance_research):
    face = read_face(observations)
    fresh = replay_face(face, collider)
    public = replay_face(face, site_collider)
    assert public["collider_revision"] == "dd5ee41355634869899bac67bb2fef242e67c3cf"
    for key in ("panels", "turn_panels", "unselected_receiver_charge_thirds_branch_counts", "electric_reader_sha256"):
        assert fresh[key] == public[key]
    study = research / STUDY
    subprocess.run(["git", "-C", str(research), "diff", "--quiet", PR, "--", str(STUDY)], check=True)
    for script in ("native.mjs", "identity_scale/reader.mjs", "free_scale/words.mjs"):
        subprocess.run(["node", str(study/script), "--collider", str(collider), "--verify"], check=True)
    word_file = study / "free_scale/words.json"
    assert digest(word_file) == WORDS
    words = json.loads(word_file.read_bytes())
    assert words["manifest_sha256"] == MANIFEST and words["wasm_sha256"] == fresh["wasm_sha256"]
    target = span_box([(m-e,m+e) for m,e in zip(MASSES,ERRORS,strict=True)])
    # A planted spectrum with both the unit and zero changed must pass the same comparison.
    shifted = [23+7*m for m in MASSES]
    assert target[0] < span(shifted) == span(MASSES) < target[1]
    history = subprocess.check_output(
        ["git","-C",str(collider),"show", HISTORICAL + ":docs/LSS/data/historical-lepton-readout.json"]
    )
    raw = json.loads(history)["register"]
    assert raw["theta"] == "2/9"
    historical = sorted(raw["Y_eigenvalues_per_tick"].values())
    formula = sorted((1+sqrt(2)*cos(2/9+2*pi*k/3))**2 for k in range(3))
    historic_ratios = [x/historical[0] for x in historical]
    assert np.allclose(historic_ratios,[x/formula[0] for x in formula],rtol=1e-11,atol=0)
    return dict(archive=face, fresh_three_receiver_replay=fresh, research_revision=PR,
                public_collider_crosscheck=dict(revision=public["collider_revision"],
                                                wasm_sha256=public["wasm_sha256"], same_readings=True),
                collider_revision=words["collider_commit"], flight_words_sha256=WORDS,
                pdg_2026_rest_energies_MeV=list(map(float,MASSES)),
                pdg_2026_quoted_errors_MeV=list(map(float,ERRORS)),
                laboratory_ratios=[float(m/MASSES[0]) for m in MASSES],
                laboratory_beat_ratio=float(span(MASSES)), laboratory_quoted_box=list(map(float,target)),
                positive_control_shifted_units=float(span(shifted)), flight=flight(words,target),
                intact_pair=intact_pair(balance_research,site_collider,target),
                confined_ring_first_three=lowest_ring_lines(), historical_collider_revision=HISTORICAL,
                historical_supplied_phase=raw["theta"], historical_ratios=historic_ratios)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--observations", required=True, type=Path, help="Electric release observations directory")
    parser.add_argument("--collider", required=True, type=Path, help="LDC checkout with the pinned kernel")
    parser.add_argument("--site-collider", required=True, type=Path, help="Published LDC at dd5ee41")
    parser.add_argument("--research", required=True, type=Path, help="OPH checkout containing PR 1323 at 943558474")
    parser.add_argument("--balance-research", required=True, type=Path, help="OPH checkout containing PR 1324 at d877413d")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    result = report(args.observations.resolve(), args.collider.resolve(), args.site_collider.resolve(),
                    args.research.resolve(), args.balance_research.resolve())
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False)+"\n")
