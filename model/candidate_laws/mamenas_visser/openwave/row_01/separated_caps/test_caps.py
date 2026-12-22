"""Independent checks on cell-chain orientation, word transport and exposed detector counts."""
from collections import Counter
import json
from pathlib import Path

import numpy as np
from model.executable_model import cell

from . import material

RECORD = Path(__file__).with_name("results.json")


def test_disjoint_regions_reconstruct_whole_as_an_oriented_chain():
    r = json.loads(RECORD.read_bytes())
    faces = r["oriented_faces"]
    reg = r["supports"]
    net = Counter()
    for name in ("north", "south", "belt"):
        for i, sign in reg[name]:
            net[i] += sign
    assert {i:v for i,v in net.items() if v} == dict(reg["whole"])
    nsites = {v for i,_ in reg["north"] for v in faces[i]} - {12}
    ssites = {v for i,_ in reg["south"] for v in faces[i]} - {13}
    assert nsites.isdisjoint(ssites) and len(nsites) == len(ssites) == 6
    for name in ("north", "south", "belt", "whole"):
        edges = Counter()
        for i, s in reg[name]:
            a, b, c = faces[i]
            for one, two in ((a,b),(b,c),(c,a)):
                edges[tuple(sorted((one,two)))] += s if one < two else -s
        assert not any(edges.values())


def test_simultaneous_winding_and_source_records():
    r = json.loads(RECORD.read_bytes())
    for station in r["summary"]:
        for sign_name, sign in (("positive",1),("negative",-1)):
            for run, expected in (("registered", (0,0,sign,sign)), ("launch", (sign,sign,0,2*sign)),
                                  ("without_commutator", (sign,sign,0,2*sign))):
                parts = station["winding"][f"{run}_{sign_name}"]
                for name, n in zip(("north","south","belt","whole"), expected, strict=True):
                    lo, hi = parts[name]["turns_99"]
                    assert lo <= n <= hi and hi-lo < .02
                    assert parts[name]["resolved_integer"] == n
                if run == "launch":
                    for k in ("north_open","south_open"):
                        lo, hi = parts[k]["turns_99"]
                        assert lo <= sign/2 <= hi and hi-lo < .002
        for k, bank in station["electric"].items():
            unit = k == "unit_at_0_minus_unit_at_3"
            for site, theory in zip(("0","1","8","3"), (.25,.05,-.05,-.25), strict=True):
                lo, hi = bank["potentials_99"][site]
                assert lo <= theory*unit <= hi
                assert hi-lo < (.003 if unit else 7e-7)
            lo, hi = bank["outward_1_8_99"]
            assert lo <= .1*unit <= hi and hi-lo < (.003 if unit else 2.5e-7)


def test_all_word_first_moments_match_and_joint_conservation_changes():
    words = np.arange(4096)
    bits = ((words[:, None] >> np.arange(12)) & 1).astype(float)
    # Compute the one-marker transition independently by counting half-transfers on each seam.
    old = bits.copy()
    expected = old.copy()
    seams = cell().seams
    for a, b in seams:
        expected[:,a] += (old[:,b]-old[:,a])/(2*len(seams))
        expected[:,b] += (old[:,a]-old[:,b])/(2*len(seams))
    for reset in (False, True):
        operator = material.transport(seams, reset)
        assert np.allclose(operator.T @ old, expected, atol=2e-15, rtol=0)
        single = operator[:, 1].toarray().ravel()
        if reset:
            # Five unlike edges emit 00 or 11 with probability one quarter each.
            assert abs(single[0]-1/24) < 1e-14
            assert abs(single[bits.sum(axis=1)==2].sum()-1/24) < 1e-14
        else:
            assert not np.any(single[bits.sum(axis=1)!=1])


def test_half_sensitivity_and_exactly_five_obstructed_faces_at_every_position():
    record = json.loads(RECORD.read_bytes())
    faces = record["oriented_faces"][:20]
    for port in range(12):
        for word in (1 << port, 4095 ^ (1 << port)):
            assert sum(len({(word>>k)&1 for k in f}) > 1 for f in faces) == 5
    for lab in record["labs"]:
        packet = lab["material_split"]
        counts = packet["counts_missing_bins_are_zero"]
        assert counts["two_half_strength_standards"] == [[1,1,material.SHOTS]]
        assert counts["field_cut"] == [[0,0,material.SHOTS]]
        for name, values in packet["summary"].items():
            assert sum(x[-1] for x in counts[name]) == material.SHOTS
            lo, hi = values["probability_99"]
            assert (lo > .99999998 if name.startswith("retained") else hi < .001)
            assert max(abs(v-.5) for v in values["mean_fractions"]) < .001
        for name, stock in packet["winding_visibility"].items():
            assert len(stock["unresolved_faces"]) == (0 if name=="uniform" else 5)
            for face in stock["faces"]:
                tags = {(stock["word"] >> port) & 1 for port in face["face"]}
                lo, hi = face["visibility_99"]
                assert lo <= int(len(tags)==1) <= hi and hi-lo < .001
