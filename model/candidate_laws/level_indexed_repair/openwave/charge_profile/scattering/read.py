"""Blindly score the signed target and outward-pulse windows, then compare preparations."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
METER = runpy.run_path(str(HERE.parent / "nested/verify.py"))
tickets, inventory, signed = (METER[k] for k in ("tickets", "inventory", "signed"))
OPTICS = HERE.parents[2] / "experiments/particle_identification/photon/resonance"
CAL = runpy.run_path(str(OPTICS / "read.py"))
CUTS = (1, 10, 99, 101, 125, 130, 210, 250, 350, 399, 401)


def received(books, u, priority):
    return [priority[u][b-3] for b in bytes.fromhex(books.get(str(u), "")) if b >= 3]


def target_assay(raw, doors, priority, q, offset):
    _, paid = tickets(raw, doors, priority)
    assert list(paid) == [8]
    turns = paid[8]
    # Two grants, then pay until refusal, always retaining one resident.
    h, door = len(turns)-1, turns[0]
    assert 0 <= h <= 7
    return {"holding": h, "readyPayee": doors[8][door],
            "ternary": signed(q[8]*h + offset[8][door])}


def threshold_bit(raw, doors, priority):
    edges, _ = tickets(raw, doors, priority)
    assert edges == Counter((s, n, 0) for s in (5, 11) for n in doors[s])
    pair = tuple(received(raw, 0, priority))
    assert pair in ((5, 11), (11, 5))
    return pair == (5, 11)


def bracket(reports, center, error, doors, priority):
    bounds = [0, None]
    assert set(map(int, reports)) == set(CUTS)
    for c in CUTS:
        yes = threshold_bit(reports[str(c)], doors, priority)
        assert CAL["threshold"](center, error, Fraction(c, 100)) == yes
        if yes:
            assert bounds[1] is None
            bounds[0] = c
        elif bounds[1] is None:
            bounds[1] = c
    assert bounds[1] is not None
    return bounds


def score(row, doors, priority, q, offset, kind, reference):
    edges, paid = tickets(row["science"], doors, priority)
    source = received(row["science"], 8, priority)
    assert source == [25]*{"buffered":4, "return":3, "burst6":6, "burst3":3}[kind]
    assert {doors[8][d] for d in paid[8]} == {5, 25, 7} and len(paid[8]) == 3
    assert edges[25,8,0] == len(source) and edges[8,5,0] == 1
    tape = received(row["science"], 5, priority)
    assert Counter(tape) == {0: 1, 8: 1, 16: 12}
    beam, ref = 1 + tape.index(8), 1 + tape.index(0)
    assert received(row["science"], 0, priority) == ([5] if reference == "ack" else [])
    if reference == "ack":
        assert ref == beam+1
        word = bytes.fromhex(row["science"]["5"])
        # In the acknowledging arm, the local debit to 0 occurs between
        # the two named arrivals. No other party can complete this comparison.
        received_target = 3+priority[5].index(8)
        received_reference = 3+priority[5].index(0)
        start = word.index(received_target)
        assert word[start:start+3] == bytes([received_target, doors[5].index(0), received_reference])
    # The native assay at the selected pre-issue cut must independently pay
    # through this very port. Check that input was admitted before emission.
    measured = target_assay(row["emission"], doors, priority, q, offset)
    assert measured["readyPayee"] == 5 and measured["holding"] >= 2
    words8 = bytes.fromhex(row["science"]["8"])
    if kind in ("burst6", "burst3"):
        assert all(x >= 3 for x in words8[:len(source)])
        assert all(x < 3 for x in words8[len(source):])
    # Predictions use 2603's separately paid phase calibration at four dwells.
    re, _, band = CAL["moment"](4, abs(ref-beam))
    powers = {}
    for gate, (center, error) in {"dark": (0, 0), "reference": (1, 0),
                                  "target": (1, 0), "both": (2+2*re, 2*band)}.items():
        powers[gate] = bracket(row["power"][gate], center, error, doors, priority)
    assert not threshold_bit(row["erased250"], doors, priority)
    dark, a, b, both = (powers[g] for g in ("dark", "reference", "target", "both"))
    interaction = [both[0] + dark[0] - a[1] - b[1], both[1] + dark[1] - a[0] - b[0]]
    return {"incidentCreditsAt8": len(source), "payeesFrom8": [doors[8][d] for d in paid[8]],
            "signalCreditAt5": beam, "referenceCreditAt5": ref, "closingCreditAt5": len(tape),
            "reportCreditsAt0": ([2,3] if reference == "ack" else [1,2]),
            "powersInHundredths": powers, "interactionInHundredths": interaction,
            "atEmission": measured, "after": target_assay(row["after"], doors, priority, q, offset)}


def blind_resident(own_window, roster, sign_at_credit):
    """Input is solely observer 5's new words and an earlier calibration."""
    payers = [roster[b-3] for b in bytes.fromhex(own_window) if b >= 3]
    assert len(payers) == 14 and payers.count(8) == 1
    return sign_at_credit[payers.index(8)+1]



def evaluate(data):
    doors, priority = data["doors"], data["priority"]
    _, q, offset = inventory(doors)
    assert doors[8] == [5,25,7] and (q[8],offset[8]) == (1,[0,1,2])
    cases = {}
    for label, preparation in data["cases"].items():
        before = target_assay(preparation["before"], doors, priority, q, offset)
        arms = {}
        for key, trial in preparation["trials"].items():
            kind, reference = key.split("/")
            arm = score(trial, doors, priority, q, offset, kind, reference)
            arms[key] = arm
            if kind in ("return", "burst3"):
                assert arm["after"] == before
            elif kind == "burst6":
                assert arm["after"]["holding"] == before["holding"]+3
                assert arm["after"]["ternary"] == before["ternary"]
                assert arm["after"]["readyPayee"] == before["readyPayee"]
            else:
                assert arm["after"]["readyPayee"] == before["readyPayee"]
                assert arm["after"]["ternary"] == signed(before["ternary"]+1)
                assert arm["after"]["holding"] == before["holding"]+1
            if kind.startswith("burst"):
                assert arm["atEmission"]["ternary"] == before["ternary"]
            if kind == "return":
                assert arm["atEmission"]["ternary"] == -1
        cases[label] = {"before": before, "arms": arms}
        # Unseal the opening after both the inventory and detector are scored.
        n = int(label)
        contacts, _ = tickets(preparation["opening"], doors, priority)
        assert not received(preparation["opening"], 0, priority)
        assert contacts == Counter((8,s,0) for s in [25,7][:max(0,n-1)])
    assert [cases[str(n)]["before"]["ternary"] for n in range(4)] == [1, -1, 0, 1]
    for n in range(4):
        case = cases[str(n)]
        for ref in ("1", "10", "ack"):
            b = case["arms"]["buffered/"+ref]
            for kind in (("burst6","return","burst3") if n else ("burst6",)):
                r = case["arms"][kind+"/"+ref]
                assert all(r[k] == b[k] for k in ("payeesFrom8","signalCreditAt5",
                           "referenceCreditAt5","closingCreditAt5","powersInHundredths"))
            # A fresh meter limited to received payments at 5 obtains the same
            # full science words at every opposite-sign, same-door comparison.
            if n == 1:
                for kind in ("buffered", "burst6"):
                    p = data["cases"]["0"]["trials"][kind+"/"+ref]
                    s = data["cases"]["1"]["trials"][kind+"/"+ref]
                    assert all(p[k] == s[k] for k in ("science","power","erased250"))
            if ref == "ack":
                assert b["powersInHundredths"]["both"][0] >= 350
    for ref, signs in (("1",(1,1,1,-1)), ("10",(-1,-1,1,-1)), ("ack",(1,1,1,1))):
        for n, sg in enumerate(signs):
            low, high = cases[str(n)]["arms"]["buffered/"+ref]["interactionInHundredths"]
            assert (low > 0) if sg == 1 else (high < 0)
    # Strongest separating classes: opposite emission signs, fixed target
    # with fully restored holdings; and equal emission signs on the six bursts.
    for kind, i in (("burst3", "1"), ("burst6", "0")):
        def bounds(n, ref):
            return cases[n]["arms"][kind+"/"+ref]["interactionInHundredths"]
        a, b = bounds(i,"1")[0], bounds("3","1")[1]
        c, d = bounds(i,"10")[1], bounds("3","10")[1]
        assert a > 0 > max(b,c,d)
        assert a*d - b*c == -25728  # upper bound in squared hundredths
    # Learn the dictionary once at the first reference setting. The held
    # detector has no dose, target book, initial clock, or simulated state.
    calibrated = {c["arms"]["burst3/1"]["signalCreditAt5"]: c["before"]["ternary"]
                  for c in cases.values() if "burst3/1" in c["arms"]}
    assert calibrated == {7:1, 11:0, 14:-1}
    for n in ("1", "2", "3"):
        raw = data["cases"][n]
        held = raw["consecutive"]
        first = raw["trials"]["burst3/1"]["science"]
        both = {s: first.get(s,"")+held["science"].get(s,"")
                for s in first.keys() | held["science"].keys()}
        assert both == held["twoTrains"]
        tickets(held["science"], doors, priority)
        assert received(held["science"], 8, priority) == [25]*3
        assert received(both,5,priority).count(8) == 2
        assert len(received(both,5,priority)) == 28
        inferred = blind_resident(held["science"]["5"], priority[5], calibrated)
        # Unseal the actual assays and the independently paid full second sweep.
        after = target_assay(held["after"], doors, priority, q, offset)
        at_emission = target_assay(held["atEmission"], doors, priority, q, offset)
        assert inferred == at_emission["ternary"] == after["ternary"]
        assert after == cases[n]["before"] and at_emission["readyPayee"] == 5
        later = received(held["science"],5,priority)
        assert later.index(0)+1 == cases[n]["arms"]["burst3/10"]["referenceCreditAt5"]
        cases[n]["consecutive"] = {"openingCreditAt5":14, "closingCreditAt5":28,
                                  "signalCreditAt5":15+later.index(8),
                                  "referenceCreditAt5":15+later.index(0), "inferredSign":inferred,
                                  "atEmission":at_emission, "after":after}
    return cases


def check():
    source = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    readings = evaluate(source["ordinary"])
    assert readings == evaluate(source["reversed"])
    exposures = 2*sum(len(case["arms"]) for case in readings.values())
    return {"units": "Power and four-shutter contrasts use hundredths of isolated-pulse power.",
            "cases": readings, "priorities": 2, "scienceExposures": exposures,
            "terminalReports": exposures*(4*len(CUTS)+1), "additionalHeldTrains":6}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    readings = check()
    text = json.dumps(readings, indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if sys.argv[1:] == ["--record"]:
        path.write_text(text)
    assert path.read_text() == text
    print("84 scattering exposures; 3,780 paid reports. Opposite signs coincide, equal signs separate.")
    print("Every resident target returns its signed assay. A blind second train identifies the three resident signs at credits 21, 25 or 28, twice.")
