"""Check the exact clock-ratio certificate against signed observer records."""

from collections import Counter, defaultdict
from functools import reduce
import json
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "window.py"))
# Each pair of signed paths eliminates the two observers’ unknown relative origin.
PROOF = {
    ("source", (92,)): [(3, [((52,32),(56,21)), ((56,5),(52,1))]),
                        (6, [((52,32),(56,21)), ((56,35),(52,55))])],
    ("source", (128,)): [(2, [((52,64),(56,39)), ((56,5),(52,1))])],
    ("flight", (97,"35/6/4")): [(11, [((52,3),(56,1)), ((56,10),(52,11))])],
}


def period_sums(weights, kind):
    if kind == "word":
        return weights[56,"0004"], weights[52,"0104"]
    return weights[56,"0"]+weights[56,"4"], weights[52,"1"]+weights[52,"4"]


def fits(rows, weights, strict):
    # Latest comparable receipts suffice because each local calendar is increasing.
    # A free relative origin fits iff every lower bound is below every upper bound.
    def timestamp(counts):
        return sum(v*weights[key] for key,v in counts.items())
    low = high = None
    for (_,a),(_,b) in rows[0]:
        value = timestamp(a) - timestamp(b)
        low = value if low is None else max(low,value)
    for (_,b),(_,a) in rows[1]:
        value = timestamp(a) - timestamp(b)
        high = value if high is None else min(high,value)
    return low is None or high is None or (low < high if strict else low <= high)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cases = ([("source",l,b,p,r) for l,b,p,r in W["preparations"]()] +
             [("flight",l,b,p,r) for l,b,p,r in W["samples"]()])
    assert len(cases) == 380
    weights = {name: {tuple(k):v for k,v in entries} for name,entries in
               json.loads((HERE/"calendars.json").read_text()).items()}
    sums = Counter({(52,"0"):2, (52,"3"):13, (56,"1"):2, (56,"2"):2, (56,"4"):1, (56,"5"):14})
    used = set()
    for role,label,b,p,r in cases:
        for kind, certificates in (("work",("lower","interior","ray")), ("word",("word_half",))):
            pairs, words = W["frontier"](b,p,r,kind)
            if kind == "work" and (role,label) in PROOF:
                used.add((role,label))
                for multiple, events in PROOF[role,label]:
                    assert events[0][0][0] == events[1][1][0] == 52
                    assert events[0][1][0] == events[1][0][0] == 56
                    coeff = W["lookup_rows"](pairs,words,events)
                    g = reduce(gcd,coeff.values(),0)
                    assert g > 0
                    for k,v in coeff.items():
                        sums[k] += multiple*(v//g)
            for name in certificates:
                strict = name in ("interior","word_half")
                w = weights[name]
                assert min(w.values()) >= int(strict)
                assert fits(pairs,w,strict), (role,label,name)
    assert used == PROOF.keys()
    assert {k:v for k,v in sums.items() if v} == {
        (52,"1"):11, (52,"4"):11, (56,"0"):-24, (56,"4"):-24,
    }
    assert period_sums(weights["lower"],"work") == (11,24)
    assert period_sums(weights["interior"],"work") == (64,192)
    assert period_sums(weights["ray"],"work") == (0,1)
    assert period_sums(weights["word_half"],"word") == (60,90)
    print("Four paired causal comparisons in three independent books certify 11Q > 24P "
          "for every positive additive local operation clock with transferable weights.")
    print("All 380 books satisfy the strict additive calendar at Q/P=3 and the two boundary "
          "certificates. The exact additive range is (24/11, infinity).")
    print("All 380 also satisfy one strictly positive complete-word calendar with Q/P=3/2.")


if __name__ == "__main__":
    main()
