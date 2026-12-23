"""Optimize the early exposures when the first two stops must identify the prefix."""
from itertools import combinations, product
import json
from pathlib import Path
import sys

from flint import ctx

from .bounds import alphabet, early
from .design import DEN, STOPS, check
from .envelope import decode
from .half import UNIT, count_range, intersect, returns
from .half_replay import replay
from .obstruction import OPTIMUM, overlap_lower, realize

STAGED = (1,7) + OPTIMUM[2:]


def early_certificate():
    # Stop 1 and the suffix schedule are exactly those of the uniform theorem.
    with ctx.workprec(256):
        rates = alphabet()
        gaps = []
        for x,u,v in product(rates,repeat=3):
            cuts = [count_range(early(x,u,v,w), STAGED[1]*UNIT) for w in rates]
            for a,b in combinations(cuts,2):
                lo,hi = intersect(a,b)
                gaps.append(lo-hi)
        check(len(gaps)==81 and min(gaps)>0, "incomplete second-stop separation")

        # Both profiles are realizable, and only listener 4 sees the change at stop 2.
        targets = [decode(p)+decode(s) for p,s in [(4698,57955),(2511,58684)]]
        a,b = targets
        check([i for i in range(10) if a[i]!=b[i]] == [7], "early witness")
        p,q = (returns(t)[9] for t in targets)
        n = 6*UNIT
        ratio = overlap_lower(p,q,n)*DEN/2
        check(ratio>1, "overlap lower bound")
        return dict(units=STAGED, second_pairs=len(gaps), minimum_cut_difference=min(gaps),
                    targets=targets, choices=[realize(t) for t in targets],
                    six_unit_ranges=[count_range(z,n) for z in (p,q)],
                    testing_ratio=str(ratio), launches=15*sum(STAGED)*UNIT,
                    exchanges=15*UNIT*sum(k*n for k,n in zip(STAGED,STOPS,strict=True)))


if __name__ == "__main__":
    data = early_certificate()
    if len(sys.argv)>1:
        draws = tuple(k*UNIT for k in STAGED)
        data["replay"] = replay(Path(sys.argv[1]),designs={"staged":draws})["staged"]
    print(json.dumps(data,indent=2))
