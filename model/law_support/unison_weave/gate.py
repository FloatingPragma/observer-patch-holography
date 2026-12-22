"""Four-home information budget from the delivered loads, including every stop."""
import json
from math import log

import numpy as np
from scipy.optimize import brentq
from scipy.special import betaln, xlogy

from ..chime import sphere
from ..unison.round_screen import law as arc
from ..unison_dwell.read import receive
from . import law


def rows(peers):
    """C-A-B-D with central mutual first and no previous outer appointment."""
    seen = set()
    for a, (b, c, _) in enumerate(peers):
        d = peers[b][1]
        if a < b and peers[b][0] == a and peers[c][0] == a and peers[d][0] == b:
            row = (c, a, b, d)
            if len(set(row)) != 4 or seen.intersection(row):
                raise ValueError("not disjoint")
            seen.update(row)
            yield row


def outside(word):
    """First appointment, own load then partner load, before and after."""
    a, b, x, y = (int(word)//k % 3 for k in (27, 9, 3, 1))
    if a != 1 or sorted((a, b)) != sorted((x, y)):
        raise ValueError("unexpected outer comparison")
    return 0 if b == 1 else 1 if x == 1 else 2


# The pair of end observers distinguishes the seat in order C, A, B, D.
JOINT = {(2, 0): 0, (1, 0): 1, (0, 1): 2, (0, 2): 3}


def seats(info):
    panel = list(rows(info["partners"]))
    t = info["passes"]
    start = np.array(info["initial_loads"])
    w = sphere._codes(info).reshape(len(start), t, 3)
    counts = np.zeros((2, 4), dtype=int)
    for i in range(t):
        for row in panel:
            c, a, b, d = row
            if start[c] != 1 or start[d] != 1 or (start[a] == 1) == (start[b] == 1):
                continue
            # Read C and D at their first encounters in this write.
            pair = outside(w[c, i, 0]), outside(w[d, i, 0])
            seat = JOINT[pair]
            excess = int(start[a])+int(start[b])-1
            # Independently read the two central outgoing loads at slot two.
            result = w[[c, a, b, d], i, [0, 1, 1, 0]]//3 % 3
            check = [1]*4
            check[seat] = excess
            if result.tolist() != check:
                raise ValueError("endpoints and middle disagree")
            counts[excess//2, seat] += 1
        start = w[:, i, 2]//3 % 3
    return len(panel), counts


def interval(x, n):
    """Invert Jeffreys-mixture likelihood ratios, 6 streams at family level .05."""
    if not n:
        return [0., 1.]
    def boundary(p):
        return (betaln(x+.5, n-x+.5) - betaln(.5, .5)
                - xlogy(x, p) - xlogy(n-x, 1-p) - log(120.))
    return [brentq(boundary, 0., x/n) if x else 0.,
            brentq(boundary, x/n, 1.) if n > x else 1.]


def score(counts):
    c, a, b, d = map(int, counts)
    n = c+a+b+d
    if n == 0:
        return dict(n=0)
    q = (c+a)/n
    p = np.array([q, b/n, d/n])
    h = float(-xlogy(p, p).sum())
    k = q*log(2)
    def gain(law):
        return float(np.dot(counts, np.log(.25/np.asarray(law))))
    # Alternative four-seat probabilities always sum to one.
    rivals = {"equal_three_reports": gain([1/6, 1/6, 1/3, 1/3])}
    for v in (.4, .6):
        rivals[f"far_{v}"] = gain([v/2, v/2, (1-v)/2, (1-v)/2])
        rivals[f"outer_{v}"] = gain([v/2, (1-v)/2, (1-v)/2, v/2])
        rivals[f"C_given_far_{v}"] = gain([v/2, (1-v)/2, .25, .25])
    return dict(n=n, seats=[c, a, b, d], reports=[c+a, b, d], entropy=h, openness=k,
                openness_from_C_changes=2*c*log(2)/n, empirical_gap=log(4)-h-k,
                simultaneous_ranges=dict(far=interval(c+a, n), C_given_far=interval(c, c+a),
                                         D_given_near=interval(d, b+d)), log_advantage=rivals)


def panel(folders):
    detail = {}
    total = np.zeros((2, 4), dtype=int)
    for name, folder in folders:
        info, _, _, receipts = receive(folder)
        cuts, hist = seats(info)
        total += hist
        detail[name] = dict(sha=receipts[0]["active_sha256"], writes=info["passes"],
                            rows=cuts, vacancy=hist[0].tolist(), double=hist[1].tolist())
    return dict(trials=detail, result=score(total.sum(axis=0)))


def run():
    weave = json.loads((law.HERE / "manifest.json").read_bytes())
    return dict(Weave=panel((k, law.HERE / "records" / k) for k in weave),
                Arc=panel((f"L{level}-{seed}", arc.ROOT / str(seed))
                          for level, seed in arc.RUNS))


if __name__ == "__main__":
    report = run()
    (law.HERE / "gate.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    for key, value in report.items():
        print(key, value["result"])
