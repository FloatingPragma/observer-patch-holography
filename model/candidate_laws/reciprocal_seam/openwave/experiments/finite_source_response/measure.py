"""Exact finite preparation contrasts from guard and exterior observer histories."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import fsum, log
from pathlib import Path

from ..shared_source_closure import guard_arms, outside_bit

HERE = Path(__file__).resolve().parent
SHARED = outside_bit.HERE
SCALE = 1056
PANEL = [Q(i, 4) for i in (-4, -2, -1, 0, 1, 2, 4)] + [Q(1, 5)]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def histogram(records, mode):
    """Ordinary counts and signed increments in units of one branch."""
    mass, shift = Counter(), Counter()
    for h, _, _, q, _, sign, p, _ in records:
        require(p == Q(1, 8), "Branch weights changed")
        messages = {"inside": [()], "charge": [q], "coin": [0, 1]}[mode]
        for msg in messages:
            mass[h, msg] += 1
            shift[h, msg] += sign
    require(sum(mass.values()) == SCALE * (2 if mode == "coin" else 1)
            and sum(shift.values()) == 0, "Normalization failed")
    if mode == "charge":
        require(max(mass.values()) == 1, "Unequal or duplicate exterior completions")
    return Counter((d, shift[h]) for h, d in mass.items())


def response(groups, t):
    """Sign by exact integer powers. Natural-log readings for display only."""
    require(-1 <= t <= 1, "Negative preparation probability outside the test domain")
    a, b = t.numerator, t.denominator
    total = sum(d*n for (d, _), n in groups.items())
    top = bottom = 1
    correction, score = [], []
    for (d, sign), n in groups.items():
        if not sign:
            continue
        ref, count = d*b, d*b + a*sign
        require(count >= 0, "Negative probability")
        top *= ref ** (ref*n)
        # At zero count the term x log(x) vanishes.
        if count:
            bottom *= count ** (count*n)
            correction.append(count*n*log(count/ref))
        score.append(-sign*a*n*log(d))
    delta = (fsum(score) - fsum(correction))/(total*b)
    return dict(sign=int(top > bottom)-int(top < bottom),
                delta_nats=f"{delta:.12f}", relative_entropy=f"{fsum(correction)/(total*b):.12f}")


def comparison(records):
    groups = {name: histogram(records, name) for name in ("inside", "charge", "coin")}
    require(groups["coin"] == Counter({k: 2*v for k, v in groups["inside"].items()}),
            "An unrelated message affected interior multiplicities")
    require(groups["inside"] == {(1, 0): 208, (2, 0): 384, (1, 1): 32,
                                 (1, -1): 16, (2, -1): 16}, "Recheck finite sign proof")
    panel = {}
    for t in sorted(PANEL):
        result = {k: response(g, t) for k, g in groups.items()}
        require(result.pop("coin") == result["inside"], "Unrelated bit changed response")
        error = sum(n*(d+t*s) for (d, s), n in groups["inside"].items() if d == 2)/(2*SCALE)
        require(error == Q(25, 66) - t/132, "Frozen decoder failed")
        panel[str(t)] = dict(error=str(error), score_nats=f"{float(t)*log(2)/66:.12f}", **result)
    lo, hi = Q(1, 5), Q(1)
    for _ in range(10):
        mid = (lo + hi)/2
        if response(groups["inside"], mid)["sign"] > 0:
            lo = mid
        else:
            hi = mid
    require(response(groups["inside"], lo)["sign"] == 1 and
            response(groups["inside"], hi)["sign"] == -1, "Missing strict bracket")
    return dict(histograms={k: [dict(d=d, shift=s, histories=n) for (d, s), n in sorted(g.items())]
                            for k, g in groups.items()}, panel=panel,
                zero_bracket=[str(lo), str(hi)])


def replay(archive):
    def read(path):
        return json.loads((SHARED / path).read_bytes())

    aperture = read("native-balls.json")
    arms = guard_arms.read(read("../modular_shell_response/result.json")["modular"],
                           read("../../row_26/rim_capacity/receipt.json"))
    require(arms == read("comparisons.json")["paired_guard_preparation"], "Guard controls changed")
    cuts = {}
    for cut in (3000, 7904):
        name = f"level202-r{cut}"
        digest = sha256((archive / name / "manifest.json").read_bytes()).hexdigest()
        require(digest == aperture["manifests"][name], "Different release")
        sample = outside_bit.acquire(archive, cut, aperture, arms)
        require(sample.exterior_owner == 1597173349 and aperture["chosen_home"] == 1597173365,
                "Changed observer pair")
        cuts[cut] = comparison(sample.records)
    require(cuts[3000] == cuts[7904], "Release cuts disagree")
    return dict(manifests=aperture["manifests"], home=aperture["chosen_home"],
                exterior=sample.exterior_owner, **cuts[3000])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=outside_bit.sphere.DEFAULT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = HERE / "readings.json"
    body = json.dumps(replay(args.archive), indent=2) + "\n"
    if args.write:
        path.write_text(body)
    require(path.read_text() == body, "Finite contrasts changed")
    print("Both cuts agree on exact entropy signs and controls.")
