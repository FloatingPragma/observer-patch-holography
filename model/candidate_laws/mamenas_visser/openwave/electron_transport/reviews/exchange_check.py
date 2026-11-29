"""Independent review of the whole-register exchange and its entanglement implication."""

import gzip
import json
from math import log, sqrt
from pathlib import Path
import sys


def interval(k, n):
    eps = sqrt(log(2 * 2048 / 0.01) / (2 * n))
    return max(0, k / n - eps), min(1, k / n + eps)


def count(panel, start):
    enroll, steps, ends = panel
    n = start
    for arrived in enroll:
        assert 0 <= arrived <= n
        n = arrived
    branch = {"": n}
    for depth in range(3):
        nxt = {}
        for word, offered in branch.items():
            clicks = steps[word]
            assert len(clicks) == 8 and sum(clicks) == offered
            nxt[word + "0"] = clicks[0] + clicks[4]
            nxt[word + "1"] = clicks[2] + clicks[6]
        branch = nxt
    assert all(len(ends[w]) == 2 and sum(ends[w]) == v for w, v in branch.items())
    return sum(ends[w][1] for w in branch), sum(branch.values())


def check(path):
    data = json.loads(gzip.decompress((path / "route_counts.json.gz").read_bytes()))
    total = {}
    neg_bounds = []
    clock_tests = 0
    visibility_cases = 0
    max_which = 0.0
    for name, s in data["sources"].items():
        for station in (0, 1):
            one = {}
            for mode, setup in s["tests"].items():
                samples = setup["panels"][station]
                for direction, motion in samples["motion"].items():
                    k, n = count(motion["transported"], setup["start"])
                    pair = total.setdefault(mode, [0, 0])
                    pair[0] += k
                    pair[1] += n
                    lo, hi = interval(k, n)
                    if mode == "same_filled":
                        assert lo > 0.5
                        neg_bounds.append((2 * lo - 1) / 3)
                    elif mode == "separate_filled":
                        assert lo <= 1 / 3 <= hi
                    elif mode in ("independent_zero", "symmetric_matched"):
                        assert k == 0
                    count(motion["fixed"], setup["start"])
                if mode in ("same_filled", "separate_filled", "symmetric_matched"):
                    one[mode] = {
                        k: interval(bits[0], sum(bits))
                        for k, (_gate, bits) in samples["clocks"].items()
                    }
            for prop in one["same_filled"]:
                intervals = [g[prop] for g in one.values()]
                assert max(i[0] for i in intervals) <= min(i[1] for i in intervals)
                clock_tests += 1
            aux = s["auxiliary"][station]
            for name, (gates, offered, hits) in aux["ramsey"].items():
                pointer, phase, quad = name.split("/")
                assert offered == sum(hits) and offered <= gates[-1]
                visibility = (hits[0] - hits[1]) / offered
                target = (
                    (-1) ** int(phase)
                    if pointer == "matched_control" and quad == "X"
                    else 0
                )
                assert abs(visibility - target) <= sqrt(
                    2 * log(2 * 2048 / 0.01) / offered
                )
                if pointer == "which":
                    max_which = max(max_which, abs(visibility))
                visibility_cases += 1
            for sweep, v in aux["holes"].items():
                k, n = count(v["transported"], 2**34)
                assert k == 0 and n > 0
                pair = total.setdefault("holes", [0, 0])
                pair[0] += k
                pair[1] += n
    assert len(data["sources"]) == 22 and clock_tests == 176 and len(neg_bounds) == 88
    return {
        "negative_and_total": total,
        "one_body_clock_overlaps": clock_tests,
        "ramsey_pointer_comparisons": visibility_cases,
        "max_orthogonally_recorded_visibility": max_which,
        "worst_simultaneous_negativity_lower": min(neg_bounds),
    }


if __name__ == "__main__":
    study = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).resolve().parents[2] / "row_07/charged_exchange"
    )
    print(json.dumps(check(study), indent=2))
