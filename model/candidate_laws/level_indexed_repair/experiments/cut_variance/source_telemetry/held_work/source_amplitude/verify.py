"""Compare signed boundary-current fluctuations with a separately paid task."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
WORK = HERE.parent
CUT = WORK.parents[1]
sys.path.insert(0, str(CUT.parent))
from cut_variance.source_telemetry.held_work import verify as held  # noqa: E402

INTERIOR_PATH = (4, 15, 28, 17, 6)
MASKS = (0, 4, 8, 12)


def read_boundary(sites, source):
    region = set(INTERIOR_PATH)
    assert all(b in sites[a]["near"] for a, b in zip(INTERIOR_PATH, INTERIOR_PATH[1:]))
    neighbors = {v for h in region for v in sites[h]["near"] if v not in region}
    assert neighbors <= sites.keys()
    records, _, _, sent, received, _, _ = held.incidence(sites, source)
    outward = inward = 0
    for ticket, receiver in received.items():
        payer = records[sent[ticket]][0]
        payee = records[receiver][0]
        outward += payer in region and payee not in region
        inward += payer not in region and payee in region
    return outward, inward


def weights(p):
    # At mask zero both deposits are inside. Move them independently
    # with probabilities p and 1-p, respectively, in mask order 0,4,8,12.
    q = 1 - p
    return (q * p, p * p, q * q, p * q)


def mean(values, distribution):
    return sum(v * w for v, w in zip(values, distribution, strict=True))


def mixture(p, charges, tasks):
    mirrored = [weights(p), weights(1 - p)]
    for distribution in mirrored:
        assert sum(distribution) == 1
        assert distribution[0] * distribution[3] == distribution[1] * distribution[2]
        assert mean(charges, distribution) == 1
    squared = [(q - 1) ** 2 for q in charges]
    variance = 2 * p * (1 - p)
    assert all(mean(squared, w) == variance for w in mirrored)
    return variance, sum(mean(tasks, w) for w in mirrored) / 2


def pair_statistics(records):
    n = len(records)
    q_mean = Fraction(sum(q for q, t in records), n)
    t_mean = Fraction(sum(t for q, t in records), n)
    centered = [(q - q_mean, t - t_mean) for q, t in records]
    q_var = sum(q * q for q, t in centered) / n
    t_var = sum(t * t for q, t in centered) / n
    covariance = sum(q * t for q, t in centered) / n
    sum_var = sum((q + t) ** 2 for q, t in centered) / n
    assert sum_var == q_var + t_var + 2 * covariance
    joint = Fraction(records.count((1, 1)), n)
    product = Fraction(sum(q == 1 for q, t in records) * sum(t == 1 for q, t in records), n * n)
    return dict(sourceVariance=str(q_var), taskVariance=str(t_var), covariance=str(covariance),
                sumVariance=str(sum_var), bothOne=str(joint), marginalProduct=str(product))


def replay():
    measurements = held.run()  # paid telemetry to 0, and matched task tickets
    experiment = held.load(WORK / "books.json.gz")
    output = {}
    for seed, result in measurements.items():
        directory = CUT / "nested_sources" if seed == "1501" else CUT
        original = held.load(directory / f"books-202-{seed}.json.gz")
        sites = {int(h): v for h, v in original["sites"].items()}
        grants = original["sourcePairs"]
        assert sum(v not in INTERIOR_PATH for h in INTERIOR_PATH for v in sites[h]["near"]) == 7
        arms = []
        for mask in MASKS:
            source = held.book(experiment[seed]["source"][f"{mask}/late"])
            outgoing, incoming = read_boundary(sites, source)
            admitted = [pair[bool(mask & (1 << i))] for i, pair in enumerate(grants)]
            assert len(admitted) == 4
            assert outgoing - incoming == sum(h in INTERIOR_PATH for h in admitted)
            arm = result["arms"][f"{mask}/late/ask"]
            reports = arm["reporters"]
            counts = [reports[str(h)]["sourceCount"] for h in (4, 6)]
            assert sum(counts) == outgoing - incoming
            last = arm["jointOnSecondReturn"]
            assert last["mask"] == mask
            tasks = arm["namedTasks"][1]
            assert tasks == len(arm["namedTickets"][1])
            assert result["arms"][f"{mask}/late/blank"]["namedTasks"] == [0, 0]
            arms.append(dict(mask=mask, boundaryOut=outgoing, boundaryIn=incoming,
                             sourceAnswers=counts, reportAt0=last["at0"],
                             tasksAt22=tasks))
        charges = [a["boundaryOut"] - a["boundaryIn"] for a in arms]
        assert charges == [2, 1, 1, 0]
        tasks = [a["tasksAt22"] for a in arms]
        zero, half, tenth = [mixture(p, charges, tasks) for p in
                             (Fraction(0), Fraction(1, 2), Fraction(1, 10))]
        contrast = half[1] - zero[1]
        variance_ratio = tenth[0] / half[0]
        rms_ratio = Fraction(3, 5)
        assert rms_ratio ** 2 == variance_ratio
        assert tenth[1] - zero[1] == variance_ratio * contrast
        normalized = (tenth[1] - zero[1]) / contrast if contrast else None
        output[seed] = dict(arms=arms,
                            meanTasksAtP0HalfTenth=[str(r[1]) for r in (zero, half, tenth)],
                            normalizedTaskAtTenth=str(normalized) if contrast else None,
                            normalizedRmsAtTenth=str(rms_ratio))
        pairs = list(zip(charges, tasks, strict=True))
        output[seed]["equalArmPair"] = pair_statistics(pairs)
        if seed == "1499":
            focal = output[seed]["equalArmPair"]
            assert (focal["bothOne"], focal["marginalProduct"]) == ("1/4", "1/8")
            assert (focal["sourceVariance"], focal["taskVariance"], focal["covariance"],
                    focal["sumVariance"]) == ("1/2", "3/16", "0", "11/16")
            controls = {}
            for masks, expected in [((0, 8), "1/4"), ((8, 12), "-1/4")]:
                stats = pair_statistics([pairs[MASKS.index(mask)] for mask in masks])
                assert stats["covariance"] == expected
                controls["/".join(map(str, masks))] = stats
            output[seed]["equalPairControls"] = controls
    assert [output[s]["normalizedTaskAtTenth"] for s in ("1499", "1500", "1501")] == [
        "9/25", None, None
    ]
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertion checks")
    output = replay()
    path = HERE / "readings.json"
    if args.record:
        path.write_text(json.dumps(output, indent=2) + "\n")
    assert json.loads(path.read_text()) == output
    print("Verified 12 native preparations. Normalized mean 9/25, normalized RMS 3/5.")
