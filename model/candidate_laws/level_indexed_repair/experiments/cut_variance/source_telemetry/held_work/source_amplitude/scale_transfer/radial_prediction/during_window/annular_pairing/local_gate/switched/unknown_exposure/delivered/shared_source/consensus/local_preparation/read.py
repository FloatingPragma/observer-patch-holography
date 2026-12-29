"""Read the acquisition books and count actual early releases on paired sweeps."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
POLICIES = {"all": {4, 7}, "four": {4}, "seven": {7}, "none": set()}


def common_cells(pairs):
    # Vertices are the distinct local records. Every positive-support trial
    # joins its two records. A question shared by both observers is constant
    # on each connected component, and every such question is readable.
    graph = {}
    for four, root in pairs:
        a, b = (4, four), (43, root)
        graph.setdefault(a, set()).add(b)
        graph.setdefault(b, set()).add(a)
    groups = []
    unseen = set(graph)
    while unseen:
        start = unseen.pop()
        component = {start}
        work = [start]
        while work:
            for v in graph[work.pop()] & unseen:
                unseen.remove(v)
                component.add(v)
                work.append(v)
        groups.append(
            [i for i, (four, _) in enumerate(pairs) if (4, four) in component]
        )
    return sorted(groups)


def schedules(k):
    assert k >= 4
    return {
        "low": {"all": k - 3, "seven": 4, "none": 2},
        "reference": {"all": k, "none": 3},
        "high": {"all": k - 1, "four": 4},
    }


def check_trial(row, arm, policy):
    prior = bytes.fromhex(row["priorLocalWord"])
    observed = sum(w & 7 >= 3 for w in prior)
    assert row["priorCredit"] == 1910 + observed
    early = observed in POLICIES[policy]
    assert early == row["immediate"]
    balance = 1 + sum(1 if w & 7 >= 3 else -1 for w in bytes.fromhex(row["earlyAt0"]))
    assert balance == row["earlyPayable"] == int(not early)
    intact = 526 if arm == "baseline" else 527
    width = row["frame"][1] - row["frame"][0]
    assert width == len(bytes.fromhex(row["at43"])) == intact - int(not early)
    assert row["paid"] == width + 23 and row["earlyCatch"] == width - 520
    assert row["earlyCatch"] + row["lateCatch"] == 12
    home, _, ordinal, credit, _, receive_credit = row["releaseTicket"]
    assert home == 0 and ordinal > 0 and receive_credit > 0
    assert credit >= row["priorCredit"]
    if early:
        assert credit == row["priorCredit"]
    assert row["at4"] == 182 + (observed == 4)
    herald = row["herald"]
    assert [(hop[0], hop[3]) for hop in herald["hops"]] == [(43, 24), (24, 13), (13, 4)]
    assert all(hop[-1] == 1 + early for hop in herald["hops"])
    assert herald["sourcesAt4"] == [13] * (1 + early) + [15]
    assert len(bytes.fromhex(herald["at4"])) == 2 + early
    control = row["interruptedHerald"]
    if observed == 4 and policy == "all":
        assert control["sourcesAt4"] == [15] and [h[-1] for h in control["hops"]] == [
            2,
            0,
            0,
        ]
    else:
        assert control is None
    return observed


def summarize(rows, cells, policies):
    early = Counter()
    all_settings = Counter()
    pairs = []
    for policy, count in policies.items():
        for mask in range(16):
            r = rows[mask, policy]
            all_settings[mask] += count
            pairs.extend([tuple(r["prefixClasses"])] * count)
            # Positive receipt code at 4, beyond its first assay endpoint.
            if len(r["herald"]["sourcesAt4"]) == 3:
                early[mask] += count
    assert len(set(all_settings.values())) == 1
    assert set(early) == set(range(16))
    early_cells = [sum(early[m] for m in block) for block in cells]
    total = all_settings.total()
    return {
        "wholeSweeps": sum(policies.values()),
        "totalOpenings": total,
        "earlyDeparturesAt0": early.total(),
        "deferredDeparturesAt0": total - early.total(),
        "rareAmongAll": str(Fraction(sum(all_settings[n] for n in cells[0]), total)),
        "rareAmongEarly": str(Fraction(early_cells[0], early.total())),
        "earlyCommonClassCounts": early_cells,
        "unconditionalCommonClassCountsBeforeHerald": sorted(
            map(len, common_cells(pairs))
        ),
    }


def run():
    books = json.loads(gzip.decompress((HERE / "gate-books.json.gz").read_bytes()))
    prior_classes = json.loads((HERE.parent / "prefixes.json").read_text())
    result = {}
    assert len(books) == 128
    for arm in ("baseline", "annulus"):
        rows = {(m, p): books[f"{arm}/{m}/{p}"] for m in range(16) for p in POLICIES}
        reference = [rows[m, "all"]["prefixClasses"] for m in range(16)]
        cells = common_cells(reference)
        assert cells == sorted(prior_classes[arm]["commonClasses"])
        assert cells[0] == [0, 1, 4, 5]
        rates = {}
        for p in POLICIES:
            fires = Counter()
            for m in range(16):
                row = rows[m, p]
                prior = check_trial(row, arm, p)
                assert (m in cells[0]) == (prior == 4)
                fires[prior] += int(row["immediate"])
                twin = rows[m, "all" if row["immediate"] else "none"]
                assert all(
                    row[key] == twin[key] for key in row if key != "interruptedHerald"
                )
                assert row["prefixClasses"][0] == reference[m][0]
                assert (row["prefixClasses"][1] == reference[m][1]) == row["immediate"]
            rates[p] = [fires[4], fires[7]]
        sample = {}
        # k=4 is the smallest matching program. Other k use exact copies
        # of the same 128 elementary records, without RNG or asymptotic fit.
        for k in (4, 5, 10, 31):
            for name, policies in schedules(k).items():
                s = summarize(rows, cells, policies)
                assert s["wholeSweeps"] == k + 3 and s["totalOpenings"] == 16 * (k + 3)
                assert (
                    s["earlyDeparturesAt0"] == 16 * k
                    and s["deferredDeparturesAt0"] == 48
                )
                x = Fraction(1, 4) + {"low": -1, "reference": 0, "high": 1}[
                    name
                ] * Fraction(3, 4 * k)
                assert s["rareAmongEarly"] == str(x) and s["rareAmongAll"] == "1/4"
                if k == 4:
                    sample[name] = s
        result[arm] = {
            "earlyRareAndOrdinaryByLocalGate": rates,
            "originalSharedCellsOnEarlyReleases": cells,
            "matchedSevenSweepExample": sample,
        }
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    result = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    output = HERE / "readings.json"
    if args.record:
        output.write_text(result)
    assert output.read_text() == result
    print("Verified source timing, 4/43 agreement and exact matched exposure counts.")
