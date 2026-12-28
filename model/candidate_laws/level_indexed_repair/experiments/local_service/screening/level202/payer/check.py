"""Certify minimum source funding from only two classes of receipts in observer 0's book."""

import gzip
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from forecast import calibration, GATES, Field

shared = runpy.run_path(str(HERE.parent / "mixture/check.py"))
Score, bounds = shared["Score"], shared["bounds"]


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def split_doors(edges):
    n = len(edges)
    assert edges[0] == [3, 5, 7] and all(
        edges[u].count(0) == int(u in (3, 5, 7)) for u in range(n)
    )

    def target(u, v):
        if v == 5:
            return n
        if v == 0:
            return 0 if u == 3 else 5
        return v

    return [[target(u, v) for v in row] for u, row in enumerate(edges)]


def local_counts(phase, priority, edges):
    # The inference below uses only these two counts in 0's received words.
    # The other books independently certify their matching issue tickets.
    books = phase["gateNeighbourBooks"]
    raw = bytes.fromhex(books["0"])
    assert not any(w % 8 < 3 or w % 8 >= 6 for w in raw)
    names = [priority[0][w % 8 - 3] for w in raw]
    assert set(names) <= set((3, 7)) and sum(phase["counts"][5][:3]) == 0
    answer = [names.count(s) for s in (3, 7)]
    for s, n in zip((3, 7), answer):
        side = edges[s].index(0)
        sent = [w // 8 for w in bytes.fromhex(books[str(s)]) if w % 8 == side]
        taken = [w // 8 for w, v in zip(raw, names) if v == s]
        assert len(sent) == n and sent == taken
    return answer


def check():
    ids, edges, _, _, w, beta, _ = calibration()
    # The two boundary markers map computational columns to observed door
    # receipts. Real gates 0 and 5 never forward. Zero the barrier at both.
    marked = split_doors(edges)
    barrier = w.copy()
    for h in GATES:
        barrier[h] = 0
    extended = [*barrier, 0]
    eligible = set(range(len(ids))) - set(GATES)
    assert (
        min(3 * barrier[u] - sum(extended[v] for v in marked[u]) for u in eligible)
        >= beta
    )
    archive = read(HERE / "ports.json.gz")
    columns = archive["columns"]
    base = read(HERE.parent / "books.json.gz")
    mixture = read(HERE.parent / "mixture/mixture.json.gz")

    def score(weights):
        return Score(
            weights,
            columns,
            archive["scale"],
            marked,
            barrier,
            beta,
            base["openingHand"],
        )

    h, k = score((1, 0)), score((0, 1))
    both = score((1, 1))
    ordinary = Field(0, GATES)
    assert all(
        both.lo(i) * ordinary.scale <= (ordinary.middle[i] + ordinary.error[i]) * both.d
        and both.hi(i) * ordinary.scale
        >= (ordinary.middle[i] - ordinary.error[i]) * both.d
        for i in eligible
    )
    # The slope bounds are rational, rounded upwards from the independently
    # solved runner-up ratios. Prove the rankings over all working donors.
    cases = []
    for col, other, best, next_site, slope in (
        (h, k, 3, 10, F(1791723, 100000)),
        (k, h, 7, 16, F(1779431, 100000)),
    ):
        assert all(col.lo(i) > 0 and other.lo(i) > 0 for i in eligible)

        def lo_ratio(i):
            return F(col.lo(i) * other.d, other.hi(i) * col.d)

        def hi_ratio(i):
            return F(col.hi(i) * other.d, other.lo(i) * col.d)

        assert lo_ratio(best) > hi_ratio(next_site)
        assert lo_ratio(next_site) > max(
            hi_ratio(i) for i in eligible - {best, next_site}
        )
        assert hi_ratio(next_site) <= slope
        weights = (F(1), -slope) if best == 3 else (-slope, F(1))
        cases.append((best, next_site, weights, score(weights)))
    panels = {}
    for t in base["trials"]:
        if len(t["release"]) == 2:
            counts = local_counts(t["phases"][0], base["priority"], edges)
            name = "sole" + str(t["source"]) if t["dose"] else "blank"
            assert panels.setdefault(name, counts) == counts
    for t in mixture["trials"]:
        counts = local_counts(t, base["priority"], edges)
        assert panels.setdefault("mixture", counts) == counts
    assert panels == dict(
        sole3=[9279, 266], sole7=[267, 9263], blank=[0, 0], mixture=[303, 9242]
    )
    results = []
    for name, counts in panels.items():
        amounts = [
            bounds(s, weights, counts, {best}, eligible)
            for best, _, weights, s in cases
        ]
        results.append(
            dict(
                preparation=name,
                payerCounts=counts,
                gateClosingCredit=base["openingGateCredits"][0] + sum(counts),
                bounds=amounts,
            )
        )
    expected = {
        "sole3": [(15811, 16109), (0, 0)],
        "sole7": [(0, 0), (15737, 16069)],
        "mixture": [(0, 0), (13331, 13663)],
        "blank": [(0, 0), (0, 0)],
    }
    assert {
        r["preparation"]: [
            (b["minimumWithAnyHands"], b["minimumWithCalibratedHands"])
            for b in r["bounds"]
        ]
        for r in results
    } == expected
    return dict(
        unit="Units of admitted work; one admission may supply many units.",
        eligibleFundingSites=len(eligible),
        receiver=0,
        waiting=[0, 5],
        payerOrder=[3, 7],
        slopes=[
            dict(peak=b, runnerUp=r, weights=list(map(str, wt)))
            for b, r, wt, _ in cases
        ],
        exposures=results,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    r = check()
    raw = json.dumps(r, indent=2) + "\n"
    p = HERE / "readings.json"
    if args.record:
        p.write_text(raw)
    assert raw == p.read_text()
    for a in r["exposures"]:
        print(
            a["preparation"],
            [
                (x["minimumWithAnyHands"], x["minimumWithCalibratedHands"])
                for x in a["bounds"]
            ],
        )
