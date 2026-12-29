"""Check the local timing information, the smallest possible capacity and the deposited source/probe transfers."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
pair = run_path(str(HERE.parent / "read.py"))
lab, read = pair["remote"], pair["read"]
ring = (26, 30, 62, 64)


def cvar(x, y):
    return sum(Q(a * b) for a, b in zip(x, y, strict=True)) / len(x) - Q(
        sum(x) * sum(y), len(x) ** 2
    )


def check():
    raw = read["load"](HERE / "books.json.gz")
    fresh = read["load"](HERE.parents[1] / "fresh-remote-books.json.gz")
    results = {}
    for seed in (1500, 1504):
        src = lab["get_source"](seed) if seed == 1500 else fresh["sources"][str(seed)]
        cold = {int(h): s for h, s in src["sites"].items()}
        (sink,) = {v for s in cold.values() for v in s["near"] if v not in cold}
        cuts = list(read["rims"](cold, sink))
        assert set(ring) <= cuts[8][0] - cuts[7][0]
        gates = {v for _, v in cuts[8][1]}
        groups = defaultdict(list)
        data = defaultdict(list)
        for m in range(16):
            prior = read["book"](src["modes"]["location"]["runs"][str(m)]["words"])
            base = read["after_source"](cold, prior)
            marks = tuple(Q(1, 2) - ((m >> i) & 1) for i in range(4))
            footprint = tuple(prior.get(h, b"") for h in ring)
            groups[footprint].append(m)
            for policy in ("local", "coreReversed", "orderErased"):
                case = raw[f"{seed}/{m}/{policy}"]
                early = read["book"](case["early"])
                during = read["after_source"](base, early)
                after = read["after_source"](during, read["book"](case["probes"]))
                pre, _ = read["payments"](base, early)
                post, _ = read["payments"](after, read["book"](case["late"]))

                def net(flow, h):
                    return sum(n * ((u == h) - (v == h)) for (u, v), n in flow.items())

                actual = [(net(pre, h), net(post, h)) for h in ring]
                assert [a + b for a, b in actual] == [2, 4, 2, 0] and all(
                    min(p) >= 0 for p in actual
                )
                _, _, inner, outer, tickets = lab["measure"](
                    base, early, case, cuts, gates
                )
                assert inner == sum(marks) - (
                    2 * marks[2] if policy == "coreReversed" else 0
                )
                ann = sum(Q(a - b, 2) for a, b in actual)
                assert outer == inner + ann
                if seed == 1504:
                    category = 0 if not (m & 4) else (1 if not (m & 10) else 2)
                    predicted = ((-1, 1, 1) if policy == "orderErased" else (-1, 4, 0))[
                        category
                    ]
                    assert ann == predicted
                target = next(d[0] for t, _, d in tickets if t[0] == 43)
                assert target in cuts[8][0] and 43 in cuts[7][0] - cuts[6][0]
                data[policy].append((inner, ann, outer, target in cuts[6][0]))
        blobs = list(groups.keys())
        sizes = [len(groups[w]) for w in blobs]
        # Coefficients in 16*Cov(C,A) for an arbitrary local annular response A.
        coefs = [sum(data["local"][m][0] for m in groups[w]) for w in blobs]
        if seed == 1500:
            assert sizes == [8, 8] and coefs == [4, -4]
        else:
            assert sizes == [8, 2, 6] and coefs == [4, 1, -5]
            assert [
                h for h, x, y in zip(ring, blobs[1], blobs[2], strict=True) if x != y
            ] == [30]
            assert [
                h for h, x, y in zip(ring, blobs[0], blobs[1], strict=True) if x != y
            ] == [26, 30]
            # Every candidate net difference is an integer. A variable four-grant
            # contribution across the two last classes must be exactly the capacity.
            qualified = []
            for b in range(5):
                for yz in range(-b, b + 1):
                    if yz and yz % 4 == 0:
                        qualified.append(b)
            assert qualified == [4, 4]
        arms = {}
        for name, records in data.items():
            c, a, o, inward = zip(*records, strict=True)
            # Zero mean on held comparisons is verified whenever that premise is used.
            observed = tuple(cvar(x, y) for x, y in [(c, c), (a, a), (c, a), (o, o)])
            if seed == 1504:
                required = {
                    "local": (1, Q(5, 2), 0, Q(7, 2)),
                    "coreReversed": (1, Q(5, 2), 1, Q(11, 2)),
                    "orderErased": (1, 1, -Q(1, 2), 1),
                }[name]
                assert sum(c) == sum(a) == 0
            else:
                required = (1, 0, 0, 1)
            assert observed == required
            arms[name] = dict(
                innerVariance=str(observed[0]),
                annularVariance=str(observed[1]),
                covariance=str(observed[2]),
                outerVariance=str(observed[3]),
                annularCounts={str(v): n for v, n in sorted(Counter(a).items())},
                inwardAt43=sum(inward),
            )
        assert Counter(p[0] for p in data["local"]) == Counter(
            p[0] for p in data["coreReversed"]
        )
        assert [p[1] for p in data["local"]] == [p[1] for p in data["coreReversed"]]
        results[str(seed)] = dict(
            nativeArms=arms,
            localClasses=[
                dict(
                    placements=groups[w],
                    sumOfInnerMarks=str(k),
                    earlierPaidWords={
                        str(h): v.hex() for h, v in zip(ring, w, strict=True)
                    },
                )
                for w, k in zip(blobs, coefs, strict=True)
            ],
        )
    assert len(raw) == 96
    return results


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    out = json.dumps(check(), indent=2) + "\n"
    dest = HERE / "readings.json"
    if args.record:
        dest.write_text(out)
    assert dest.read_text() == out
    print(
        "Ninety-six funded histories, local information bound and held source and probe comparisons verified."
    )
