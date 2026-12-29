"""Check passive separations and decode each funded source report on the boundary."""

from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from itertools import combinations
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
common = run_path(str(HERE.parent / "read.py"))
rig = common["source"]
books = rig["reader"]
tree = run_path(str(HERE.parents[2] / "tree.py"))
ANCHORS = (91, 207, 229, 187, 231)


def labels(cells):
    result = {i: k for k, cell in enumerate(cells) for i in cell}
    assert sorted(result) == list(range(16)) and sum(map(len, cells)) == 16
    return [result[i] for i in range(16)]


def local_test(local, target):
    """Identify sufficient pooled sources and questions each reader knows alone."""
    pairs = [(i, j) for i, j in combinations(range(16), 2) if target[i] != target[j]]
    full = (1 << len(pairs)) - 1
    detects = {
        h: sum(1 << k for k, (i, j) in enumerate(pairs) if row[i] != row[j])
        for h, row in local.items()
    }
    all_seen = 0
    for bits in detects.values():
        all_seen |= bits
    patterns = {
        h: {
            subset
            for subset in range(1 << len(set(target)))
            if all(
                ((subset >> target[i]) ^ (subset >> target[j])) & 1 == 0
                for i, j in pairs
                if row[i] == row[j]
            )
        }
        for h, row in local.items()
    }
    modes = sorted(set(detects.values()) - {0})
    # An optimal group only needs a representative of each maximal
    # distinction set. For each unresolved pair try every eligible witness.
    modes = [v for v in modes if not any(v != u and v & u == v for u in modes)]

    @lru_cache(maxsize=None)
    def cover(needed):
        if not needed:
            return ()
        options = min(
            (
                [m for m in modes if m & (1 << k)]
                for k in range(len(pairs))
                if needed & (1 << k)
            ),
            key=len,
        )
        candidates = [(bit, *cover(needed & ~bit)) for bit in options]
        return min(candidates, key=lambda group: (len(group), group))

    group = (
        [min(h for h, v in detects.items() if v == bit) for bit in cover(full)]
        if all_seen == full
        else None
    )
    recovered = 0
    for h in ANCHORS:
        recovered |= detects[h]
    return dict(
        independent=sorted(h for h in local if detects[h] == full),
        questionsKnownToEveryCatcher=sorted(set.intersection(*patterns.values())),
        questionsKnownToEveryAnchor=sorted(
            set.intersection(*(patterns[h] for h in ANCHORS))
        ),
        anchorMisses=[pair for k, pair in enumerate(pairs) if not recovered & (1 << k)],
        wholeShellMisses=[
            pair for k, pair in enumerate(pairs) if not all_seen & (1 << k)
        ],
        minimalPooledReporters=group,
    )


def short_report(rows, mask, sites, early, expected, failures):
    """Verify both copies of each payment on the shortcut, plus 93's local decision."""
    trail = (103, 72, 51, 30, 47, 26, 45, 66, 95, 126, 93)
    row = rows[str(mask)]
    local = early[93]["credit"]
    assert row["credit93"] == local
    answers = {}
    for mode, frames in row["frames"].items():
        states = early
        totals = Counter()
        for k, frame in enumerate(frames):
            words = books["book"](frame)
            counts, names = books["payments"](states, words)
            assert len(names) == sum(counts.values())
            totals.update(counts)
            if k == 0:
                n = counts[126, 93]
                symbol = 1 + len(bytes.fromhex(row["early103"]))
                assert n == {"report": symbol, "constant": 1, "missing": 0}[mode]
                assert all(
                    counts[u, v] == n
                    for u, v in zip(trail[:-1], trail[1:], strict=True)
                )
                # 93's own credit at its science mark and the count from 126
                # suffice. Value zero is an invalid relay, even on an easy case.
                assert local in (1968, 1969, 1970)
                answer = (
                    None
                    if n == 0
                    else {1969: 1, 1970: 3, 1968: 2 if n == 2 else 4}[local]
                )
                answers[mode] = answer
            states = books["after_source"](states, words)
        assert all(totals[u, v] == 3 for u in trail[:-1] for v in sites[u]["near"])
        assert sum(totals.values()) == 90
    assert answers["report"] == expected
    if answers["constant"] != expected:
        failures.append(mask)
    if mask == 2:
        assert answers["missing"] is None


def check():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    prior = json.loads((HERE.parent / "prefixes.json").read_text())
    inputs = common["events"]()
    reports = books["load"](HERE.parents[2] / "reports.json.gz")
    out = {}
    short_rows = json.loads(gzip.decompress((HERE / "short.json.gz").read_bytes()))
    original = json.loads(
        gzip.decompress(
            (HERE.parent / "boundary_survey" / "books.json.gz").read_bytes()
        )
    )
    failures = []
    totals = Counter()
    for key, sites, _, gates, _, start, raw in rig["cases"]():
        seed, m, arm = key.split("/")
        if seed != "1500" or arm not in inputs:
            continue
        mask = int(m)
        target = labels(prior[arm]["commonClasses"])
        parent, _, size, _ = tree["wiring"](sites, gates)
        senders = {parent[h] for h in size}
        assert len(senders) == 145 and len(gates) == 40 and parent[91] == 62
        if arm not in out:
            out[arm] = {
                stage: local_test(
                    {
                        h: labels(data["localClasses"][arm][str(h)][stage])
                        for h in gates
                    },
                    target,
                )
                for stage in ("early", "framed")
            }
        early = books["after_source"](start, books["book"](raw["early"]))
        cold = books["after_source"](
            early, books["book"](reports[key]["before"]["words"])
        )
        aperture = books["book"](data["aperture91"][f"{arm}/{mask}"])
        reference = books["book"](original[key]["calls"]["91/open"][0])
        assert {h: [x & 7 for x in w] for h, w in aperture.items()} == {
            h: [x & 7 for x in w] for h, w in reference.items()
        }
        if arm == "annulus":
            assert short_rows[str(mask)]["early103"] == raw["early"].get("103", "")
            short_report(short_rows, mask, sites, early, target[mask] + 1, failures)
        variant = data["messages"][f"{arm}/{mask}"]
        assert set(variant) == (
            {"source", "constant", "missing62"} if mask == 0 else {"source", "constant"}
        )
        for mode, frames in variant.items():
            states = cold
            counts = []
            for frame in frames:
                words = books["book"](frame)
                traffic, both = books["payments"](states, words)
                assert len(both) == sum(traffic.values())
                states = books["after_source"](states, words)
                counts.append(traffic)
            first, second = counts
            assert all(
                first[u, v] + second[u, v] == 5
                for u in senders
                for v in sites[u]["near"]
            )
            assert sum((first + second).values()) == 15 * len(senders)
            n = 1 if mode == "constant" else 1 + target[mask]
            missing = set()
            for gate in gates:
                a, b = first[parent[gate], gate], second[parent[gate], gate]
                assert a + b == 5
                path = []
                h = parent[gate]
                while h != 43:
                    path.append(h)
                    h = parent[h]
                if mode == "missing62" and 62 in path:
                    missing.add(gate)
                    assert (a, b) == (0, 5)
                else:
                    assert (a, b) == (n, 5 - n)
            if missing:
                out[arm]["missingBranch"] = sorted(missing)
            totals[mode] += 1
    assert totals == {"source": 32, "constant": 32, "missing62": 2}
    assert sorted(failures) == [2, 3, 10, 11]
    return dict(
        cases=dict(totals),
        transfersPerCase=2175,
        arms=out,
        shortConstantMisses=sorted(failures),
        apertureWindows=sum(totals.values()),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    encoded = json.dumps(check(), indent=2, sort_keys=True) + "\n"
    dst = HERE / "readings.json"
    if args.record:
        dst.write_text(encoded)
    assert dst.read_text() == encoded
    print(encoded)
