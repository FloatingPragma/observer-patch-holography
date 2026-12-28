"""Read the centre's own directional words and certify the scope of repeating its probe."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from check import N, calibration, contacts  # noqa: E402


def directions(data):
    return bytes(x & 7 for x in bytes.fromhex(data))


def first_difference(left, right):
    return next(
        (i for i, (a, b) in enumerate(zip(left, right, strict=True)) if a != b), None
    )


def readings():
    near = json.loads((HERE.parents[1] / "results.json").read_bytes())["runs"][0][
        "apparatus"
    ]["near"]
    panel, _ = calibration(near)
    archive = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    reference = {}
    for record in archive:
        if record["seed"] < 4000:
            continue
        for rig in record["setups"]:
            hub = rig["hub"]
            for shot in rig["runs"]:
                if len(shot["donors"]) != 1:
                    continue
                (src,) = shot["donors"]
                relay = shot["relay"]
                key = (record["seed"], record["reverse"], hub, relay)
                reference.setdefault(key, {})[src] = "".join(
                    shot[stage].get(str(hub), "")
                    for stage in ("arrival", "departure", "rest")
                )
    eligible = {k for k, v in reference.items() if len(v) > 1}
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert {(g["seed"], g["reverse"], g["hub"], g["leaf"]) for g in data} == eligible
    assert len(data) == len(eligible)
    results = {}
    examples = {}
    for group in data:
        seed, rev, hub, leaf = (group[k] for k in ("seed", "reverse", "hub", "leaf"))
        ref = reference[seed, rev, hub, leaf]
        incoming = [sorted((v for v in row if v < N), reverse=rev) for row in near]
        assert set(map(int, group["cases"])) == set(ref)
        histories = {}
        for source, case in group["cases"].items():
            src = int(source)
            assert case["science"] == ref[src]
            book = {i: bytes.fromhex(w) for i, w in enumerate(case["cycleBooks"])}
            contacts(book, near, incoming)
            for u, w in book.items():
                counts = Counter(x & 7 for x in w)
                assert counts[0] == counts[1] == counts[2]
                assert 3 * counts[0] - sum(n for d, n in counts.items() if d >= 3) == (
                    162 if u == hub else 0
                )
            raw = directions(case["cycleBooks"][hub])
            dates = case["gateEnds"]
            assert len(dates) == 162 and len(raw) == dates[-1]
            segments = [raw[s:e] for s, e in zip([0] + dates[:-1], dates, strict=True)]
            assert all(segments) and directions(case["closing"]) == segments[0]
            histories[src] = [directions(case["science"]), *segments]
        tag = "reverse" if rev else "standard"
        stats = results.setdefault(
            tag,
            dict(
                firstDistinct=Counter(),
                allCandidatePairs=Counter(),
                panels=0,
                fullLocalIdentification=0,
                identifiedParityTrials=0,
                sourceTrials=0,
            ),
        )
        stats["panels"] += 1
        for src in sorted(set(histories) - {leaf}):
            first = first_difference(histories[leaf], histories[src])
            which = "same forever" if first is None else str(first)
            stats["firstDistinct"][which] += 1
            if which not in examples and not rev:
                left = histories[leaf][first] if first is not None else b""
                right = histories[src][first] if first is not None else b""
                examples[which] = dict(
                    seed=seed,
                    hub=hub,
                    leaf=leaf,
                    exterior=src,
                    directWord=list(left),
                    exteriorWord=list(right),
                )
        for a, b in combinations(histories, 2):
            first = first_difference(histories[a], histories[b])
            stats["allCandidatePairs"][
                "same forever" if first is None else str(first)
            ] += 1
        classes = defaultdict(set)
        for src, history in histories.items():
            classes[tuple(history)].add(src)
        identified = sum(
            len(sources)
            for sources in classes.values()
            if len({panel[u] for u in sources}) == 1
        )
        stats["identifiedParityTrials"] += identified
        stats["sourceTrials"] += len(histories)
        stats["fullLocalIdentification"] += int(identified == len(histories))
    for s in results.values():
        assert sum(s["firstDistinct"].values()) == 94
    return json.loads(json.dumps(dict(results=results, examples=examples)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    a = ap.parse_args()
    out = readings()
    p = HERE / "readings.json"
    if a.record:
        p.write_text(json.dumps(out, indent=2) + "\n")
    assert out == json.loads(p.read_bytes())
    print(json.dumps(out["results"], indent=2))
