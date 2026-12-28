"""Decode covered funding and collector counts without the outlet book or the funding menu."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
import argparse
import gzip
import json
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[3] / "openwave/collection"
SITES = tuple(range(32, 38))


def rotation(h, panels):
    # Each measured word ends just before a local issue. The terminal
    # symbol is inferred when there are fewer payees than grants.
    arms = []
    assert len(panels) == 2 and panels[0].keys() == panels[1].keys()
    for n, panel in enumerate(panels, 1):
        assert len(panel) == 2
        heard = set()
        for v, senders in panel.items():
            assert set(senders) - {h} and len(senders) == len(set(senders))
            if h in senders:
                heard.add(int(v))
        assert len(heard) in (n - 1, n)
        if len(heard) < n:
            heard.add(-1)
        arms.append(heard)
    all_doors = {-1, *map(int, panels[0])}
    assert arms[0] < arms[1] < all_doors
    return [
        next(iter(part)) for part in (arms[0], arms[1] - arms[0], all_doors - arms[1])
    ]


def predict(h, start, stop, visible):
    first = rotation(h, start[str(h)])
    last = rotation(h, stop[str(h)])
    assert set(map(int, visible)) == set(first) - {-1}
    assert last in [first[k:] + first[:k] for k in range(3)]
    prior = first[first.index(-1) - 1]
    markers = visible[str(prior)][1]
    lost = markers + int(first[0] == -1) - int(last[0] == -1)
    inbound = sum(x for x, y in visible.values())
    outbound = sum(y for x, y in visible.values())
    grant = outbound + lost - inbound
    assert min(lost, grant) >= 0
    # Check that the inferred complete cyclic word projects to both witnesses.
    seq = (first * ((lost + outbound) // 3 + 1))[: lost + outbound]
    assert seq.count(-1) == lost
    assert all(seq.count(int(v)) == row[1] for v, row in visible.items())
    assert first[len(seq) % 3] == last[0]
    return dict(
        predecessor=prior,
        markers=markers,
        first=first[0],
        following=last[0],
        inward=inbound,
        outward=outbound,
        exits=lost,
        funded=grant,
    )


def calibrated(h, predecessor, start, stop, visible):
    """After commissioning use just the one-grant panel at each end."""

    def collects(panel):
        assert len(panel) == 2 and all(set(senders) - {h} for senders in panel.values())
        return int(all(h not in senders for senders in panel.values()))

    lost = visible[str(predecessor)][1] + collects(start) - collects(stop)
    return lost, lost + sum(y - x for x, y in visible.values())


def from_panels(h, row):
    return predict(h, row["opening"], row["closing"], row["original"])


def visible_windows(path):
    # No book of 32 through 37 or marker menu is copied into the reader.
    with np.load(path, allow_pickle=False) as z:
        near, priority = z["near"][:32], z["priority"][:32]
        starts, cuts = z["start"][:32], z["cuts"][:, :32]
        tape = z["tape"]
    frames = [{} for _ in range(len(cuts) - 1)]
    for h in SITES:
        pairs = [v for v in range(32) if h in priority[v]]
        assert len(pairs) == 2
        for k, frame in enumerate(frames):
            frame[h] = {}
            for v in pairs:
                begin, end = cuts[k : k + 2, v] + starts[v]
                ops = (tape[begin:end] % 8).tolist()
                frame[h][str(v)] = [
                    ops.count(near[v].tolist().index(h)),
                    ops.count(3 + priority[v].tolist().index(h)),
                ]
    return frames


def forecast(d):
    calls = []
    for phase, archive in enumerate(d["archive"]):
        path = DATA / f"phase-{phase}-books.npz"
        assert sha256(path.read_bytes()).hexdigest() == archive["digest"]
        original = visible_windows(path)
        assert len(archive["cuts"]) == len(original) + 1 == 114
        predecessor = {}
        for h in SITES:
            order = rotation(h, archive["cuts"][0][str(h)])
            predecessor[h] = order[order.index(-1) - 1]
        for k, records in enumerate(original):
            if k == 56:
                continue
            for h in SITES:
                begin, end = archive["cuts"][k : k + 2]
                minimal = calibrated(
                    h, predecessor[h], begin[str(h)][0], end[str(h)][0], records[h]
                )
                complete = predict(h, begin, end, records[h])
                assert minimal == (complete["exits"], complete["funded"])
                calls.append(
                    dict(
                        phase=phase,
                        window=k,
                        station=h,
                        **complete,
                    )
                )
    rival = [from_panels(35, row) for row in d["control"]["runs"]]
    large = {
        name: [from_panels(272, trial) for trial in series]
        for name, series in d["sphere"]["arms"].items()
    }
    for h, groups in [
        (35, d["control"]["runs"]),
        *((272, series) for series in d["sphere"]["arms"].values()),
    ]:
        order = rotation(h, groups[0]["opening"][str(h)])
        pred = order[order.index(-1) - 1]
        for trial in groups:
            result = calibrated(
                h,
                pred,
                trial["opening"][str(h)][0],
                trial["closing"][str(h)][0],
                trial["original"],
            )
            expected = from_panels(h, trial)
            assert result == (expected["exits"], expected["funded"])
    return calls, rival, large


def verify(d, calls, rival, large):
    # Only here unseal original outlet words and admission schedules.
    stats = Counter()
    for phase in range(2):
        path = DATA / f"phase-{phase}-books.npz"
        with np.load(path, allow_pickle=False) as z:
            menu = [m for n in z["menu"].tolist() for m in (n, 63 ^ n)] + [
                1 << i for i in range(6)
            ]
            masks = menu + [None] + menu
            starts, tape, cuts, near = z["start"], z["tape"], z["cuts"], z["near"]
        totals = Counter()
        for row in calls:
            if row["phase"] != phase:
                continue
            h, k = row["station"], row["window"]
            lo, hi = cuts[k : k + 2, h] + starts[h]
            paid = (tape[lo:hi] % 8).tolist()
            grant = (masks[k] >> (h - 32)) & 1
            lost = paid.count(near[h].tolist().index(40))
            assert row["funded"] == grant and row["exits"] == lost
            totals[k] += lost
            stats["coveredComparisons"] += 1
            stats["hiddenGrants"] += grant
            stats["hiddenExits"] += lost
            stats["zeroNet"] += int(row["inward"] == row["outward"])
            stats["uncorrectedErrors"] += int(row["markers"] != lost)
        for k, n in totals.items():
            assert n == masks[k].bit_count()
            stats["allSixWindows"] += 1
    assert (stats["coveredComparisons"], stats["allSixWindows"]) == (1344, 224)
    ref = (DATA / "unknown-grant.json").read_bytes()
    assert sha256(ref).hexdigest() == d["control"]["digest"]
    for index, events in enumerate(json.loads(ref)["terminalOriginals"]):
        assert rival[index]["exits"] == sum(e["issuer"] == 35 for e in events) == index
        assert rival[index]["funded"] == index
    assert [r["original"] for r in d["control"]["runs"]] == [
        {"22": [0, 0], "28": [0, 0]}
    ] * 2
    raw = (HERE.parent / "full/books.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == d["sphere"]["digest"]
    data = json.loads(gzip.decompress(raw))
    for name, rows in large.items():
        for row, dose, record in zip(
            rows, data["schedules"][name], data["arms"][name], strict=True
        ):
            assert row["funded"] == dose
            assert row["exits"] == sum(x[0] == 272 for x in record["terminal"])
            stats["level202Windows"] += 1
    return stats


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    d = json.loads(gzip.decompress((HERE / "probes.json.gz").read_bytes()))
    calls, rival, large = forecast(d)
    stats = verify(d, calls, rival, large)
    raw = json.dumps(calls, sort_keys=True, separators=(",", ":")).encode()
    text = (
        json.dumps(
            dict(checks=stats, control=rival, complete202=large),
            sort_keys=True,
            indent=2,
        )
        + "\n"
    )
    log = HERE / "predictions.json.gz"
    out = HERE / "readings.json"
    if args.write:
        log.write_bytes(gzip.compress(raw, mtime=0))
        out.write_text(text)
    assert gzip.decompress(log.read_bytes()) == raw and out.read_text() == text
    print(stats, rival, large["batch"])
