"""Read only the paid words, detector enrollment, posted grants and earlier clock archives."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
import argparse
import gzip
import json

HERE = Path(__file__).resolve().parent


def unpack(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw)), sha256(raw).hexdigest()


def tickets(books, roster):
    issues, receipts = Counter(), Counter()
    sent, got = Counter(), Counter()
    for key, word in books.items():
        u = int(key)
        for byte in bytes.fromhex(word):
            op = byte % 8
            assert op < 6
            if op < 3:
                v = roster[key]["doors"][op]
                issues[u, v, byte // 8] += 1
                sent[u] += 1
            else:
                v = roster[key]["incoming"][op - 3]
                receipts[v, u, byte // 8] += 1
                got[u] += 1
    terminal = Counter({k: n for k, n in issues.items() if k[1] // 2 % 257 == 139})
    assert issues == receipts + terminal
    return sent, got, sum(terminal.values())


def concatenate(frames):
    books = {}
    for frame in frames:
        for k, s in frame.items():
            books[k] = books.get(k, "") + s
    return books


def compare_prefix(previous, frames, priority, short, pilots, mode):
    label = mode
    if mode == "anchor" and not short:
        label = "solo"
    if mode == "pilots" and not short:
        label = "blank"
    key = f"{priority}/{label}/{3 if pilots else 0}"
    if key not in previous["cases"]:
        return False
    assert frames[:5] == previous["cases"][key]
    return True


def third_receipt(frames):
    books = concatenate(frames[:5])
    a, b = (bytes.fromhex(books[k]) for k in ("0", "7"))
    # A's side 1 pays B. The receiving clocks use entries with operation 3--5.
    a_end = next(i for i, w in enumerate(a, 1) if w % 8 == 1)
    b_end = [i for i, w in enumerate(b, 1) if w % 8 >= 3][2]
    return a[:a_end].hex(), b[:b_end].hex()


def score():
    archive, identity = unpack(HERE / "books.json.gz")
    clocks = {
        short: unpack(HERE.parent / name)[0]
        for short, name in [(0, "timing.json.gz"), (1, "calibrated.json.gz")]
    }
    query = archive["query"]
    parked = set(archive["parked"])
    assert len(query) == len(set(query)) and parked.isdisjoint(query)
    points = {u: i for i, u in enumerate(query)}
    assert archive["receiver"] == 7
    target = archive["detached"][1]
    captures, joined, verified = {}, {}, Counter()
    budgets, losses, work, cross_talk = {}, {}, {}, {}
    for key, case in archive["trials"].items():
        p, s, open_pilots, mode = key.split("/")
        s = int(s)
        open_pilots = int(open_pilots)
        roster = archive["rosters"][p]
        frames = case["flight"]
        assert all(not f for f in frames[-2:])
        if compare_prefix(clocks[s], frames, p, s, open_pilots, mode):
            verified["matchingEarlierPrefixes"] += 1
        if open_pilots and mode in ("0", "2", "4"):
            joined[key] = third_receipt(frames)
        # Count both copies of every actual working payment.
        for f in frames:
            tickets(f, roster)
        out, inp, lost = tickets(concatenate(frames), roster)
        qout, qin, qlost = tickets(case["query"], roster)
        funds = Counter(case["grants"])
        measured = {u: qout[u] - qin[u] for u in query}
        assert all(x in (0, 1) for x in measured.values())
        occupied = {u for u in query if measured[u]}
        assert all(qout[u] > 0 for u in occupied)
        sites = set(out) | set(inp) | set(funds) | parked | set(query)
        for u in sites:
            # Independently audit from the entire earlier flight after the postprobe reading.
            flight_balance = int(u in parked) + funds[u] + inp[u] - out[u]
            assert flight_balance == int(u in parked) + measured.get(u, 0)
        assert len(occupied) + lost == funds.total()
        captures[key] = sorted(points[u] for u in occupied)
        budgets[key] = funds.total()
        losses[key] = [lost, qlost]
        work[key] = [sum(qout[u] for u in query), sum(qin[u] for u in query)]
        cross_talk[key] = sum(
            qout[u] > 0 and qin[u] > 0 and not measured[u] for u in query
        )
        verified["workingFlightTransfers"] += sum(inp.values())
        verified["workingQueryTransfers"] += sum(qin.values())
        if not open_pilots and mode in ("direct1", "direct2", "pilots"):
            expected = {"direct1": {7}, "direct2": {7, target}, "pilots": set()}[mode]
            assert occupied == expected
    arms = {}
    for p in (0, 1):
        for s in (0, 1):
            for on in (0, 1):
                start = f"{p}/{s}/{on}/"
                base = start + "pilots"
                pair_keys = [start + m for m in ("0", "2", "4")]
                for m, delta in [
                    ("0", 2),
                    ("2", 2),
                    ("4", 2),
                    ("anchor", 1),
                    ("second2", 1),
                    ("second4", 1),
                    ("separate", 2),
                    ("direct1", 1),
                    ("direct2", 2),
                ]:
                    k = start + m
                    assert (
                        len(captures[k])
                        + losses[k][0]
                        - len(captures[base])
                        - losses[base][0]
                        == delta
                    )
                arm = dict(
                    pairVectors=[captures[k] for k in pair_keys],
                    differentPairVectors=len({tuple(captures[k]) for k in pair_keys}),
                    baseline=captures[base],
                    separate=captures[start + "separate"],
                )
                assert arm["differentPairVectors"] == 3
                assert captures[start + "direct1"] == captures[start + "anchor"]
                assert captures[start + "direct2"] == captures[start + "separate"]
                residuals = {}
                for mode, second in (
                    ("0", "anchor"),
                    ("2", "second2"),
                    ("4", "second4"),
                ):
                    difference = Counter(captures[start + mode])
                    difference.update(captures[base])
                    difference.subtract(captures[start + "anchor"])
                    difference.subtract(captures[start + second])
                    residuals[mode] = {i: n for i, n in difference.items() if n}
                assert residuals["2"] == residuals["4"] == {}
                assert sorted(residuals["0"].values()) == [-1, 1]
                arm["residualFromIndependentSingles"] = residuals
                if on:
                    joint = [joined[k] for k in pair_keys]
                    assert len(set(joint)) == 3
                    arm["threeClockWords"] = joint
                arms[start[:-1]] = arm
    assert set(map(tuple, losses.values())) == {(0, 0)}
    observed = sorted({i for selected in captures.values() for i in selected})
    return dict(
        booksSHA256=identity,
        settings=len(captures),
        queriedStations=len(query),
        parkedStations=len(parked),
        verification=dict(verified),
        comparisons=arms,
        observedStationAsMultipleOf4pow202AndRemainder={
            i: divmod(query[i], 4**202) for i in observed
        },
        captureIndices=captures,
        conditionalCollectorCounts=losses,
        queryIssueAndReceiptTotals=work,
        initiallyEmptyActiveDuringProbe=cross_talk,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = score()
    payload = json.dumps(result, indent=2) + "\n"
    out = HERE / "readings.json"
    if args.write:
        out.write_text(payload)
    assert payload == out.read_text()
    print(
        result["settings"],
        "paired flights and inventory interrogations;",
        result["verification"],
    )
