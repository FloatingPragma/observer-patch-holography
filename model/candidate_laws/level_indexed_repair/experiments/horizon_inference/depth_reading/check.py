"""Read the booked endpoint words and matched native tickets without NumPy or the simulator."""
import gzip
import json
from pathlib import Path

ARCHIVE = Path(__file__).with_name("tickets.json.gz")


def read(endpoint):
    credit = 0
    ordinals = [0] * 6
    events = []
    for version, word in enumerate(bytes.fromhex(endpoint["words"]), 1):
        op = word & 7
        assert op < 6
        receive = op >= 3
        credit += receive
        ordinals[op] += 1
        slot = op - 3 if receive else op
        peer = endpoint["priority" if receive else "near"][slot]
        assert peer >= 0
        events.append([version, credit, receive, slot, peer, ordinals[op], word >> 3])
    return events


def first(events, bit, receive):
    return next((e for e in events if e[2] == receive and (e[-1] & bit)), None)


def check(row):
    caller, responder = (row[key] for key in ("caller", "responder"))
    c, r = (read(endpoint) for endpoint in (caller, responder))
    dc, dr, d = caller["degree"], responder["degree"], row["distance"]
    expected = {1: 2, 2: 6, 3: 14, 4: 30, 5: 64, 202: 2}[row["level"]]
    condition = row["condition"]
    assert dc == 3
    if condition == "two-payer":
        assert dr == 2
    else:
        assert dr == 3 and d == expected
    times = {}
    for bit in [2, 4, 8, 16]:
        emitting, receiving, origin, destination = ((c, r, caller, responder) if bit < 8 else (r, c, responder, caller))
        emission = first(emitting, bit, False)
        arrival = first(receiving, bit, True)
        chain = row["chains"][str(bit)]
        if condition == "starved" or (condition == "mute" and bit >= 8):
            assert not emission and not arrival and chain == []
            continue
        if condition == "stock-four":
            assert len(chain) >= d and (len(chain) - d) % 2 == 0
        else:
            assert len(chain) == d
        assert chain[0][0] == origin["station"] and chain[-1][1] == destination["station"]
        assert arrival is not None and emission is not None
        for k, (source, dest, side, vs, cs, slot, vr, cr, ordinal, mask) in enumerate(chain):
            assert source % 2 != dest % 2 and 0 <= side < 3 and 0 <= slot < 3
            assert 0 <= cs < vs and 0 < cr <= vr and ordinal > 0 and mask & bit
            if k:
                prev = chain[k - 1]
                assert prev[1] == source and prev[6] < vs and prev[7] <= cs
        h = chain[0]
        assert emitting[h[3]-1] == [h[3], h[4], False, h[2], h[1], h[8], h[9]]
        h = chain[-1]
        assert arrival == [h[6], h[7], True, h[5], h[0], h[8], h[9]]
        times[bit] = (emission[1], arrival[1])
    if condition == "starved":
        assert not c and not r
        return None
    assert [times[2][0], times[4][0]] == [9, 15]
    if condition == "stock-four":
        return [times[k] for k in (2, 4, 8, 16)]
    assert times[4][1] - times[2][1] == 2 * dr
    if condition == "mute":
        return None
    wait = condition == "wait"
    for q in (2, 4):
        launch, heard = times[q]
        answer, returned = times[q * 4]
        assert (answer - 1) // dr == (heard - 1) // dr + wait
        assert (returned - launch + dc - 1) // dc == d + wait
    assert times[16][1] - times[8][1] == 2 * dc
    return [times[k] for k in (2, 4, 8, 16)]


if __name__ == "__main__":
    rows = json.loads(gzip.decompress(ARCHIVE.read_bytes()))
    assert len(rows) == 30 and len({(r["level"], r["condition"]) for r in rows}) == 30
    for row in rows:
        times = check(row)
        if times is not None:
            print(row["level"], row["condition"], f'd={row["distance"]}', *times)
    four = json.loads(gzip.decompress(ARCHIVE.with_name("stock-four.json.gz").read_bytes()))
    assert [(r["level"], r["seed"]) for r in four] == (
        [(level, 1477) for level in range(1, 6)] + [(level, seed) for level in (4, 5) for seed in range(4)])
    for row, prompt in zip(four[:5], [r for r in rows if r["condition"] == "prompt"], strict=True):
        assert row["condition"] == "stock-four"
        times = check(row)
        assert times[2][1] == check(prompt)[2][1]
        print(row["level"], "four-unit", *times)
    by_level = {level: [check(row) for row in four[5:] if row["level"] == level] for level in (4, 5)}
    assert {r[2][1] for r in by_level[4]} == {97, 100}
    assert {r[2][1] for r in by_level[5]} == {199, 202, 205, 208}
    equal_arrivals = by_level[5][3]
    assert equal_arrivals[2][1] == equal_arrivals[3][1] == 208
    assert four[-1]["chains"]["8"][-1] == four[-1]["chains"]["16"][-1]
    collar = json.loads(ARCHIVE.with_name("local-202.json").read_text())
    assert collar["haloRadius"] == 17 and collar["cycles"] == 8
    for kind, row in collar["runs"].items():
        for key in ("caller", "responder"):
            ep = row[key]
            for field in ("near", "priority"):
                ep[field] = list(map(int, ep[field]))
            ep["station"] = int(ep["station"])
        assert (row["caller"]["station"], row["responder"]["station"]) == (0, 2)
        for chain in row["chains"].values():
            for hop in chain:
                hop[:2] = map(int, hop[:2])
        times = check(row)
        if kind == "prompt":
            assert times == [(9, 10), (15, 16), (12, 13), (18, 19)]
    print("43 complete-screen prefixes and both physical Level 202 collar archives checked")
