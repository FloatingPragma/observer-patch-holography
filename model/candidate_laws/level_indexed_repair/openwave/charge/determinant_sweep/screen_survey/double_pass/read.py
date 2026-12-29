"""Read the unique unassisted path by consuming both ends of each paid contact."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
SURVEY = run_path(str(HERE.parent / "layout.py"))["Survey"]


def load(path):
    with gzip.open(path, "rt") as handle:
        return json.load(handle)


def follow(book, chart, sink, origin):
    words = {int(k): bytes.fromhex(v) for k, v in book.items()}
    cursors = Counter()
    u = origin
    paid = [u]
    while cursors[u] < len(words[u]):
        ink, side = divmod(words[u][cursors[u]], 8)
        assert ink == 1 << origin and side < 3
        cursors[u] += 1
        v = chart[u][0][side]
        paid.append(v)
        if v == sink:
            break
        tag, slot = divmod(words[v][cursors[v]], 8)
        assert tag == ink and 3 <= slot < 6 and chart[v][1][slot-3] == u
        cursors[v] += 1
        u = v
    assert all(cursors[h] == len(entries) for h, entries in words.items())
    return paid


def audit(level):
    books = load(HERE / f"level{level}.json.gz")
    clocks = load(HERE / f"receivers{level}.json.gz")
    marker = load(HERE / f"marker{level}.json.gz")
    parent = load(HERE.parent / f"based{level}.json.gz")
    boundaries = [(v, r) for v, r in SURVEY(level, books["drain"]).based() if r]
    assert len(boundaries) == len(parent["rows"])-1 and books["drain"] == parent["drain"]
    chart = {int(k): v for k, v in books["charts"].items()}
    for k, v in parent["charts"].items():
        if int(k) in chart:
            assert chart[int(k)] == v
    odd, even = [], []
    double_lengths = []
    same_clock = defaultdict(list)
    for j, ((added, loop), rows, reports, tagged) in enumerate(
            zip(boundaries, books["arms"], clocks, marker, strict=True)):
        assert added == parent["rows"][j]["added"] and loop[0] == 0
        length = len(loop)
        (odd if length % 2 else even).append(length)
        for sense in (1, -1):
            path = loop if sense == 1 else [0, *loop[:0:-1]]
            for lane in (0, 1):
                prefix = f"{sense}/{lane}"
                paid = follow(rows[prefix+"/free"], chart, books["sink"], lane)
                expected = [2*h+(lane ^ (k % 2))
                            for k, h in enumerate(path * (1+length % 2) + [0])]
                assert paid[:len(expected)] == expected and expected[-1] == lane
                assert len(set(expected[:-1])) == len(expected)-1
                assert paid[length] == lane ^ (length % 2)
                door = chart[lane][0].index(expected[1])
                assert paid[len(expected)] == chart[lane][0][(door+1) % 3]
                assert paid[len(expected)] != expected[1]
                first_stop = follow(rows[prefix+"/first_stop"], chart, books["sink"], lane)
                assert first_stop == expected[:2]
                if length % 2:
                    second_stop = follow(rows[prefix+"/second_stop"], chart, books["sink"], lane)
                    assert second_stop == expected[:length+2]
                    assert second_stop[-1] == expected[1] ^ 1
                    assert second_stop.count(lane) == 1
                    double_lengths.append(len(expected)-1)
                source_word, peer_word = [bytes.fromhex(tagged[prefix][i]) for i in (lane, 1-lane)]
                for i, local in ((lane, source_word), (1-lane, peer_word)):
                    original = rows[prefix+"/free"].get(str(i), "")
                    assert bytes(b & 223 for b in local).hex() == original
                assert source_word[0] >> 3 == 1 << lane
                assert source_word[0] % 8 < 3 and 3 <= source_word[1] % 8 < 6
                assert source_word[1] >> 3 == (1 << lane) | (4 if length % 2 else 0)
                if length % 2:
                    assert len(peer_word) >= 2
                    assert peer_word[0] % 8 >= 3 and peer_word[0] >> 3 == 1 << lane
                    assert peer_word[1] % 8 < 3 and peer_word[1] >> 3 == (1 << lane) | 4
                report = reports[prefix]
                assert [r["kind"] for r in report] == ["opening", "debit", "credit"]
                assert len({tuple(r["owner"]) for r in report}) == 1
                assert report[-1]["owner"] == ["0", lane]
                assert report[-1]["peer"] == [str(expected[-2]//2), expected[-2]%2]
                assert report[-1]["packetLabels"] == 1 << lane
                assert [r["clock"]["credit"] for r in report] == [0, 0, 1]
                if sense == 1 and lane == 0:
                    same_clock[json.dumps(report, sort_keys=True)].append((len(expected)-1, j))
    # Pair the shortest and longest positive returns with identical complete
    # observer-zero journals from opening through her first credit.
    choices = [(max(group)[0]-min(group)[0], min(group), max(group))
               for group in same_clock.values()]
    return dict(odd=len(odd), even=len(even), max_odd=max(odd), max_even=max(even),
                longest=max(double_lengths), contrasting=max(choices))


if __name__ == "__main__":
    assert __debug__
    small, large = (audit(lv) for lv in (1, 2))
    assert (small["odd"], small["even"], small["longest"]) == (12, 27, 106)
    assert (large["odd"], large["even"], large["longest"]) == (50, 109, 530)
    assert large["contrasting"] == (524, (6, 158), (530, 80))
    assert small["contrasting"] == (100, (6, 38), (106, 23))
    short, long = large["contrasting"][1:]
    witness = load(HERE / "marker2.json.gz")
    tags = [bytes.fromhex(witness[j]["1/0"][0])[1] >> 3 for _, j in (short, long)]
    deck = json.loads((HERE / "replay.json").read_text())
    assert (deck["id"], deck["rows"]) == ("single-grant-double-lap", ["OW-01"])
    numbers = [[4*(small["odd"]+large["odd"]), 4*(small["even"]+large["even"])],
               [1+large["max_odd"], large["longest"]], [short[0], long[0]], tags]
    assert [[int(v["value"]) for v in f["values"]] for f in deck["frames"]] == numbers
    assert all((HERE / f["evidence"]).is_file() for f in deck["frames"])
    print("Level 1", small)
    print("Level 2", large)
