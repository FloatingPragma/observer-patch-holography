"""Follow the first source alone, checking local books across the release."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SURVEY = run_path(str(HERE / "fan_read.py"))
PREFIXES = {
    72: ((218, "000010"), (217, "000000")),
    87: ((264, "001000"), (264, "001000")),
    155: ((466, "010000"), (466, "001010")),
    165: ((498, "010000"), (498, "001000")),
    184: ((552, "101011"), (552, "101011")),
}


def tapes():
    archive = HERE.parent / "turns/controller_crossover/books.json.gz"
    cases = json.loads(gzip.decompress(archive.read_bytes()))["cases"]
    x, y = [cases[tag + "-off"]["driveGrants"][0] for tag in ("central", "identity")]
    assert len(x) == len(y) == 184 and Counter(x) == Counter(y)
    rows = {f"{i}/{j}": w[:i] for i in PREFIXES for j, w in enumerate((x, y))}
    for i, other in ((72, "4"), (165, "2")):
        common = x[:i].replace("5", "", 1)
        for j, last in enumerate(("5", other)):
            prefix = common + last
            assert Counter(prefix) == Counter(rows[f"{i}/{j}"])
            rows[f"{i}/{j}/last"] = prefix
    for j, w in enumerate((x, y)):
        rows[f"184/{j}/reverse"] = w[::-1]
    return rows


def replay(r, lab, tape, reverse, books):
    src, wires, panels, ends = lab
    rim = [r[u][(r[u].index(src[i-1]) + 2) % 3] for i, u in enumerate(src)]
    assert set(rim) <= set(wires)
    doors = {u: r[u].index(src[i-1]) for i, u in enumerate(src)}
    past = defaultdict(bytearray)
    exits = []
    warmup = None
    for j, c in enumerate("2"*27 + tape):
        if j == 27:
            warmup = sum(map(len, past.values())) // 2
            assert warmup == 84
            assert [(doors[u] - r[u].index(src[i-1])) % 3
                    for i, u in enumerate(src)] == [0, 0, 1, 0, 1, 1]
        u = src[int(c)]
        while u in doors:
            k = doors[u]
            doors[u] = (k+1) % 3
            v = r[u][k]
            priority = sorted((t for t in r[v] if t is not None), reverse=reverse)
            past[u].append(k)
            past[v].append(3 + priority.index(u))
            u = v
        exits.append(rim.index(u))
    assert set(past) == set(src + tuple(rim))
    assert all(books[u].startswith(b) for u, b in past.items())
    # Last exit to register v used the other lane. Two idle halves preserve
    # the next lane. No service index enters the panels' reports.
    lane = rim[exits[-1]] % 2
    hands = dict(wires)
    hands.update({u: r[u][k] for u, k in doors.items()})
    release = SURVEY["pair"]["replay"](r, hands, src, (1,)*6, ends, reverse, first_lane=lane)
    assert sum(map(len, release.values())) == 608
    assert books == {u: past[u] + b for u, b in release.items()}
    answers = [SURVEY["read_panel"]([[x >= 3 for x in books[u][:2]] for u in group])
               for group in panels]
    assert answers[0] == answers[1]
    work = sum(map(len, books.values()))//2 - 304 - warmup
    return work, answers[0], exits, release, hands


def audit(level, data, roster):
    r = {int(k): row for k, row in roster.items()}
    anchor = SURVEY["ANCHORS"][level][0]
    lab = SURVEY["fan"]["mount"](r.__getitem__, *anchor)
    src, _, (left, right), _ = lab
    treatments = tapes()
    assert set(data) == set(treatments)
    for rev in (0, 1):
        history, result = {}, {}
        for tag, tape in treatments.items():
            assert len(data[tag]) == 2
            books = {int(k): bytes.fromhex(v) for k, v in data[tag][rev].items()}
            history[tag] = books
            result[tag] = replay(r, lab, tape, bool(rev), books)
            i, j, *_ = tag.split("/")
            work, answer = PREFIXES[int(i)][int(j)]
            if tag == "165/1/last":
                answer = "010011"
            assert result[tag][:2] == (work, answer)
        for suffix in ("", "/last"):
            a, b = [f"72/{j}{suffix}" for j in (0, 1)]
            assert Counter(result[a][2]) == Counter(result[b][2])
            assert set(history[a]) == set(history[b])
            assert {u for u in history[a] if u not in src and history[a][u] != history[b][u]} == {
                left[4], right[4]
            }
        assert result["72/0/last"][2] == result["72/1/last"][2]
        assert result["155/0"][2][-1] == result["155/1"][2][-1] == 5
        assert result["165/1"][2][-1] == 1 and result["165/1/last"][2][-1] == 2
        assert result["165/1"][4] == result["165/1/last"][4]
        assert Counter(result["165/1"][2]) == Counter(result["165/1/last"][2])
        for tag in ("184/1", "184/0/reverse", "184/1/reverse"):
            assert result[tag][3:] == result["184/0"][3:]
            assert all(history[tag][u] == b for u, b in history["184/0"].items() if u not in src)
            assert history[tag] != history["184/0"]
    print(level, "only these receivers outside the ring differ at 72:", left[4], right[4])


def check():
    data = json.loads(gzip.decompress((HERE / "cuts.json.gz").read_bytes()))
    survey = json.loads(gzip.decompress((HERE / "fan.json.gz").read_bytes()))
    assert set(data) == set(survey) == set(map(str, SURVEY["ANCHORS"]))
    for label, cases in data.items():
        audit(int(label), cases, survey[label]["roster"])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
