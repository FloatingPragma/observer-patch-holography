"""Read dated native bills from the copies and the untouched exposures, without a simulator."""

import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
U = "193823"
CLOCK = 193820
DOORS = [193818, 193820, 193816]
TICKS = (893, 894, 895, 897, 898, 899)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def issue_count(word):
    return sum(code < 3 for code in word)


def inventory(word):
    issues = issue_count(word)
    return 4 + len(word) - 2 * issues, (1 + issues) % 3


def at_tick(word, slot, tick):
    return [i + 1 for i, code in enumerate(word) if code == slot][tick - 1]


def check_cut(word, charts, cut, tick):
    out, incoming = charts[U]
    assert out == DOORS and incoming == sorted(DOORS) and incoming[-1] == CLOCK
    prefixes = {u: word[u][:s] for u, s in cut["stop"].items()}
    home = prefixes[U]
    assert len(home) == cut["exact"] == at_tick(word[U], 5, tick)
    intake = home[cut["start"] :]
    assert intake[-1] == 5 and list(intake) == sorted(set(intake))
    assert all(code >= 3 for code in intake)
    for v in DOORS:
        site = str(v)
        doors, payers = charts[site]
        assert home.count(3 + incoming.index(v)) == prefixes[site].count(
            doors.index(int(U))
        )
        assert home.count(out.index(v)) == prefixes[site].count(
            3 + payers.index(int(U))
        )

    stock, hand = inventory(home)
    for grant in (0, 1):
        paid = cut["prices"][str(grant)]
        suffix = {u: bytearray() for u in prefixes}
        jobs = paid["jobs"]
        assert len(jobs) == stock + grant - 1
        for k, ticket in enumerate(jobs):
            door = (hand + k) % 3
            site = str(out[door])
            inlet = 3 + charts[site][1].index(int(U))
            suffix[U].append(door)
            suffix[site].append(inlet)
            credits = (
                len(prefixes[site]) - issue_count(prefixes[site]) + len(suffix[site])
            )
            assert ticket == [U, site, door, inlet, issue_count(home) + k + 1, credits]
        assert paid["words"] == {u: w.hex() for u, w in suffix.items()}
        if grant == 0:
            assert word[U][len(home) : len(home) + len(jobs)] == suffix[U]
    return [incoming[code - 3] for code in intake]


def wider_collars():
    groups = load(HERE.parent / "collars" / "books.json.gz")["runs"]
    for width, doors, length in ((48, [2], 5969), (52, [1, 2], 6397)):
        arms = groups[str(width)]
        word = bytes.fromhex(arms["blank"]["books"][U])
        assert all(bytes.fromhex(a["books"][U]) == word for a in arms.values())
        assert len(word) == length and next(c for c in word if c < 3) == 1
        for tick in (894, 898):
            end = at_tick(word, 5, tick)
            stock, hand = inventory(word[:end])
            predicted = [(hand + k) % 3 for k in range(stock - 1)]
            assert predicted == doors == list(word[end : end + stock - 1])
        print("Radius", width, "all arms at 894 and 898 pay", [DOORS[s] for s in doors])


def main():
    archive = load(HERE / "bids.json.gz")
    exposure = load(HERE.parent / "books.json.gz")["ordinary"]["1490"]["arms"]
    assert set(archive) == {"blank", "both", "left", "twoLeft", "right"}
    intakes = {}
    prices = {}
    for name, arm in archive.items():
        assert arm["opening"] == [4, 1]
        book = {u: bytes.fromhex(w) for u, w in exposure[name]["books"].items()}
        assert set(arm["cuts"]) == {str(t) for t in TICKS}
        for tick in TICKS:
            cut = arm["cuts"][str(tick)]
            intakes[name, tick] = check_cut(book, arm["charts"], cut, tick)
            prices[name, tick] = cut["prices"]

    for tick, b, j in zip(TICKS, [2, 1, 1, 2, 1, 1], [2, 2, 1, 2, 2, 1], strict=True):
        joint, blank = (prices[z, tick] for z in ("both", "blank"))
        assert joint == prices["left", tick] == prices["twoLeft", tick]
        assert blank == prices["right", tick]
        assert (len(blank["0"]["jobs"]), len(joint["0"]["jobs"])) == (b, j)
        if tick not in (894, 898):
            assert joint == blank
            continue
        extra, shared = (0, 1) if tick == 894 else (1, 0)
        assert joint["0"]["jobs"][shared] == blank["0"]["jobs"][0]
        assert joint["0"]["jobs"][extra][1] == "193818"
        assert intakes["blank", tick] == [CLOCK]
        assert intakes["both", tick] == [193816 if tick == 894 else 193818, CLOCK]
        print("Receipt", tick, "joint vs blank", joint["0"]["jobs"], blank["0"]["jobs"])

    blank_topup = prices["blank", 894]["1"]["jobs"]
    assert [p[1] for p in blank_topup] == ["193820", "193816"]
    at_898 = [prices[z, 898][g] for z, g in (("blank", "1"), ("both", "0"))]
    assert at_898[0]["words"] == at_898[1]["words"]
    a, b = (p["jobs"] for p in at_898)
    assert (
        a[0] == b[0] and a[1][:-1] == b[1][:-1] and [a[1][-1], b[1][-1]] == [2658, 2659]
    )
    wider_collars()


if __name__ == "__main__":
    assert __debug__
    main()
