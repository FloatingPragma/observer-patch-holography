"""A decision at M alone. Check the message on each end of every transfer."""

from collections import Counter, defaultdict, deque
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "verify.py"))
BASE = LAB["BASE"]
M, K, SIDE = LAB["M"], LAB["K"], LAB["SIDE"]
DONOR = BASE["PROBES"][1]
LEFT, LAST = 32676868, 32674328


def decode(priority, prefix, mark, *, short):
    """The detector sees a prefix at M, its intake chart and the fixed label site."""
    assert mark in (DONOR, SIDE)
    assert len(prefix) == (4 if short else 6)
    issue = next(i for i, t in enumerate(prefix) if t % 8 < 3)
    assert 1 <= issue <= 3
    if short:
        # Only the two-guide and the side-plus-W double arrivals can hide
        # a resident behind the same first issue. Look at entry four.
        h = int(issue == 1 or (issue == 2 and prefix[3] % 8 < 3))
    else:
        end = next(i for i in range(issue, len(prefix)) if prefix[i] % 8 >= 3)
        h = 1 + (end-issue) - issue
    assert h in (0, 1)
    replies = [(priority[t % 8-3], t//8) for t in prefix[:issue]]
    a = int(any(u == LEFT for u, _ in replies))
    bit = next((flag for u, flag in replies if u == LAST), None)
    b = int(bit == int(mark == DONOR))
    return h, max(0, 2-h-a-b), (a ^ h, b ^ h)


def labels(chart, plain, marked, source):
    """Propagate a bit along the two recorded partial orders, without service dates."""
    assert plain.keys() == marked.keys()
    books = {int(h): deque(bytes.fromhex(t)) for h, t in plain.items()}
    messages = defaultdict(deque)
    seen = {source}
    result = defaultdict(bytearray)
    while books:
        moved = False
        for h, words in list(books.items()):
            t = words[0]
            if t < 3:
                bit = int(h in seen)
                messages[h, chart[h][0][t]].append(bit)
            else:
                pending = messages[chart[h][1][t-3], h]
                if not pending:
                    continue
                bit = pending.popleft()
                if bit:
                    seen.add(h)
            result[str(h)].append(8*bit + words.popleft())
            moved = True
            if not words:
                del books[h]
        assert moved
    assert not any(messages.values())
    assert {h: words.hex() for h, words in result.items()} == marked


def joined(*stages):
    books = defaultdict(str)
    for stage in stages:
        for h, tape in stage.items():
            books[h] += tape
    return dict(books)


def test_panel(panel, reference, earlier, stats):
    plain = panel["None"]
    chart = {int(k): row for k, row in plain["roster"].items()}
    assert plain["roster"] == reference["roster"]
    assert set(panel) == {"None", str(SIDE), str(DONOR)}
    for copy in panel.values():
        assert copy["roster"] == plain["roster"]
        assert copy["panels"].keys() == reference["panels"].keys()
    probes = BASE["PROBES"]
    for setting, group in reference["panels"].items():
        mode, door = setting.split("/")
        initial = {int(h): tuple(pair) for h, pair in earlier["tests"][mode]["first"].items()}
        initial[SIDE] = (0, int(door))
        for copy in panel.values():
            assert copy["panels"][setting].keys() == group.keys()
        for key, old in group.items():
            rows = {name: data["panels"][setting][key] for name, data in panel.items()}
            assert all(row["capture"] == old["capture"] for row in rows.values())
            rest = LAB["read"](chart, initial, LAB["FRESH"][key], old["capture"])
            loaded, price = LAB["price"](chart, rest, probes, old["AB"])
            brackets = LAB["check_brackets"](chart, rest, probes, old["AB"]["brackets"])
            target = int(mode == "resident"), price, brackets
            base = rows["None"]["AB"]
            assert base["probe"] == old["AB"]["probe"]
            for order in ("clocks", "later"):
                assert set(base[order]) == {"14", "15", "17"}
                for dose, words in base[order].items():
                    if dose != "15":
                        assert words == old["AB"][order][dose]
                    funds = [K]*int(dose)
                    staged = order == "later"
                    LAB["read"](chart, loaded if staged else rest,
                                funds if staged else probes+funds, words)
                    unmarked = joined(base["probe"] if staged else {}, words)
                    for tag in (DONOR, SIDE):
                        shot = rows[str(tag)]["AB"]
                        marked = joined(shot["probe"] if staged else {}, shot[order][dose])
                        labels(chart, unmarked, marked, tag)
                        book = bytes.fromhex(marked[str(M)])
                        assert decode(chart[M][1], book[:6], tag, short=False) == target
                        assert decode(chart[M][1], book[:4], tag, short=True) == target
                        stats[tag] += 1
                        stats["fresh"] += dose == "15"


def collisions(panel):
    def book(label, mode, key):
        trial = panel[str(label)]["panels"][mode][key]["AB"]
        return bytes.fromhex(trial["clocks"]["14"][str(M)])

    chart = panel["None"]["roster"][str(M)][1]
    same = book(None, "normal/1", "--") == book(None, "normal/1", "-f")
    assert same == (chart.index(LAST) < chart.index(LAB["W"]))
    for tag in (DONOR, SIDE):
        empty = book(tag, "normal/0", "ff")
        full = book(tag, "resident/0", "ff")
        assert empty[:3] == full[:3] and empty[3] != full[3]


def check():
    archive = HERE / "inlet.json.gz"
    print(archive.name, sha256(archive.read_bytes()).hexdigest())
    data = LAB["load"](archive)
    prior = LAB["load"](HERE / "transfer.json.gz")
    original = LAB["load"](HERE.parent / "paid.json.gz")
    stats = Counter()
    assert set(data) == {"3", "5"}
    for width, menus in data.items():
        for panel, ref, old in zip(menus, prior[width], original, strict=True):
            test_panel(panel, ref, old, stats)
            collisions(panel)
    assert stats == {DONOR: 1296, SIDE: 1296, "fresh": 864}
    print(dict(stats))
    return stats


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
