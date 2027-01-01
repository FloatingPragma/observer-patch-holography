"""Audit the matched issues, the three intake gaps, and the delayed grants."""
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "work.py"))
T = W["T"]
R = T["R"]
PAIR = run_path(str(HERE.parent / "issue_pair/read.py"))
EARLY = "be22f0d30d65ab0327c33bb47f6d4b4894131f6133e4ee530d1fe45c62c6223e"
FOUR = "aa853f617e0ae7c2618c78769409c740a39111c722f380bbd993d78cda9f25a5"


def loop(row, roster, e, paid52):
    words = row["words"]
    target, payer = {}, {}
    for u in (16, 7, 33, 18, 52):
        for i, _, dest in PAIR["contacts"](words, roster, u):
            target[u, i] = dest
            assert dest not in payer
            payer[dest] = (u, i)
    base = dict(T["F"]["phase"](words, e, 0))
    contact = PAIR["stamps"](words, e)

    def date(site, i):
        # 1/3072 units. Change only an arrival from 52.
        if payer.get((site, i), (None,))[0] == 52:
            return contact[site, i]
        return 3*base[site, i]

    good = []
    for j in range(52, 71):
        n = 6*(j+1)+e
        (v, a), (u, b) = target[16, n], target[16, n+1]
        assert (v, u) == (33, 7)
        assert payer[7, b+1][0] == 18
        x = payer[7, b+1][1]
        h, m = target[18, x+1]
        if h != 35 or payer.get((35, m+1), (None,))[0] != 52:
            continue
        y = payer[35, m+1][1]
        if target.get((52, y+1)) != (33, a+1):
            continue
        # Both different returns lie in (Uj,Uj+1).
        assert payer[16, n+3][0] == 7 and payer[16, n+3][1] > b
        assert payer[16, n+5][0] == 33 and payer[16, n+5][1] > a+1
        assert date(16, n+3)-date(16, n-1) == 10*3072
        assert date(16, n+5)-date(16, n-1) == 12*3072
        assert date(33, a)-date(16, n-1) == 11*1536
        assert date(7, b)-date(16, n-1) == 4*3072
        gaps = [date(r, k+1)-date(r, k) for r, k in ((7, b), (35, m), (33, a))]
        assert gaps[0]+gaps[1]-gaps[2] == 3070
        if j == 53:
            assert gaps == [3072, 3352, 3354]
            # Independent extra test using two intervals in the four local schedules.
            # Operations (one-based) 332 to 336 at 18, 331 to 333 at 7.
            assert roster["18"][1] == [7, 9, 35]
            assert bytes.fromhex(words["18"])[329:336] == bytes((3, 4, 5, 2, 0, 1, 3))
            assert bytes.fromhex(words["7"])[330:333] == bytes((5, 1, 2))
            assert target[18, 333] == (7, 330) and target[7, 332] == (18, 335)
            assert (payer[16, n+3], payer[16, n+5]) == ((7, 331), (33, 302+3*e))
            assert (n+1, a+1, b+1, x+1, m+1, y+1) == (325+e, 301+e, 330, 334, 307, 284+paid52)
        good.append(j)
    assert good == [52, 53, 54, 55, 60, 61, 62, 63, 69, 70]
    return len(good)


def marks(report, row, e):
    word = bytes.fromhex(row["words"]["29"])
    source = bytes.fromhex(row["words"]["16"])
    found = [i for i, c in enumerate(word) if c == 4]
    assert len(report["receipts"]) == 73
    for j, t in enumerate(report["receipts"][1:]):
        end = 6*(j+1)+e
        assert source[end:end+3] == bytes([1, 2, 0])
        assert source[:end+3].count(0) == j+2
        i = t["version"]-report["start"]-1
        assert i == found[j+1] and t["contact"][1:] == [0, 29+j]
        assert t["clock"]["credit"] == 99+sum(c >= 3 for c in word[:i+1])
        assert t["latestForeignCredit"] == 85+3*j+e
        if j == 53:
            assert t["clock"]["credit"] == 230 and i == 292


def priority():
    data = R["load"](HERE / "earlier.json.gz", EARLY)
    count = 0
    for rows in data.values():
        for e in (0, 1):
            prior, mixed = {}, None
            for x, y in product((0, 1), repeat=2):
                row = rows[f"{e}/{x}/{y}"]
                a, b = (row["journal"][s] for s in ("16", "29"))
                i, j = (row["initial"][s] for s in ("16", "29"))
                assert prior.setdefault(16, a[:i+4]) == a[:i+4]
                assert prior.setdefault(29, b[:j+1]) == b[:j+1]
                assert len(a) == i+7 and len(b) == j+5+x+y
                assert b[j]["clock"]["credit"] == 239
                assert a[i-3]["contact"] == b[j-4]["contact"]
                assert a[i-3]["contact"][1:] == [0, 85]
                assert a[i-3]["clock"]["credit"] == 253+e
                assert b[j-4]["clock"]["credit"] == 238
                incoming = b[j+1+x]
                assert incoming["kind"] == "credit" and a[i+3]["kind"] == "debit"
                assert incoming["contact"] == a[i+3]["contact"] and incoming["contact"][1:] == [0, 86]
                assert incoming["latestForeignCredit"] == a[i+3]["clock"]["credit"] == 256+e
                assert incoming["clock"]["credit"] == 240+x
                if x:
                    assert b[j+1]["contact"][1:] == [0, 94]
                if y:
                    assert b[j+2+x]["contact"][1:] == [2, 62]
                reply = b[j+2+x+y]
                assert reply["kind"] == "debit" and a[i+5]["kind"] == "credit"
                assert reply["contact"] == a[i+5]["contact"] and reply["contact"][1:] == [1, 92]
                assert reply["clock"]["credit"] == a[i+5]["latestForeignCredit"] == 240+x+y
                assert a[i+5]["clock"]["credit"] == 258+e
                if x+y == 1:
                    if mixed is not None:
                        assert mixed == a
                    mixed = a
                assert row["charges"] == {"16": [22, 16], "29": [16, 22]}
                count += 1
    assert count == 16
    return count


def four(original):
    samples = R["load"](HERE / "four.json.gz", FOUR)
    assert set(samples) == set(original)
    for name, panels in samples.items():
        words = original[name]["1/1/0"]["words"]
        assert panels[0]["before"] == panels[1]["before"]
        for late, panel in enumerate(panels):
            before = panel["before"]
            for s, prefix in before.items():
                assert words[s].startswith(prefix)
            for u, pos in ((16, 331), (7, 332), (33, 306), (18, 335), (35, 308), (52, 286)):
                assert len(before[str(u)]) >= 2*pos
            counts = {}
            for u, sample in panel["books"].items():
                books, trigger = sample["words"], sample["trigger"]
                assert books["16"].startswith(trigger) and bytes.fromhex(trigger).count(5) == 5
                assert trigger.endswith("05")
                if u != "None":
                    counts[int(u)] = {int(v): sum(k < 3 for k in bytes.fromhex(w))
                                      for v, w in books.items()}
            # The blank cancels at each observer in this four-term difference.
            values = tuple(counts[u][u]+counts[v][v]-counts[u][v]-counts[v][u]
                           for u, v in W["EDGES"][:6])
            assert values == ((7, 6, 11, 9, 9, 7), (8, 8, 8, 8, 7, 8))[late]
    return len(samples)


def check():
    data = W["archive"]()
    original = T["purchases"]()
    old = R["load"](HERE.parents[1] / "books.json.gz", R["T"]["DIGEST"])
    assert set(data["panels"]) == set(old) == set(original)
    cases = 0
    for name, rows in original.items():
        for key, row in rows.items():
            e = int(key[0])
            marks(data["panels"][name][key], row, e)
            cases += loop(row, old[name]["roster"], e, int(key[2]))
    assert cases == 160
    return cases, priority(), four(original)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
