"""Match the intervention to Mario's original four books, then price both outlets."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PHASE = HERE.parents[3] / "collective_current/phase_transport"
old = run_path(str(PHASE / "read.py"))
GATES = {
    "closed": (),
    "side0": (0,),
    "side1": (1,),
    "both": (0, 1),
    "all": (0, 1, 2),
    "local": (0,),
}
EXPECTED = {
    ("pass+", 5): ((0, 1, 0, 1, 1, 2), (0, 1, 1, 2, 2, 2)),
    ("pass-", 7): ((0, 1, 1, 2, 2, 2), (0, 1, 1, 2, 2, 2)),
    ("blank", 5): ((0, 1, 0, 1, 2, 2), (0, 1, 0, 1, 2, 2)),
    ("blank", 7): ((0, 0, 1, 1, 1, 1), (0, 0, 1, 1, 2, 1)),
}


def ticket(row, chart, sender):
    status, book = row
    if status == 8:
        assert not book
        return None
    assert status == 0 and len(book) == 2
    send = bytes.fromhex(book[str(sender)])
    assert len(send) == 1 and send[0] < 3
    v = chart[str(sender)][0][send[0]]
    take = bytes.fromhex(book[str(v)])
    assert (
        len(take) == 1 and 3 <= take[0] < 6 and chart[str(v)][1][take[0] - 3] == sender
    )
    return v


def verify():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    original = {
        d: rec
        for d, rec in old["trials"]()
        if d[1] == 0 and d[3] == "A" and d[4] in ("pass+", "pass-", "blank")
    }
    prefixes = {}
    assert len(data["rows"]) == 16
    for tag, row in data["rows"].items():
        lv, pr, source, num = tag.split("/")
        level, desc, cut = int(lv), bool(int(pr)), int(num)
        design = (level, 0, desc, "A", source)
        rec = original[design]
        sites = list(old["panel"](level, 0).values())
        x = old["panel"](level, 0)[(0, 0)]
        chart = data["charts"][lv + "/" + pr]
        near = chart[str(x)][0]
        assert {int(k) for k in row["prefix"]} == {x, *near}
        hand0, extra = old["lab"]["setup"](level, 0, "A", source)
        n, hands = {}, {}
        for name, scalar in row["prefix"].items():
            u = int(name)
            h = u // 2
            word, marks = rec[sites.index(u)]
            assert scalar == word[: 2 * sum(map(int, marks[:cut]))]
            b = bytes.fromhex(scalar)
            assert all(0 <= w < 6 for w in b)
            issues = sum(w < 3 for w in b)
            n[u] = 1 + extra[h] + len(b) - 2 * issues
            hands[u] = (hand0[h] + issues) % 3
        assert n[x] == 1
        if source.startswith("pass"):
            assert hands[x] == 2 and len(bytes.fromhex(row["prefix"][str(x)])) == 9
            xbook = row["prefix"][str(x)]
            assert sum(w >= 3 for w in bytes.fromhex(xbook)) == 4
            assert xbook == prefixes.setdefault((level, desc), xbook)
        expected = EXPECTED[(source, cut)]
        observed = {}
        for reset in ("ordinary", "cycle", "bypass"):
            values = []
            for gate, ports in GATES.items():
                act = row["arms"][reset + "/" + gate]
                nnow = n.copy()
                if reset == "cycle":
                    nnow[x] += 3
                    assert len(act["cycle"]) == 3
                    for i, job in enumerate(act["cycle"]):
                        v = ticket(job, chart, x)
                        assert v == near[(hands[x] + i) % 3]
                        nnow[x] -= 1
                        nnow[v] += 1
                else:
                    assert not act["cycle"]
                    if reset == "bypass":
                        for v in near:
                            nnow[v] += 1
                assert nnow[x] == n[x]
                assert len(act["bids"]) == len(ports)
                income = Counter()
                for side, block in zip(ports, act["bids"], strict=True):
                    u = near[side]
                    permitted = min(3, nnow[u] - 1)
                    assert len(block) == min(3, permitted + 1)
                    for i, job in enumerate(block):
                        v = ticket(job, chart, u)
                        if i == permitted:
                            assert v is None
                        else:
                            assert v == chart[str(u)][0][(hands[u] + i) % 3]
                            if v == x:
                                income[side] += 1
                localgrant = int(gate == "local")
                qty = nnow[x] - 1 + sum(income.values()) + localgrant
                assert len(act["spend"]) == qty + 1
                for i, job in enumerate(act["spend"]):
                    v = ticket(job, chart, x)
                    assert v == (near[(hands[x] + i) % 3] if i < qty else None)
                if source.startswith("pass") and gate in (
                    "side0",
                    "both",
                    "all",
                    "local",
                ):
                    assert income[0] == 1
                if reset == "bypass":
                    cycle = row["arms"]["cycle/" + gate]
                    assert (
                        act["bids"] == cycle["bids"] and act["spend"] == cycle["spend"]
                    )
                if reset == "ordinary" and gate == "all":
                    first = len(row["prefix"][str(x)]) // 2
                    raw, marks = rec[sites.index(x)]
                    received = bytes.fromhex(raw)[first : first + int(marks[cut])]
                    sides = Counter(
                        near.index(chart[str(x)][1][w - 3]) for w in received
                    )
                    assert sides == income
                values.append(qty)
            observed[reset] = tuple(values)
        assert observed == dict(
            ordinary=expected[0], cycle=expected[1], bypass=expected[1]
        )
    print(
        "288 challenges. Common side 0 buys one job on both signed histories; side 1 buys the second on the negative history."
    )
    print(
        "All source prefixes, paired native tickets, denials and reset-equivalent payments verified on complete Level 5 and the Level 202 windows."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
