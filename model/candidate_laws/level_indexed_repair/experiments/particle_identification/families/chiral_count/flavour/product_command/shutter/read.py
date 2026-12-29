"""Recover each comparison from local words, dated pages and the admission ledger."""

from collections import Counter
from itertools import permutations
from pathlib import Path
import gzip
import json


HERE = Path(__file__).resolve().parent
SLOTS = {"3", "5", "6"}


def contacts(panel, case):
    sent, received = Counter(), Counter()
    for home, encoded in panel["words"].items():
        for byte in bytes.fromhex(encoded):
            side, marks = byte & 7, byte >> 3
            assert side < 6 and marks <= 7
            if side < 3:
                destination = case["doors"][home][side]
                sent[int(home), destination, marks] += 1
            else:
                source = case["priority"][home][side - 3]
                received[source, int(home), marks] += 1
    assert sent == received + Counter({k: v for k, v in sent.items() if k[1] == -1})
    assert sum(v for k, v in sent.items() if k[1] == -1) == panel["collected"]
    return sent


def exterior(panel, target):
    assert not any(k.startswith(target + "/") for k in panel["funding"])
    return {
        **panel,
        **{
            part: {u: v for u, v in panel[part].items() if u != target}
            for part in ("words", "pages")
        },
    }


def check(case):
    target = str(case["target"])
    donors = list(map(str, case["donors"]))
    start = case["start"]
    science = bytes.fromhex(start["words"][target])
    assert len(science) == 1 and science[0] in (3, 4, 5)
    assert case["priority"][target][science[0] - 3] == int(donors[2])
    assert target not in start["pages"]
    before = contacts(start, case)
    sources = case["sources"]
    for helper, author, courier, slot in sources:
        bit = slot & -slot
        assert before[helper, author, slot - bit] == before[author, courier, slot] == 1
    initial = [start["pages"][u] for u in donors]
    missing = [(SLOTS - set(row)).pop() for row in initial]
    assert all(len(r) == 2 for r in initial) and set(missing) == SLOTS
    assert set(case["trials"]) == {"".join(map(str, p)) for p in permutations(range(3))}
    exposed = set()
    common = {}
    free = set()
    for trial in case["trials"].values():
        prefix, choices = trial["prefix"], trial["choices"]
        deposits = bytes.fromhex(prefix["words"][target])[1:]
        assert len(deposits) == 3 and all(
            byte >> 3 == 7 and 3 <= byte % 8 <= 5 for byte in deposits
        )
        order = [
            donors.index(str(case["priority"][target][byte % 8 - 3]))
            for byte in deposits
        ]
        assert sorted(order) == [0, 1, 2]
        expected = {
            slot: next(initial[i][slot] for i in order if slot in initial[i])
            for slot in SLOTS
        }
        assert prefix["pages"][target] == expected
        assert contacts(prefix, case) - before == {
            (int(donors[i]), int(target), 7): 1 for i in range(3)
        }

        def shared(key, data):
            assert common.setdefault(key, data) == data

        shared("prefix", exterior(prefix, target))
        for first, p in choices.items():
            assert first in ("reply", "shutter") and len(p) == 4
            paid = [contacts(x, case) for x in p]
            for left, right in zip([prefix, *p], p):
                for u, s in left["words"].items():
                    assert right["words"][u].startswith(s)
                for u, table in left["pages"].items():
                    assert all(right["pages"][u][k] == v for k, v in table.items())
            free.add((paid[-1] - paid[-2]).total())
            assert p[-1]["funding"] == p[-2]["funding"]
            assert all(x["pages"][target] == expected for x in p)
            if first == "reply":
                replies = paid[0] - contacts(prefix, case)
                assert replies == {(int(target), int(d), 7): 1 for d in donors}
                known = {
                    slot: p[0]["pages"][d][slot]
                    for d, slot in zip(donors, missing, strict=True)
                }
                assert known == expected
                # Resolve each pair at the third donor that lacked their slot.
                comparisons = []
                for d, slot in zip(donors, missing, strict=True):
                    a, b = [i for i in range(3) if slot in initial[i]]
                    assert initial[a][slot] != initial[b][slot]
                    winner = p[0]["pages"][d][slot]
                    comparisons.append((a, b) if winner == initial[a][slot] else (b, a))
                ranked = [
                    list(q)
                    for q in permutations(range(3))
                    if all(q.index(a) < q.index(b) for a, b in comparisons)
                ]
                assert ranked == [order]
                exposed.add(tuple(order))
            else:
                assert all(set(p[0]["pages"][u]) == SLOTS for u in donors)
                # Every native exterior observer's history, including unused
                # collectors and the controller's per-site grant admissions.
                for i, x in enumerate(p):
                    shared(("shielded", i), exterior(x, target))
                assert paid[1] - paid[0] == {
                    (int(target), int(d), 7): 1 for d in donors
                }
        for panel in (1, 2, 3):
            open_panel, hidden = (choices[arm][panel] for arm in ("reply", "shutter"))
            assert contacts(open_panel, case) == contacts(hidden, case)

            def funding_totals(row):
                by_site = Counter()
                for key, values in row["funding"].items():
                    by_site[key.split("/")[0]] += sum(values)
                return by_site

            assert funding_totals(open_panel) == funding_totals(hidden)
    assert len(exposed) == 6 and len(free) == 1
    return free.pop()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cases = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert len(cases) == 10 and len({c["target"] for c in cases}) == 5
    assert Counter(check(c) for c in cases) == {500: 2, 578: 2, 639: 6}
    print("60/60 orders recovered by three exterior readers with early reply.")
    print(
        "All six orders give identical exterior books with late reply, through 500–639 freely serviced payments."
    )
