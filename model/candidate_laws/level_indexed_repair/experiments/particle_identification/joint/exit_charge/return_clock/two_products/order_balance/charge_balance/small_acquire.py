"""Read the first two paid tasks of A's captured work at Levels 1 and 202."""

from pathlib import Path
import gzip
import json
import runpy
import sys

HERE = Path(__file__).resolve().parent
PI = HERE.parents[5]
CONT = runpy.run_path(str(HERE.parent / "continuation.py"))
PAIR = runpy.run_path(str(PI / "joint/pair_line/acquire.py"))
S = CONT["S"]


def run(level, width=None):
    cold, ids, sites, _ = CONT["mounting"](level, width)
    names = {j: u for u, j in ids.items()}
    cashier = sites[9]
    roster = {}

    def enroll(words):
        for key in words:
            u = int(key)
            j = ids[u]
            roster[str(u)] = [
                [names.get(int(v)) for v in cold.a.near[j]],
                [names[int(v)] for v in cold.a.priority[j] if v >= 0],
            ]

    def panel(bank, observers):
        result = PAIR["prices"](bank, ids, observers)
        for row in result.values():
            enroll(row["words"])
        return result

    def add(bank, u):
        grant = [ids[u]]
        child = S.reserve(bank, grant)
        S.advance_reserved(child, grant, limit=0)
        return child

    result = {}
    for a, b in ((3, 4), (4, 3)):
        middle, first = CONT["next_stage"](cold, ids, sites, [a, a])
        terminal, second = CONT["next_stage"](middle, ids, sites, [b, b])
        anchors = {}
        for i in (3, 4, 7, 8, 9, 10):
            u = sites[i]
            anchors[str(u)] = [panel(terminal, [u]), panel(add(terminal, u), [u])]
        bank = terminal
        payments = []
        for index in (18, 19):
            payee = sites[index]
            bank = add(bank, cashier)
            measured_before = panel(bank, [cashier, payee])
            old = PAIR["counts"](bank)
            assert PAIR["mounted"](bank, [ids[cashier]]) == 0
            words = PAIR["delta"](bank, old)
            enroll(words)
            assert set(map(int, words)) == {cashier, payee}
            payments.append([measured_before, words, panel(bank, [cashier, payee])])
        result[f"{a}{b}"] = dict(
            science=[first, second], anchors=anchors, payments=payments
        )
    return dict(roster=roster, cases=result)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    large = run(202, 3)
    assert large == run(202, 6)
    records = {"1": run(1), "202": large}
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "small_books.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(
        "Both continuing preparations, six donor prices and the two paid branches repeat on both spheres."
    )
