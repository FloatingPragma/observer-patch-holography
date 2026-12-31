"""Interrupt on a named response. Compare no intervention, first leg and return."""
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
DESIGN = run_path(str(HERE / "design.py"))
PURCHASE = LAB["PRICE"]["purchase"]


def trial(level, reverse, layout, table, i, tick, treatment):
    _, readers, circuits, chart, sites = layout
    a, c, p, s = readers[i]
    setting = "-"*i + (("o" if tick == 3 else "f") if treatment == "early" else "-") + "-"*(2-i)
    bank, nodes, early = LAB["prepare"](level, reverse, chart, sites, circuits, setting, table)
    initial = bank.credit+bank.debit
    detector = nodes[a]

    def advance():
        assert not bank.settled
        start = len(bank.words(detector))
        bank.advance(limit=1, reverse=reverse)
        return [int(w % 8) for w in bank.words(detector)[start:]]

    def wait(payer, count):
        code = 3 + chart[a][1].index(payer)
        while count:
            count -= advance().count(code)
            assert count >= 0

    wait(s, tick)
    jobs = advance()
    assert jobs and max(jobs) < 3
    pause = bank.credit+bank.debit
    payments = []
    for u in {"early": (), "blank": (), "first": (c,), "both": (c, a)}[treatment]:
        sale = LAB["SP"]["ACQ"]["PAY"](bank, nodes[u])
        assert sale
        payments.append(list(map(int, sale)))
    cut = bank.credit+bank.debit
    offers = {str(u): [PURCHASE(bank, nodes[u], extra) for extra in (False, True)]
              for u in dict.fromkeys(circuits[i])}
    wait(p, 1)
    length = int(len(bank.words(detector))-cut[detector])
    price = PURCHASE(bank, detector, False)
    bank.advance(reverse=reverse)
    assert bank.settled
    pieces = {}
    for u, j in sorted(nodes.items()):
        tape = bank.words(j)
        pieces[str(u)] = [tape[start:end].tobytes().hex() for start, end in (
            (initial[j], pause[j]), (pause[j], cut[j]), (cut[j], None))]
    return dict(pages=pieces, opening=early, payments=payments, offers=offers,
                following=[length, price])


def main():
    data = {}
    table = list(DESIGN["designs"](6))[2]
    for level in (202, 5):
        layout = DESIGN["layout"](level)
        for reverse in (False, True):
            for i in range(3):
                for tick in ((3, 4) if level == 202 else (3,)):
                    group = {}
                    for key in ("blank", "early", "first", "both"):
                        row = trial(level, reverse, layout, table, i, tick, key)
                        group[key] = row
                        # Preserve every difference and store identical entries only once.
                        if key != "blank":
                            base = group["blank"]["pages"]
                            assert base.keys() == row["pages"].keys()
                            row["pages"] = {u: parts for u, parts in row["pages"].items()
                                            if base[u] != parts}
                    data[f"{level}/{int(reverse)}/{i}/{tick}"] = group
            print(level, reverse, flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "loan.json.gz"
    if sys.argv[1:] == ["--record"] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    main()
