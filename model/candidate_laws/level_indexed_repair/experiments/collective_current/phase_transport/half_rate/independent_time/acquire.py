"""Reacquire all ordinary releases and price selected cuts on disposable copies."""
import gzip
import json
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "paths.py"))
PRICE = run_path(str(HERE.parent / "spatial/local_price/acquire.py"))
SP = PRICE["SP"]
TRIALS = ("fff", "ofo")


def prepare(level, reverse, chart, sites, circuits, setting, table):
    bank, coords, _ = SP["PROBE"]["prepare"](
        SP["ACQ"]["TEMPLATE"], (level, 0, True, 0), reverse, changes=(),
        hands=tuple(tuple(h for h, _ in lane) for lane in table),
        counts=tuple(n for _, n in table[0]))
    nodes = {u: coords[z] for u, z in sites.items()}
    for u, i in nodes.items():
        assert 2*int(bank.a.names[i//2])+i%2 == u
        if all(v in nodes for v in chart[u][1]):
            assert list(bank.priority[i]) == [nodes[v] for v in chart[u][1]]
    early = []
    for p, q in LAB["opening"](circuits, setting):
        result = SP["ACQ"]["PAY"](bank, nodes[p])
        assert result and tuple(map(int, result[:2])) == (p, q)
        early.append(list(map(int, result)))
    return bank, nodes, early


def run(level, reverse, chart, sites, readers, circuits, setting, *,
        table=SP["RIG"]["TABLE"], counts=LAB["COUNT"]):
    bank, nodes, early = prepare(level, reverse, chart, sites, circuits, setting, table)
    cut = bank.credit + bank.debit
    purchases = {}
    if level == 202 and setting in TRIALS:
        end = 2*counts[level]
        lengths = {u: int(cut[nodes[u]]) for u, *_ in readers}
        purchases = {str(u): [] for u in lengths}
        while min(map(len, purchases.values())) < end:
            assert not bank.settled
            bank.advance(limit=1, reverse=reverse)
            for u, start in lengths.items():
                i = nodes[u]
                word = bank.words(i)
                offers = purchases[str(u)]
                if len(offers) < end and any(w%8 >= 3 for w in word[start:]):
                    offers.append([int(len(word)-cut[i]), PRICE["purchase"](bank, i, False),
                                   PRICE["purchase"](bank, i, True)])
                lengths[u] = len(word)
    bank.advance(reverse=reverse)
    assert bank.settled
    books = {str(u): bank.words(i)[cut[i]:].tobytes().hex() for u, i in nodes.items()}
    return [early, books, purchases]


def main():
    archive = {}
    for level in (202, 5):
        _, readers, circuits, chart, sites = LAB["layout"](level)
        for reverse in (False, True):
            group = f"{level}/{int(reverse)}"
            archive[group] = {
                setting: run(level, reverse, chart, sites, readers, circuits, setting)
                for setting in LAB["SETTINGS"]}
            print(group, len(archive[group]), flush=True)
    data = json.dumps(archive, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:] == ["--record"] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(file.read_bytes()) == data
    print("Ordinary releases and purchase controls", sha256(data).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    main()
