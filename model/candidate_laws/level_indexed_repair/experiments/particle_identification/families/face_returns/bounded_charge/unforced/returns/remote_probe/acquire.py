"""Drive two cuts of the same closed excursion, with and without its mobile stock."""

from copy import deepcopy
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
WORK, CORE, R = (A[k] for k in ("WORK", "CORE", "READER"))
U = 3048


def run():
    entry = R["load"](R["UN"] / "seeds202.json.gz")["1480"]
    op = WORK["prepare"](202, seed=1480)
    names = {2 * j + i: str(2 * h + i) for j, h in enumerate(op.names) for i in (0, 1)}
    ids = {v: k for k, v in names.items()}
    marked = sorted(
        (int(u), k)
        for u in np.flatnonzero(op.active)
        for k in range(3)
        if op.near[u, k] == op.sink
    )
    drives = {
        "blank": [],
        "local": [U],
        "wing": [2877],
        "remote": [1582],
        "alternating": [u for u, _ in marked[::2]],
        "half": [u for u, _ in marked[:215]],
    }
    reserve = [u for deposits in drives.values() for u in deposits] + [U]
    bank = CORE.reserve(WORK["Settlement"](op), reserve)
    bank.advance(limit=entry["firstCut"])
    data = {"outlets": marked, "drives": drives, "sites": {}, "runs": {}}
    tail = entry["lastWalk"]
    for j in range(252):
        t = tail[j]
        owner = ids[t[0]]
        if j in (247, 251):
            assert owner == U and bank.credit[U] in (769, 771)
            for drive, grants in drives.items():
                for keep in (False, True):
                    if keep and drive not in ("blank", "alternating", "half"):
                        continue
                    for hole in (
                        [None, 3227]
                        if not keep and drive in ("blank", "local")
                        else [None]
                    ):
                        child = deepcopy(bank)
                        if not keep:
                            child.stock[U] -= 1
                            child.stock[-1] += 1
                        if hole is not None:
                            child.stock[hole] -= 1
                            child.stock[-1] += 1
                        old_stock = child.stock.copy()
                        CORE.advance_reserved(child, grants)
                        assert child.settled
                        touched = np.flatnonzero(
                            (child.credit != bank.credit) | (child.debit != bank.debit)
                        )
                        books = {}
                        for u in map(int, touched):
                            if u not in data["sites"]:
                                data["sites"][u] = [
                                    names[u],
                                    list(map(int, op.near[u])),
                                    list(map(int, op.priority[u])),
                                ]
                            start = int(bank.credit[u] + bank.debit[u])
                            books[u] = [
                                int(bank.credit[u]),
                                int(bank.debit[u]),
                                child.words(u)[start:].tobytes().hex(),
                            ]
                        diff = {
                            int(u): int(child.stock[u] - old_stock[u])
                            for u in np.flatnonzero(child.stock != old_stock)
                        }
                        data["runs"][f"{j}/{drive}/{int(keep)}/{hole}"] = dict(
                            books=books, stock=diff
                        )
            if j == 251:
                break
        before = int(bank.debit[owner])
        while bank.debit[owner] == before:
            bank.advance(limit=1)
        v = ids[t[1]]
        assert [
            names[owner],
            names[v],
            int(bank.words(owner)[-1]),
            int(bank.words(v)[-1]),
            int(bank.debit[owner]),
            int(bank.credit[v]),
        ] == t
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates missing books.")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Matched both dates, driven and dark copies, and the vacancy control.")
