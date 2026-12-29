"""Locate the joined signed current before and after one unassisted payment."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE / "paired_star.py"))
LAB, DRIVE, EXP, D, B = (RIG[k] for k in ("LAB", "DRIVE", "EXP", "D", "B"))
M, K, J = 32676880, 32674318, 32674328
OPTICAL = LAB["load"](HERE / "paired_star.json.gz")


def one(bank, ids, u, v):
    """Advance unrestricted service to the next paid contact and require just this one."""
    sent = int(bank.debit.sum())
    received = int(bank.credit.sum())
    a, b = int(bank.debit[ids[u]]), int(bank.credit[ids[v]])
    for _ in range(2):
        bank.advance(limit=1)
        if bank.debit[ids[u]] > a:
            break
    assert int(bank.debit.sum()) == sent + 1 and int(bank.credit.sum()) == received + 1
    assert bank.debit[ids[u]] == a + 1 and bank.credit[ids[v]] == b + 1
    return [u, v, int(bank.words(ids[u])[-1]), int(bank.words(ids[v])[-1])]


def trial(width, sense, case, u, v):
    mesh, ids, starts = DRIVE["mount"](width, sense, case, "V-first")
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    if u == M:
        stock[ids[M]] = 1
    hand[ids[u]] = LAB["peers"](u).index(v)
    cold = LAB["SP"]["Settlement"](replace(mesh, stock=stock, hand=hand)).advance()
    assert cold.settled and not LAB["book"](cold)
    deposit_from_B = u == D and case != "blank"
    key = "at_D" if deposit_from_B else "final"
    raw = OPTICAL["trials"][f"{sense}/{case}"]["prefixes"][key]
    science = [ids[k] for k in starts]
    bank = LAB["reserve"](cold, science + ([] if deposit_from_B else [ids[u]]))

    def panel():
        return {k: EXP["assay"](bank, ids, k) for k in (u, v)}

    if deposit_from_B:
        LAB["admit"](bank, science, limit=len(raw) // 4 - 1 + starts[0] % 2)
        before = panel()
        arrive = one(bank, ids, B, D)
    else:
        LAB["admit"](bank, science)
        assert bank.settled
        before = panel()
        arrive = None
    books = LAB["book"](bank)
    path = DRIVE["READ"]["path_of"](books, starts[0]) if starts else []
    prefix = EXP["RIG"]["serialize"](books, path)
    assert prefix == raw
    if not deposit_from_B:
        LAB["admit"](bank, [ids[u]], limit=0)
    available = panel()
    pay = one(bank, ids, u, v)
    return {
        "source": starts[0] if starts else None,
        "prefix": prefix, "arrive": arrive, "pay": pay,
        "before": before, "available": available, "after": panel(),
    }


def take(width):
    rows = {}
    for sense in (1, -1):
        for case in ("flight", "last", "blank"):
            for u in (D, M, K, J):
                for v in LAB["peers"](u):
                    rows[f"{sense}/{case}/{u}/{v}"] = trial(width, sense, case, u, v)
    return {"rows": rows}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "first_handoff.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("All 72 free payments and their price panels agree across both collars.")
