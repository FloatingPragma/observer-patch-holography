"""Buy two full turns at the qualifying receiver and three at its local relay."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
G, PAY = LAB["G"], LAB["PAY"]
QUALIFIED = bytes((3, 4, 2, 0))


def capture(opening, gravity, amount, late, mode, reverse=False):
    source = G["reserve"](opening, {33: 6, 52: 9})
    inherited = {key: len(amounts) for key, amounts in source.funding_log.items()}
    purchases = {}

    def full_turns(bank, base, u, grants):
        before = int(bank.debit[u] + bank.credit[u] - base[u])
        G["advance_reserved"](bank, {u: grants}, limit=0)
        assert PAY["mounted"](bank, [u] * grants) == 0
        for v in bank.a.near[u]:
            for _ in range(grants // 3):
                LAB["PARTICLE"]["LAB"]["park"](bank, int(v))
        purchases[str(u)] = [before, grants]

    def watch(bank, base):
        at33 = bank.words(33)[base[33]:].tobytes()
        if mode != "quiet33" and "33" not in purchases and at33 == QUALIFIED:
            full_turns(bank, base, 33, 6)
        at52 = bank.words(52)[base[52]:].tobytes()
        tag = 3 + bank.a.priority[52].tolist().index(33)
        if mode != "quiet52" and "52" not in purchases and bytes([tag]) * 2 in at52:
            full_turns(bank, base, 52, 9)
        return np.all(bank.stock[:bank.a.sink] <= 1)

    bank, base = LAB["acquire"](source, gravity, amount, reverse, late, until=watch)
    grants = {}
    for (u, version), batch in sorted(bank.funding_log.items()):
        for size in batch[inherited.get((u, version), 0):]:
            grants.setdefault(str(u), []).append([int(version - base[u]), size])
    return dict(receipts=PAY["words"](bank, base), grants=grants, turns=purchases)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record writes a new archive.")
    cases = {}
    for name in ("gravity", "356", "358"):
        initial = LAB["prepare"](name)
        series = [(n, False, "both") for n in LAB["DOSES"]]
        series += [(n, True, "both") for n in (0, 3, 4)]
        series += [(4, True, gate) for gate in ("quiet33", "quiet52")]
        for n, late, mode in series:
            row = capture(initial, name == "gravity", n, late, mode)
            assert capture(initial, name == "gravity", n, late, mode, True) == row
            cases[f"{name}/{'late' if late else 'early'}/{n}/{mode}"] = row
    path = HERE / "books.json.gz"
    raw = json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("33 native acknowledgement trials reproduce in both service orders.")


if __name__ == "__main__":
    main()
