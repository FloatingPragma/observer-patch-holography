"""Vary W's initial pilot budget while catching its two other outgoing doors."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
LAB, DRV, M = A["LAB"], A["DRV"], A["M"]
W, V, K, X, H, S = [A[name] for name in ("W", "V", "K", "X", "H", "S")]


class SeventhTick(Exception):
    pass


def one(opening, ids, dose):
    names = {int(i): u for u, i in ids.items()}
    fork, native = LAB["FORK"], DRV["native"]
    advance = native().advance
    state, side = {}, []
    w = ids[W]
    h = ids[H]

    def mount(parent):
        b = fork(parent)
        # Two independent grants in collection are available to raise the dose.
        b.stock[b.a.sink] += 2
        state.update(b=b, origin=b.credit + b.debit)
        return b

    def step(*args):
        b, origin = state["b"], state["origin"]
        hslot = 3 + list(b.priority[w]).index(h)
        if sum(int(op) % 8 == hslot for op in b.words(w)[origin[w] :]) == 7:
            raise SeventhTick
        first = "dosed" not in state
        if first:
            assert b.stock[w] == 2
            state["dosed"] = True
            b.stock[w] += dose - 1
            b.stock[b.a.sink] -= dose - 1
        old = b.credit + b.debit
        err = advance(*args)
        if "bought" not in state:
            issues = [int(op) for op in b.words(w)[old[w] :] if int(op) % 8 < 3]
            if issues:
                assert len(issues) == dose
                for op in issues:
                    j = int(b.near[w, op % 8])
                    if j == ids[V]:
                        continue
                    assert j in (ids[H], ids[S])
                    receipt = (op // 8) * 8 + 3 + list(b.priority[j]).index(w)
                    assert receipt in b.words(j)[old[j] :] and b.stock[j] >= 1
                    side.append([W, names[j], op // 8])
                    b.stock[j] -= 1
                    b.stock[b.a.sink] += 1
                state["bought"] = True
        return err

    LAB["FORK"] = mount
    DRV["native"] = lambda: SimpleNamespace(advance=step)
    try:
        try:
            M["shot"](opening, ids, "clock")
        except SeventhTick:
            pass
        else:
            raise AssertionError("Missing seventh W receipt")
    finally:
        LAB["FORK"], DRV["native"] = fork, native
    b = state["b"]
    prefix = A["local_books"](b, state["origin"], names)
    v = ids[V]
    withheld = 3 + list(b.priority[v]).index(ids[K])
    holds = [n // 8 for n in bytes.fromhex(prefix.get(str(V), "")) if n % 8 == withheld]
    assert len(holds) == int(dose > 0) and b.stock[v] == 1
    arm = A["assay"](b, ids, names, len(holds), 0, 0, quiet=True)
    return dict(prefix=prefix, side=side, holds=holds, arm=arm)


def campaign():
    results = []
    for width in (8, 9):
        rows = {}
        for sense in (-1, 1):
            for source in ("direct", "mirror"):
                op, ids = LAB["cut"](width, sense, source)
                for dose in (0, 1, 2, 3):
                    key = f"{sense}/{source}/{dose}"
                    rows[key] = one(op, ids, dose)
        results.append(rows)
    assert results[0] == results[1]
    return results[0]


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    raw = json.dumps(campaign(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "source.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Recovered the emitter dose, side tickets, X survey and quiet W output on both collars."
    )
