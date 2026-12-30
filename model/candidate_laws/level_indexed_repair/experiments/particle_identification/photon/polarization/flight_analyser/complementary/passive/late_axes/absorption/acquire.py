"""Price an actual continuation of the original polarization receipt books."""
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "acquire.py"))
S, PAY, MASKS, PAIRS = (PARENT[k] for k in ("S", "PAY", "MASKS", "PAIRS"))


def campaign(level, layout, original, *, width=8):
    mesh, ids, names, start, ring, _ = PARENT["OLD"]["BASE"]["mounting"](level, 22, layout, width=width).args
    guide = [ids[u] for u in original["science"]]
    ref, catch = map(ids.get, layout["routes"][0][1][-2:])
    w = guide[-1]
    sources = [[ids[u] for u in path] for path, _ in layout["routes"]]
    colors = [[[ids[u] for u in path] for path in paths] for paths in original["colors"]]
    tree = PARENT["OLD"]["BASE"]["tree"](sources)

    def reading(bank, u):
        return bank.words(u).tobytes().hex()

    def pay(bank, u):
        row = PAY(bank, u)
        if row is None:
            return None
        out, inc, d, c = map(int, row[2:])
        v = int(mesh.near[u, out & 7])
        assert mesh.priority[v, (inc & 7) - 3] == u
        assert bank.words(u)[-1] == out and bank.words(v)[-1] == inc
        return [names[u], names[v], out, inc, d, c]

    def retained(signal, setting, mode, *, replacement=False):
        run = original["arms"][f"{signal}/{setting}/12/{mode}"]
        stock = np.zeros_like(mesh.stock)
        ink = np.zeros_like(mesh.mask)
        hands = start.copy()

        def aim(u, v):
            hands[u] = mesh.near[u].tolist().index(v)

        stock[ring[:12]] = 1
        stock[[ring[4], ring[1]]] = 0
        stock[ring[0]] = int(mode != "dark")
        stock[ref] = 1
        ink[ref] = 15 if replacement else 12
        for bit, branch in zip((1, 2, 4, 8), sources, strict=True):
            stock[branch[0]] = 1
            ink[branch[0]] = signal & bit
        for u, children in tree.items():
            stock[u] = 2 - len(children)
            for v in children:
                aim(v, u)
        for palette, branches in zip(PARENT["PALETTES"], colors, strict=True):
            for mark, branch in zip(palette, branches, strict=True):
                ink[branch[0]] = mark
                for u, v in zip(branch, branch[1:]):
                    stock[u] = 1
                    aim(u, v)
        aim(ring[6], ring[0])
        aim(ref, catch)
        aim(catch, w)
        opening = S.Settlement(replace(mesh, stock=stock, hand=hands, mask=ink)).advance()
        assert not len(opening.tape)
        donors = [branch[0] for branch in sources]
        roots = {branch[0] for paths in colors for branch in paths} | {ref}
        bank = S.reserve(opening, [*donors, *roots])
        S.advance_reserved(bank, donors, limit=0)
        for expected in run["contacts"]:
            u = ids[expected[0]]
            if u in roots:
                S.advance_reserved(bank, [u], limit=0)
            row = pay(bank, u)
            if replacement and u == ref:
                assert row[:2] == expected[:2]
                assert all(a == ((15 << 3) | (b & 7)) for a, b in zip(row[2:4], expected[2:4]))
                assert row[4:] == expected[4:]
            else:
                assert row == expected
        bank.advance()
        got = {str(names[u]): reading(bank, u) for u in np.flatnonzero(bank.debit + bank.credit)}
        if not replacement:
            assert got == run["books"]
        else:
            assert mode == "stop" and bank.credit[w] == bank.debit[w] == 0
        return bank

    def assay(bank, additions):
        # The deposit and common primer are funded in distinct admissions.
        fork = S.reserve(bank, [w] * (additions + 1))
        S.advance_reserved(fork, [w] * additions, limit=0)
        old = reading(fork, w)
        S.advance_reserved(fork, [w], limit=0)
        pages = [[i, int(stamp) >> 32, names[(int(stamp) & 0xffffffff) - 1]]
                 for i, stamp in enumerate(fork.page[w]) if stamp]
        clock = fork.known[w].tolist()
        sales = []
        counterparty = {}
        while (row := pay(fork, w)) is not None:
            v = ids[row[1]]
            counterparty[str(names[v])] = reading(fork, v)
            sales.append(row)
            assert len(sales) <= 2
        return dict(before=old, sales=sales, after=reading(fork, w), pages=pages,
                    clock=clock, payee_books=counterparty)

    stopped = retained(1, 9, "stop")
    scale = [assay(stopped, n) for n in (0, 1, 2)]
    assert [len(row["sales"]) for row in scale] == [0, 1, 2]
    prices = {}
    for signal in MASKS:
        for pair in PAIRS:
            prices[f"{signal}/{pair}/open"] = assay(retained(signal, pair, "open"), 0)
        for mode in ("stop", "blank", "dark"):
            prices[f"{signal}/9/{mode}"] = assay(retained(signal, 9, mode), 0)
    virtual = retained(1, 9, "stop", replacement=True)
    substitute = S.reserve(virtual, [catch])
    S.advance_reserved(substitute, [catch], limit=0)
    last = pay(substitute, catch)
    target = assay(substitute, 0)
    used = {w, catch, *(ids[row[1]] for a in scale for row in a["sales"])}
    chart = {str(names[u]): [[names.get(int(v)) for v in side]
                              for side in (mesh.near[u], mesh.priority[u])] for u in used}
    return dict(scale=scale, trials=prices, chart=chart, substitute=dict(last=last, job=target))


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    orig = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    layouts = json.loads((HERE.parent.parent.parent / "layouts.json").read_text())
    data = {level: campaign(level, layouts[f"{level}/22"], orig[str(level)]) for level in (1, 202)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "jobs.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Reproduced 144 original receipts and work assays, six calibration arms and two last-link controls.")


if __name__ == "__main__":
    main()
