"""Late paid commissioning from a common opening; one original scientific release."""
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
S, PAY, MASKS = (OLD[k] for k in ("S", "PAY", "MASKS"))
CHANNELS = run_path(str(HERE / "geometry.py"))["channels"]
# An ordered pair uses its lower bit at the first plate; zero is the blank donor.
PALETTES = ((1, 2, 4, 0), (2, 4, 8, 0))
PAIRS = (3, 12, 5, 10, 9, 6)
FLIGHT = (6, 0, 5, 4, 3, 4, 5, 0, 1, 2, 3, 9, 18)


def record(level, layout, *, width=8):
    mesh, ids, names, start, ring, _ = OLD["BASE"]["mounting"](level, 22, layout, width=width).args
    paths = [[ids[u] for u in p] for p, _ in layout["routes"]]
    tree = OLD["BASE"]["tree"](paths)
    roots = [p[0] for p in paths]
    ref, catch = map(ids.get, layout["routes"][0][1][-2:])
    witness = ids[layout["witness"]]
    science = [ring[i] for i in FLIGHT] + [witness]
    plates = [ring[4], ring[1]]
    keep = set(ring[:12]) | set(science) | {ref} | {u for path in paths for u in path}
    colors = CHANNELS(mesh, [ring[10], ring[7]], plates, keep, (4, 4))

    def trial(signal, setting, reference, mode):
        stock = np.zeros_like(mesh.stock)
        ink = np.zeros_like(mesh.mask)
        hand = start.copy()

        def aim(u, v):
            hand[u] = mesh.near[u].tolist().index(v)

        stock[ring[:12]] = 1
        stock[plates] = 0
        stock[ring[0]] = int(mode != "dark")
        stock[roots] = 1
        stock[ref] = 1
        ink[ref] = reference
        for u, mask in zip(roots, (1, 2, 4, 8), strict=True):
            ink[u] = signal & mask
        for u, children in tree.items():
            stock[u] = 2 - len(children)
            for v in children:
                aim(v, u)
        for palette, branches in zip(PALETTES, colors, strict=True):
            for mark, path in zip(palette, branches, strict=True):
                ink[path[0]] = mark
                for u, v in zip(path, path[1:]):
                    stock[u] = 1
                    aim(u, v)
        aim(ring[6], ring[0])
        aim(ref, catch)
        aim(catch, witness)
        opening = S.Settlement(replace(mesh, stock=stock, hand=hand, mask=ink)).advance()
        assert not len(opening.tape)
        bank = S.reserve(opening, [*roots, *(p[0] for row in colors for p in row), ref])
        contacts = []

        def issue(u, v):
            row = PAY(bank, u)
            assert row is not None and mesh.near[u, row[2] & 7] == v
            assert mesh.priority[v, (row[3] & 7) - 3] == u
            contacts.append([names[u], names[v], *map(int, row[2:])])

        def feed(u):
            for child in sorted(tree.get(u, ())):
                feed(child)
                issue(child, u)

        S.advance_reserved(bank, roots, limit=0)
        feed(ring[6])
        assert bank.mask[ring[6]] == signal
        issue(ring[6], ring[0])
        if bank.stock[ring[0]] == 2:
            issue(ring[0], ring[5])
        prefix = len(contacts)
        if bank.credit[ring[5]]:
            # The controller reads the first relay's actual receipt before issuing
            # either palette purchase. All palette donors exist in every opening.
            assert bank.credit[ring[5]] == 1 and bank.words(ring[5])[-1] >> 3 == signal
            bits = tuple(b for b in (1, 2, 4, 8) if b & setting)
            for i, (palette, branches) in enumerate(zip(PALETTES, colors, strict=True)):
                if mode == "stop" and i == 0:
                    continue
                color = 0 if mode == "blank" else bits[i]
                route = branches[palette.index(color)]
                S.advance_reserved(bank, [route[0]], limit=0)
                for u, v in zip(route, route[1:]):
                    issue(u, v)
            S.advance_reserved(bank, [ref], limit=0)
            issue(ref, catch)
        runnable = np.flatnonzero(bank.stock[:mesh.sink] > 1).tolist()
        assert runnable == ([] if mode == "dark" else [ring[5]])
        before = {str(names[u]): bank.words(u).tobytes().hex()
                  for u in np.flatnonzero(bank.credit + bank.debit)}
        bank.advance()
        assert bank.settled
        books = {str(names[u]): bank.words(u).tobytes().hex()
                 for u in np.flatnonzero(bank.credit + bank.debit)}
        # The scheduled prefix and the free continuation are independently
        # checked against both endpoints' native books.
        return dict(contacts=contacts, prefix=prefix, before=before, books=books)

    arms = {}
    for signal in MASKS:
        for setting in PAIRS:
            for reference in (3, 12):
                arms[f"{signal}/{setting}/{reference}/open"] = trial(signal, setting, reference, "open")
        for mode in ("blank", "stop", "dark"):
            arms[f"{signal}/9/12/{mode}"] = trial(signal, 9, 12, mode)
    sites = {int(k) for run in arms.values() for k in run["books"]}
    chart = {str(u): [[names.get(int(v)) for v in row]
                      for row in (mesh.near[ids[u]], mesh.priority[ids[u]])] for u in sites}
    return dict(arms=arms, chart=chart, science=[names[u] for u in science],
                colors=[[[names[u] for u in p] for p in group] for group in colors])


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use --record only to create a missing archive.")
    layouts = json.loads((HERE.parent.parent / "layouts.json").read_text())
    data = {level: record(level, layouts[f"{level}/22"]) for level in (1, 202)}
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced 240 late-axis trials on the two mountings.")


if __name__ == "__main__":
    main()
