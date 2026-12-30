"""Retain all local cut lengths on an embedded radius-44 optical preparation."""

from dataclasses import replace
from functools import cache
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys


HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
A = run_path(str(PARENT / "acquire.py"))
WIDE = run_path(str(PARENT / "wider.py"))
RIG = A["RIG"]
LAB = RIG["LAB"]
from engine import Settlement


@cache
def opening(outside):
    # Eighteen extra rings are quiet in the reference. The dependence checker
    # below tests their physical supports before allowing a whole-sphere claim.
    full = WIDE["WINDOW"](62)
    old, _ = WIDE["opening"](44, False)
    index = {h: i for i, h in enumerate(full.names)}
    central = LAB["chart"](202, 0)[0].home
    baseline = LAB["discs"]["region"]["region"](central, 44)
    stock, hand, mask = (a.copy() for a in (full.stock, full.hand, full.mask))
    for i, h in enumerate(old.names):
        if h not in baseline:
            continue
        j = index[h]
        for lane in (0, 1):
            src, dst = 2 * i + lane, 2 * j + lane
            stock[dst], hand[dst], mask[dst] = old.stock[src], old.hand[src], old.mask[src]
    for h, i in index.items():
        if h in baseline or h in (0, 3):
            continue
        for lane in (0, 1):
            u = 2 * i + lane
            if full.active[u] and outside:
                stock[u] = 4
                hand[u] = (h + lane) % 3
                mask[u] = 1
    a = replace(full, stock=stock, hand=hand, mask=mask)
    return a, index


def capture(paths, arm, delay, outside):
    a, index = opening(outside)
    bank = Settlement(a)
    ids, _, contacts = RIG["layout"](202, paths)
    get = lambda u: 2 * index[u // 2] + u % 2
    centre = get(ids[RIG["CENTRE"]])
    motor = get(ids[contacts(RIG["CENTRE"])[1]])
    slot = list(a.priority[centre]).index(motor) + 3
    watched = {str(u): get(u) for u in ids.values()}
    lens = {u: [] for u in watched}
    gate = None
    paid = []
    through = 46
    for layer in range(through + 1):
        if layer:
            bank.advance(limit=1)
            assert bank.progress[0] == layer
        if gate is None and (not delay or any(b % 8 == slot for b in bank.words(centre))):
            gate = layer
            for k in RIG["ARMS"][arm]:
                for x, y in zip(paths[k], paths[k][1:]):
                    ticket = A["BASE"]["PAY"](bank, get(ids[x]))
                    assert ticket and tuple(map(int, ticket[:2])) == (ids[x], ids[y])
                    paid.append(ticket)
        for u, k in watched.items():
            lens[u].append(len(bank.words(k)))
    assert gate == 4 * delay
    return dict(gate=gate, paid=paid, words={u:bank.words(k).tobytes().hex() for u,k in watched.items()},
                lengths=lens)


def main():
    results = {}
    for num, paths in ((0, RIG["PATHS"]), (2, RIG["TRAIN"]), (4, RIG["LONG_TRAIN"])):
        for delay in (0, 1):
            for arm in RIG["ARMS"]:
                results[f"{num}/{delay}/{arm}/0"] = capture(paths, arm, delay, False)
            # Positive stress and blank controls start with every active
            # exterior register able to send three labelled payments.
            for arm in ("blank", "both"):
                results[f"{num}/{delay}/{arm}/1"] = capture(paths, arm, delay, True)
            print(num, delay, flush=True)
    raw = json.dumps(results,sort_keys=True,separators=(",",":")).encode()
    path = HERE / "layers.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([],["--record"])
    main()
