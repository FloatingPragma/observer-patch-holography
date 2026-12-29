"""Two designated credit readers on the ordinary cold guide. No marks or clock fit."""

from dataclasses import replace
import gzip
from itertools import combinations_with_replacement
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE / "inquire.py"))
design, native, whole = (lab[key] for key in ("design", "native", "whole"))
AUX = 32674318, 32674315, 32674330


def opening(mesh, ids, names, edges, control):
    """Permute complete homes into the two reader slots. Preserve both lanes."""
    p, v = (ids[names[design[key]]] for key in ("P", "V"))
    assert p % 2 == 0 and v % 2 == 1
    order = np.arange(mesh.sink + 1, dtype=np.int32)
    order[[0, 1, p, p + 1]] = [p, p + 1, 0, 1]
    mapping = {u: int(order[i]) for u, i in ids.items()}
    near = order[mesh.near[order]]
    old = mesh.priority[order]
    priority = np.where(old < 0, np.int32(-1), order[old])
    stock = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    preset = edges.copy()
    vacant = set()
    if control:
        a, b, c = AUX
        preset.update({a: b, b: c})
        vacant = {b, names[32674367]}
    for u, payee in preset.items():
        stock[mapping[u]] = int(u not in vacant)
        hand[mapping[u]] = whole.chart(u).index(payee)
    homes = [mesh.names[i // 2] for i in order[:-1:2]]
    bank = whole.Settlement(replace(
        mesh, names=homes, sources=[], bea=mapping[names[design["V"]]], near=near,
        stock=stock, hand=hand, mask=np.zeros_like(mesh.mask), active=mesh.active[order],
        priority=priority,
    )).advance()
    assert not bank.tape.size
    return bank, mapping


def reports(bank, ids, roster):
    """Raw payment words and the credit reports on the two observers' receipts."""
    owners = bank.a.names
    books = {}
    for i in map(int, np.flatnonzero(bank.credit + bank.debit)):
        u = 2 * owners[i // 2] + i % 2
        doors = whole.chart(u)
        payers = tuple(2 * owners[j // 2] + int(j % 2) for j in bank.priority[i] if j >= 0)
        assert ids[u] == i and roster.setdefault(u, (doors, payers)) == (doors, payers)
        books[u] = bank.words(i).tobytes().hex()

    def credits(i):
        return [r["latestForeignCredit"] for r in bank.journal(i) if r["kind"] == "credit"]

    return [books, credits(0), credits(bank.a.bea)]


def release(cold, ids, names, pair, roster, delay=0, ask=False):
    x, y = [ids[names[u]] for u in pair]
    w, v, q = (ids[names[u]] for u in (32674362, 32674355, 32676940))
    bank = whole.reserve(cold, [x, y] + ([w] if ask else []))
    whole.advance_reserved(bank, [x], limit=delay)
    cleared = bank.settled
    whole.advance_reserved(bank, [y], limit=0)
    if ask:
        while not (bank.words(v).size and bank.words(q).size) and not bank.settled:
            whole.advance_reserved(bank, limit=1)
        if bank.words(v).size and bank.words(q).size:
            prefix = reports(bank, ids, roster)
            whole.advance_reserved(bank, [w])
        else:
            prefix = None
    else:
        whole.advance_reserved(bank)
    assert bank.settled
    out = reports(bank, ids, roster)
    return ([prefix, out] if ask else out), cleared


def controls(mesh, raw_ids, names, edges, roster):
    cold, ids = opening(mesh, raw_ids, names, edges, True)
    a, b, _ = AUX
    cases = []
    for grants in ([names[32674367], a, b], [names[32674362], b, b]):
        prep = [ids[i] for i in grants]
        base = whole.reserve(cold, prep)
        whole.advance_reserved(base, prep)
        assert base.settled and base.progress[0] % 2 == 0
        cases.append([reports(base, ids, roster), [
            [release(base, ids, names, pair, roster, ask=ask)[0] for ask in (False, True)]
            for pair in lab["PAIRS"]
        ]])
    return cases


def run(width):
    data = {}
    rosters = [{}, {}]
    sources = design["SOURCES"]
    for priority, roster in enumerate(rosters):
        mesh, raw_ids, _ = native["assemble"](width, priority, False)
        for key, names, edges in design["mounts"]():
            cold, ids = opening(mesh, raw_ids, names, edges, False)
            case = data[f"{key}/{priority}"] = {"together": [
                release(cold, ids, names, pair, roster)[0]
                for pair in combinations_with_replacement(sources, 2)
            ]}
            d = names[design["D"]]
            if d in (32676953, 32670721, 32674381):
                case["prepay"] = controls(mesh, raw_ids, names, edges, roster)
            if d == 32676953:
                delayed = case["delayed"] = {}
                for x in sources:
                    rows = delayed[x] = []
                    while True:
                        row = [release(cold, ids, names, (x, y), roster, len(rows) + 1)
                               for y in sources]
                        rows.append([item for item, _ in row])
                        cleared, = {done for _, done in row}
                        if cleared:
                            break
    return dict(data=data, rosters=rosters)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    path = HERE / "clocks.json.gz"
    data = run(4)
    assert len(data["data"]) == 24 and data == run(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both readers reproduced on 12 mountings with two collar widths.")
