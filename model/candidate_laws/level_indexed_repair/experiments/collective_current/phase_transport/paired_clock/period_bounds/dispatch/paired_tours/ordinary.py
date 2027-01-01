"""One ordinary intake inserted at a selected point of the serial preparation."""

import ctypes
from dataclasses import replace
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
FIX = run_path(str(HERE / "double_acquire.py"))
D, RIG, DEVICE = FIX["D"], FIX["RIG"], FIX["RIG"]["LAB"]
N, W, P, Z = D["CREW"]


def half(lab, reverse=False):
    bank = lab.b
    initial = bank.progress[0]
    assert lab.engine.advance(ctypes.byref(lab.view), bank.a.sink, bank.a.bea,
                              bank.front.shape[1], int(reverse), 1) == 0
    assert bank.progress[0] == initial + 1


def one(parent, site, actions, reverse):
    x, r, donor, j = site
    b = DEVICE["DRV"]["fork"](parent.b)
    lab = DEVICE["Lab"](b, parent.ids)
    lab.funds(donor, 1)
    a, d = (lab.ids[u] for u in (x, donor))
    assert b.progress[0] % 2 == a % 2 == d % 2 == 1
    assert b.stock[a] == b.stock[d] == 2
    assert set(np.flatnonzero(b.stock[1:b.a.sink:2] > 1)*2 + 1) == {a, d}
    assert b.credit[0] == j-1 and b.credit[a] == r
    m = int(b.front[1, r-1])
    assert m == j-1
    # The only two possible senders are on the eligible lane. No command
    # directs either payment, the two doors, or the receiver's reading order.
    half(lab, reverse)
    assert b.credit[0] == j+1 and b.stock[0] == 3
    assert b.stock[a] == b.stock[d] == 1
    codes = b.words(0)[-2:].tolist()
    seen = b.front[0, j-1:j+1].tolist()
    # Resume mounted commands up to X's next direct receipt.
    lab.command(actions)
    assert b.credit[a] == r+1
    return [x, r, donor, m, codes, seen, int(b.front[1, r]), int(b.direct[3])]


def launch(label, x, flipped):
    if not flipped:
        return FIX["A"]["launch"](x, label, RIG, FIX["B"]["register"])

    def priority(base, ids):
        mesh, mapped = FIX["B"]["register"](base, ids)
        order = mesh.priority.copy()
        order[0] = order[0, ::-1].copy()
        return replace(mesh, priority=order, bea=mapped[x]), mapped

    width, sense = map(int, label.split("/"))
    flight, (cut,) = RIG["FORK"]["catch"](
        width, sense, P, True, stop_numbers=(7,), register=priority
    )
    base, setup = RIG["commissioned"](cut, N)
    lab = D["T"]["LAB"]["read"]("books.json.gz")[label]
    # Check all signed contacts, matching physical payers after the slot change.
    for op, ticket in flight["preparation"] + setup["prep"]:
        if op == "turn" and ticket[1] == N:
            ticket[3] = 8-ticket[3]
    for ticket in flight["tickets"]:
        if ticket[1] == N:
            ticket[3] = 8-ticket[3]
    assert json.loads(json.dumps(flight)) == lab["flight"]
    assert json.loads(json.dumps(setup)) == lab["preparation"]
    return base


def run(label, x, row, ledger, sites, flipped):
    base = launch(label, x, flipped)
    cap = len(ledger) + 100
    b = DEVICE["clone"](base.b, base.ids, space=cap, roster=list(map(int, row["words"])))
    b.front = np.pad(b.front, ((0, 0), (0, cap)))
    lab = DEVICE["Lab"](b, base.ids)
    # With the drive still off this empty ordinary half leaves all books
    # unchanged and puts the next ordinary intake on the two senders' lane.
    assert b.stock[:-1].max() == 1 and b.progress[0] % 2 == 0
    half(lab)
    assert b.progress[1] == 1 and b.progress[0] % 2 == 1
    assert [lab.names[int(index)] for index in b.priority[0]] == ([P, Z, W] if flipped else [W, Z, P])

    def grant(actions, i):
        if not i or ledger[i-1][1] not in D["CREW"]:
            actions.extend((-lab.ids[ledger[i][0]]-1, 1))

    answers, actions = [], []
    for i, ticket in enumerate(ledger):
        if i in sites and sites[i][0] == x:
            lab.command(actions)
            actions.clear()
            follow = []
            for k in range(i+1, len(ledger)):
                if k == i+3:
                    continue  # This grant and payment moved into the common intake.
                grant(follow, k)
                follow.append(lab.ids[ledger[k][0]])
                if ledger[k][1] == x:
                    break
            # The serial copy is unchanged. Every branch tests only one intake.
            direct, mirror = (one(lab, sites[i], follow, rev) for rev in (False, True))
            assert direct == mirror
            answers.append(direct)
        grant(actions, i)
        actions.append(lab.ids[ticket[0]])
    lab.command(actions)
    for key, word in row["words"].items():
        raw = b.words(lab.ids[int(key)])[sum(row["offsets"][key]):].tobytes()
        if flipped and int(key) == N:
            raw = bytes(8-k if k >= 3 else k for k in raw)
        assert raw.hex() == word
    return answers


def acquire(flipped):
    row, _, ledger = D["baseline"]()
    sites = D["changes"](ledger)
    output = {}
    for label in ("5/1", "6/-1"):
        output[label] = []
        for x in (P, Z):
            answers = run(label, x, row, ledger, sites, flipped)
            print(label, x, len(answers), answers[0], flush=True)
            output[label].extend(answers)
    assert output["5/1"] == output["6/-1"]
    return ("[\n" + ",\n".join(json.dumps(r) for r in output["5/1"]) + "\n]\n").encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes a new archive.")
    for flip, name in enumerate(("ordinary", "flipped")):
        path = HERE / (name + ".json")
        raw = acquire(flip)
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(raw)
        assert path.read_bytes() == raw
