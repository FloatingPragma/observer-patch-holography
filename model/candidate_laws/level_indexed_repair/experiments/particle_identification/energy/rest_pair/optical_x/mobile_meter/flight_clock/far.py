"""Launch a funded local clock and the two triggers without a later command."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "switch.py"))
A, J, EXTRA = (S[k] for k in ("A", "JUNCTION", "EXTRA"))
R, GUIDE, CLOCK, X, T, U = (A[k] for k in ("R", "GUIDE", "CLOCK", "X", "T", "U"))
D, K = 33360925, 33360898
adj = R["PEERS"]
SHIELD = {D}
for _ in range(5):
    SHIELD |= {v for u in SHIELD for v in adj(u)}
ROSTER = S["STATIONS"] | SHIELD | {v for u in SHIELD for v in adj(u)}
SPACE = ROSTER | {v for u in ROSTER for v in adj(u)}


def clone(lab):
    return A["A"]["Lab"](A["A"]["clone"](lab.b, lab.ids, space=180, roster=SPACE), lab.ids)


def rig(width, sense):
    parent, ref = A["source"](width, sense)
    first, _ = A["commission"](parent, 0)
    lab = clone(first)
    before = lab.b.credit + lab.b.debit
    setup = []
    for u, v in zip(EXTRA, EXTRA[1:]):
        lab.face(u, v, setup)
    for u in (GUIDE[1], CLOCK[1]):
        lab.face(u, X, setup)
    for u, v in [(U, T), (T, K), (D, U), (33360926, 33360923), (33360914, 33360919),
                 (33360921, 33360908), (33363981, 33363982), (33363971, 33363992)]:
        lab.face(u, v, setup)
    for u in sorted((SHIELD | {CLOCK[2]}) - {*GUIDE[:-1], *EXTRA, CLOCK[1], D}):
        if lab.b.stock[lab.ids[u]]:
            lab.park(u)
            setup.append(["park", u])
    ref.update(setup=setup, prefix=lab.pages(before), opening=lab.price_state(sorted(ROSTER)))
    return lab, ref


def arm(parent, turns, resident, mode, budget=27):
    lab = clone(parent)
    for _ in range(turns):
        lab.funds(J, 1)
        lab.command([lab.ids[J]])
        lab.park(lab.ticket(J)[1])
    if mode in ("vacant", "refill", "empty_tag"):
        lab.park(X)
    if mode == "refill":
        lab.funds(X, 1)
    if mode in ("tag", "empty_tag"):
        lab.b.mask[lab.ids[GUIDE[2]]] = 1
    lab.funds(U, resident)
    lab.funds(D, budget)
    for u in (GUIDE[1], CLOCK[1]):
        lab.funds(u, 1)
    b = lab.b
    b.priority = b.priority.copy()
    for u in ROSTER:
        idx = lab.ids[u]
        assert [lab.names[int(j)] for j in b.near[idx]] == list(adj(u))
        b.priority[idx] = [lab.ids[v] for v in sorted(adj(u), reverse=True)]
    b.progress[1] = 0
    return A["A"]["Lab"](b, lab.ids)


def release(parent, turns, resident, mode, reverse):
    lab = arm(parent, turns, resident, mode)
    b = lab.b
    old = b.credit + b.debit
    sink = int(b.stock[-1])
    A["settle"](lab, reverse)
    assert b.stock[-1] == sink
    book = lab.pages(old)
    assert set(map(int, book)) <= ROSTER, set(map(int, book)) - ROSTER
    return book


def collect(width, sense):
    parent, ref = rig(width, sense)
    trials = {}
    for resident in (0, 1):
        for turns in range(4):
            row = {mode: release(parent, turns, resident, mode, width == 9)
                   for mode in ("plain", "vacant", "refill", "tag", "empty_tag")}
            trials[f"{resident}/{turns}"] = row

    ref["trials"] = trials
    return ref


def panel(parent, phase, extra):
    lab = clone(parent)
    old = lab.b.credit + lab.b.debit
    turns = []
    lab.face(U, (T, 33363971, D)[phase], turns)
    lab.park(U)
    if extra:
        lab.face(32670721, 32676864, turns)
        lab.face(32676864, 32670721, turns)
    return lab, dict(turns=turns, prefix=lab.pages(old), opening=lab.price_state(sorted(ROSTER)))


def phases(width, sense):
    parent, ref = rig(width, sense)
    trials = {}
    for extra in (0, 1):
        for phase in range(3):
            lab, setup = panel(parent, phase, extra)
            row = {}
            for turns in ((1, 2) if extra else range(4)):
                row[str(turns)] = {mode: release(lab, turns, 0, mode, width == 9)
                                   for mode in ("plain", "vacant", "refill", "tag", "empty_tag")}
            trials[f"{extra}/{phase}"] = dict(setup=setup, trials=row)
    ref["panels"] = trials
    return ref


def main():
    method = phases if "--phases" in sys.argv else collect
    data = {}
    for sense in (1, -1):
        for width in (9, 10):
            row = method(width, sense)
            print(method.__name__, sense, width, flush=True)
            assert data.setdefault(str(sense), row) == row
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / ("phases.json.gz" if method is phases else "far.json.gz")
    if "--record" in sys.argv and not file.exists():
        with file.open("xb") as writer:
            writer.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--phases"}:
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    main()
