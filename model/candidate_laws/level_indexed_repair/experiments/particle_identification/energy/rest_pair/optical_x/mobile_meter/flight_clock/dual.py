"""Two funded sources on the corrected optical guide. Keep the escapes."""

from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
J = run_path(str(HERE / "joint.py"))
A, F, T, U = (J[k] for k in ("A", "F", "T", "U"))
D, H, K = F["D"], 33360926, F["K"]
L, I, EDGE, BRANCH, EXIT = 33360919, 33360914, 33364017, 32670742, 32670828


def encode(data):
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


def collar(radius):
    inside = {L}
    for _ in range(radius):
        inside |= {v for u in inside for v in F["adj"](u)}
    return inside


def prepare(parent, a, b):
    lab, setup = J["P"]["guide"](parent, a, b)
    start = F["clone"](lab)
    old = start.b.credit + start.b.debit
    turns = []
    start.face(H, F["adj"](H)[2], turns)
    start.face(K, 32674309, turns)
    start.park(K)
    turns.append(["park", K])
    adjust = dict(jobs=turns, books=start.pages(old))
    return start, setup, adjust


def run(lab, case, reverse, chart, roster):
    n, amount, turns, mode, flip, swap = case
    arm = F["arm"](lab, turns, 0, mode, n)
    arm.funds(L, amount)
    b = A["A"]["clone"](arm.b, arm.ids, space=240, roster=roster)
    arm = A["A"]["Lab"](b, arm.ids)
    assert not b.mask.any() and not b.page.any()
    for u, change in ((T, flip), (I, swap)):
        if change:
            i = arm.ids[u]
            b.priority[i] = b.priority[i, ::-1].copy()
    old = b.credit + b.debit
    sink = int(b.stock[-1])
    A["settle"](arm, reverse)
    assert not b.mask.any() and not b.page.any()
    books = arm.pages(old)
    loss = int(b.stock[-1]) - sink
    if chart is None:
        return dict(loss=loss, digest=sha256(encode(books)).hexdigest(),
                    books={str(u): books[str(u)] for u in (D, L, I, T, U)})
    assert loss >= 0
    for name in books:
        u = int(name)
        i = arm.ids[u]
        out, inc = [[arm.names.get(int(j), -1) for j in row[i]] for row in (b.near, b.priority)]
        assert all(v == -1 or v == w for v, w in zip(out, F["adj"](u), strict=True))
        if (u == I and swap) or (u == T and flip):
            inc.reverse()
        state = [out, inc, *lab.price_state([u])[name]]
        assert chart.setdefault(name, state) == state
    return dict(loss=loss, books=books)


def collect(width, sense, stage):
    parent, ref = F["rig"](width, sense)
    trials = {}
    chart = {} if stage in ("guard", "holdout", "exit") else None
    pilot = stage == "pilot"
    outside = sorted((collar(12) - F["ROSTER"]) & set(parent.ids))
    roster = parent.ids if stage == "open" else F["ROSTER"] | set(outside) | collar(24)
    powers = list(product((25, 28), repeat=2))
    if stage == "holdout":
        powers = [(d, l) for d, l in product((0, 24, 27), (0, 22, 26)) if d or l]
    if stage == "exit":
        powers = list(product((26, 29), (23, 27)))
    for a, b in product((0, 1), repeat=2):
        if pilot and (a, b) != (1, 1):
            continue
        start, setup, adjust = prepare(parent, a, b)
        before = start.price_state(sorted(F["ROSTER"]))
        if stage != "open":
            for u in outside:
                if start.b.stock[start.ids[u]]:
                    start.park(u)
                assert start.b.stock[start.ids[u]] == 0
        if chart is not None:
            start.park(EDGE)
        if stage == "holdout":
            start.park(BRANCH)
        if stage == "exit":
            start.park(EXIT)
        panel = {}
        local = {} if chart is not None else None
        for power, *rest in product(powers, range(3), ("plain", "vacant"), range(2), range(2)):
            case = (*power, *rest)
            if pilot and case[2:] != (2, "plain", 0, 0):
                continue
            key = "/".join(map(str, case))
            panel[key] = run(start, case, width == 9, local, roster)
        if chart is not None:
            chart[f"{a}/{b}"] = local
        trials[f"{a}/{b}"] = dict(books=panel, opening=before, setup=setup, adjust=adjust)
    return dict(trials=trials, chart=chart, source=ref["source"], original=ref["original"])


def purchases(reverse=False, network=False):
    rate = run_path(str(HERE / "rate.py"))
    lab = rate["P"]

    def settings():
        if network:
            yield from ((k, v) for k, v in lab["boundary"]() if k != "pair")
            return
        if reverse:
            yield from rate["pulses"]()
            yield from ((k, v) for k, v in lab["probes"]() if int(k) <= 211)
        for key, placed in rate["pulses"](L, 800):
            placed[D] = 0, 0
            yield key, placed

    data = lab["collect"](settings, reverse_at=I if reverse else None)
    if not reverse:
        return data
    # The reader restores every other word from its pinned ordinary archive
    # and checks the digest of the complete reversed collection.
    return dict(digest=sha256(encode(data["pulses"])).hexdigest(),
                changed={k: books.get(str(I)) for k, books in data["pulses"].items()})


def main(stage, record):
    calibration = stage in ("pulses", "reversed", "network")
    data = purchases(stage != "pulses", stage == "network") if calibration else {}
    senses = () if calibration else (1,) if stage == "pilot" else (1, -1)
    for sense in senses:
        for width in (9, 10):
            panel = collect(width, sense, stage)
            key = f"{width}/{sense}"
            assert data.setdefault(key, panel) == panel
            print(stage, sense, width, flush=True)
    file = HERE / f"dual_{stage}.json.gz"
    raw = encode(data)
    if record:
        with file.open("xb") as writer:
            writer.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest(), flush=True)


if __name__ == "__main__":
    stages = ("open", "pilot", "guard", "holdout", "exit", "pulses", "reversed", "network")
    if (not __debug__ or len(sys.argv) < 2 or sys.argv[1] not in stages
            or sys.argv[2:] not in ([], ["--record"])):
        raise SystemExit(f"Choose one of {stages}. --record creates a missing archive.")
    main(sys.argv[1], bool(sys.argv[2:]))
