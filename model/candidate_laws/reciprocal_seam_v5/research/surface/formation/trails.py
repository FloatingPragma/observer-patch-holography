"""Carry a strict orientation through the checked small-sphere comparison tapes."""

from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from math import pi, sqrt

import numpy as np

from .....reciprocal_seam.electric import swap_term
from .... import dynamics as law
from .... import spheres
from ....cloud import archive, records

CAMPAIGN = "444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b"


def manifest(name):
    plan = archive.read_verified("inputs.json", archive.INPUTS)
    campaign = archive.read_verified("campaign.json", CAMPAIGN)
    run = campaign["runs"][name]
    doc = archive.read_verified(run["manifest"], run["sha256"])
    archive.check(name, doc, plan)
    records.receipt(name, doc)
    return doc


def length_bounds(name):
    """All owners including any halo. Each odd exchange moves exactly one single."""
    counts = manifest(name)["summary"]
    # Moved members reported by the core require distinct exchanges anywhere.
    # At least one exchange per moved original cannot belong to a formed path.
    lower = counts["all_strict"] + counts["mobile_birth"]
    upper = counts["all_strict"] + counts["all_exchanges"] - counts["mobile_home"]
    if lower > upper:
        raise ArithmeticError("More moved singles than exchanges")
    return lower, upper


@dataclass(frozen=True)
class Visit:
    left: int
    right: int
    bit: int
    contrast: int
    orientation: int


@dataclass
class History:
    initial: list
    final: list
    fields: list
    visits: list
    paths: dict
    ends: dict


def history(level):
    """Read the recorded choices, keeping branch labels separate from the public loads."""
    board = spheres.preparation(level)
    rows, visits, electric, _ = spheres.sharp_pass(board)
    name = f"level{level}"
    doc = manifest(name)
    for array, path in ((rows, "rows.u8"), (visits, "visits.u8"), (electric, "electric.i8")):
        if sha256(array.tobytes()).hexdigest() != doc["files"][f"{name}/material/{path}"]["sha256"]:
            raise ValueError("Production and reconstructed record disagree")
    ticket = np.ascontiguousarray(rows[:, 14:22]).view("<u8").ravel()
    ordered = sorted(((int(ticket[i]), int(ticket[j]), i, k, int(j))
                      for i, neigh in enumerate(board["neighbors"]) for k, j in enumerate(neigh)
                      if ticket[i] > ticket[j] and rows[i, k+4] >> 4 != 3), reverse=True)
    tape, field = [], []
    tags = {}
    paths = {}
    for _, _, a, slot, b in ordered:
        rec = int(rows[a, slot+4])
        decision = rec >> 4
        old, fresh = int(visits[a, 2+slot]), int(visits[a, 5+slot])
        step = len(tape)
        tape.append(Visit(a, b, int(visits[a, 8+slot]), rec % 4-(rec >> 2) % 4,
                          fresh if decision == 1 else 0))
        field.append(int(electric[a, slot]))
        if decision == 1:
            if a in tags or b in tags:
                raise ArithmeticError("A single entered a strict contact")
            tags[a] = tags[b] = step
            paths[step] = [step]
        elif decision == 2 and old != fresh:
            if a in tags and b in tags:
                raise ArithmeticError("Two singles entered a tie")
            if a in tags or b in tags:
                start, dest = (a, b) if a in tags else (b, a)
                tags[dest] = origin = tags.pop(start)
                paths[origin].append(step)
    ends = {j: {v for v, source in tags.items() if source == j} for j in paths}
    if (len(paths) != doc["summary"]["strict"] or
            sum(len(p) == 1 for p in paths.values()) != doc["summary"]["both_retained"]):
        raise ArithmeticError("Custody comparison")
    return History(visits[:, 0].tolist(), visits[:, 1].tolist(), field, tape, paths, ends)


def replay(h, flip=None):
    """Follow a second full word on the same recorded tape, reversing one orientation."""
    word = h.initial.copy()
    field = []
    relative = 1.
    for j, entry in enumerate(h.visits):
        a, b = entry.left, entry.right
        x, y = word[a], word[b]
        if law.LOADS[x]-law.LOADS[y] != entry.contrast:
            raise ArithmeticError("Input load record changed")
        terms = law.write(x, y)
        if entry.orientation:
            left = 9-entry.orientation if j == flip else entry.orientation
            step, = (t for t in terms if t.collar[0] == entry.bit and t.left == left)
            if j == flip:
                old, = (t for t in terms if t.collar[0] == entry.bit and t.left == entry.orientation)
                relative *= step.amplitude/old.amplitude
        elif entry.contrast:
            step, = (t for t in terms if t.collar[0] == entry.bit)
        else:
            step, = terms
        word[a], word[b] = step.left, step.right
        field.append(step.flux)
    if relative != (1 if flip is None else -1):
        raise ArithmeticError("Lost strict sign")
    return word, field


def route(h, steps, word, field):
    """Additional reversible apparatus. Account for all changed electric readings."""
    w, f = word.copy(), field.copy()
    costs = []
    for pos in steps:
        a, b = h.visits[pos].left, h.visits[pos].right
        moved = swap_term(w[a], w[b], f[pos])
        costs.append(moved.flux**2-f[pos]**2)
        w[a], w[b], f[pos] = moved.left, moved.right, moved.flux
    return w, f, costs


def trace(h, j):
    other, field = replay(h, j)
    path = h.paths[j]
    positions = {a for a, (x, y) in enumerate(zip(h.final, other, strict=True)) if x != y}
    links = {a for a, (x, y) in enumerate(zip(h.fields, field, strict=True)) if x != y}
    if positions != h.ends[j] or len(positions) != 2 or links != set(path):
        raise ArithmeticError("The reconstructed record support is wrong")
    if any({abs(h.fields[a]), abs(field[a])} != {0, 3} for a in path):
        raise ArithmeticError("Wrong link contrast")
    moves = path[1:]
    outputs = []
    for word, f in ((h.final, h.fields), (other, field)):
        a, b, changes = route(h, moves[::-1], word, f)
        c, d, back = route(h, moves, a, b)
        if (c, d) != (word, f) or changes[::-1] != [-value for value in back]:
            raise ArithmeticError("Unreturned controller work")
        outputs.append((a, b, changes))
    a, b, first = outputs[0]
    c, d, second = outputs[1]
    # The ordinary comparison on the birth link interchanges the two recovered inputs.
    if route(h, [j], a, b)[:2] != (c, d):
        raise ArithmeticError("The two inputs do not share the same exterior")
    number = sum(h.fields[k] != 0 for k in path)
    return dict(address=(h.visits[j].left, h.visits[j].right), ends=sorted(positions),
                links=len(path), live=number, difference=abs(2*number-len(path)),
                undo=(sum(first)+sum(second))/36,
                peak=max((max(np.cumsum([0]+r)) for r in (first, second)))/18)


def summary(level):
    h = history(level)
    if replay(h) != (h.final, h.fields):
        raise ArithmeticError("Sharp replay disagreement")
    traces = [trace(h, j) for j in h.paths]
    changed = [r for r in traces if r["links"] > 1]
    return dict(level=level, lengths=dict(Counter(r["links"] for r in traces)),
                balanced=sum(not r["difference"] for r in traces),
                sharp=sum(r["live"] for r in traces)/2,
                mean=sum(r["links"] for r in traces)/4,
                sd=sqrt(sum(r["difference"]**2 for r in traces))/4,
                correction=sum(r["undo"] for r in traces),
                peak=float(max(r["peak"] for r in traces)),
                sample=max(traces, key=lambda x: x["links"]) if changed else traces[0])


def fixed_pair():
    """Clock control on the local strict orientation including the signed link."""
    edge = [(0, 1)]
    raw = law.primary((6, 0), edge, (0,))
    marked = {(w, f, t+((w[0],),)): z for (w, f, t), z in raw.items()}
    probabilities = []
    for state in (raw, marked):
        after = law.distribution(law.release(state, edge, 1))
        probabilities.append(sum(p for (w, _), p in after.items() if w[1] == 5))
    g = pi/4
    w = np.hypot(g, 1/24)
    return probabilities, .5+g*(np.sin(w)/w)**2/24


if __name__ == "__main__":
    for size in range(1, 5):
        print(summary(size), flush=True)
    print(archive.SLICE, length_bounds(archive.SLICE))
    print(fixed_pair())
