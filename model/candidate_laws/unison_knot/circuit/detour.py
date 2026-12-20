"""One travelling single, two lengths and one read on Knot."""

from hashlib import sha256
import json
from pathlib import Path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

import numpy as np
from ...chime import memory, sphere
from ...unison_reply import packet
from .. import law, runs

HERE = Path(__file__).parent
BOOK, DATA = HERE / "detour_receipts.json", HERE / "detour.npz"
SEED = 202612657
ARMS = ("short", "long")
SHORT = [0, 1, 2, 3, 4, 0]
LONG = [0, 1, 2, 3, 8, 17, 7, 16, 6, 0]
TRACK = set(SHORT + LONG)
BALLOT = [1, 3, 17, 16, 0, 2, 4, 8, 7, 6]


def contacts():
    faces = sphere.sphere(0).tolist()
    slots = memory.chart(dict(faces=faces))[2]
    edges = {}
    for i, row in enumerate(sphere.adjacency(faces)):
        for j, e in zip(row, slots[i], strict=True):
            if i < j:
                edges[e] = (i, j)
    return tuple(edges[e] for e in range(30))


class Opening:
    def __init__(self, name):
        if name not in ARMS:
            raise ValueError("unknown preparation")
        self.long = name == "long"
        self.base = np.random.default_rng(SEED)
        self.first = True

    def source(self, seed):
        if seed == SEED:
            return self
        if seed == [SEED, 638]:
            return np.random.default_rng(seed)
        raise ValueError("unknown stream")

    def integers(self, top, *, size):
        if (top, size) != (7, 20):
            raise ValueError("opening")
        draws = np.ones(size, int)
        draws[list(TRACK - {0})] = 0
        draws[12] = 6
        return draws

    def permutation(self, n):
        return n - 1 - np.argsort(BALLOT + sorted(set(range(n)) - TRACK))

    def normal(self, *, size):
        x = self.base.normal(size=size)
        if size != (2, 30) or not self.first:
            return x
        self.first = False
        winner = {
            tuple(sorted([a, b])): b
            for path in (SHORT, LONG)
            for a, b in zip(path, path[1:])
        }
        if self.long:
            winner[3, 4] = 3
        for e, pair in enumerate(contacts()):
            high = 12 if 12 in pair else winner.get(pair)
            if len(set(pair) & TRACK) == 1:
                (high,) = set(pair) - TRACK
            if high is None:
                high = pair[int(x[0, e] < x[1, e])]
            sign = 1 if high == pair[0] else -1
            x[0, e] = x[1, e] + sign * 2 * np.pi * np.sqrt(2)
        return x


def pins():
    return dict(
        prior=runs.pins(),
        files={
            k: packet.digest(HERE / k)
            for k in (
                "DETOUR_PLAN.md",
                "detour.py",
                "../runs.py",
                "../../chime/memory.py",
                "../../chime/delivery.py",
                "../../unison/observer.py",
                "../../unison/candidate.py",
                "../../unison_thread/law.py",
                "../../unison_reply/packet.py",
            )
        },
    )


def settle(base, name):
    actual = law.settle(0, SEED, base, source=Opening(name).source)
    late = law.simulate(0, SEED, late=True, source=Opening(name).source)
    full = packet.full_digest(actual)
    if actual[0] != late[0] or packet.full_digest(late) != full:
        raise ValueError("service order")
    law.audit(*actual)
    info, tape, hand, first = law.deliver(*actual, 0)
    seals = [first]
    for home in range(1, 20):
        other, readings, signs, seal = law.deliver(*actual, home)
        if info != other or tape.keys() != readings.keys():
            raise ValueError("disagreement")
        np.testing.assert_array_equal(hand, signs, strict=True)
        for k in tape:
            np.testing.assert_array_equal(tape[k], readings[k], strict=True)
        seals.append(seal)
    book = actual[2]
    terminal = book["hand"][book["seal"] - 1, np.arange(20)]
    row = dict(
        law=actual[0]["law"],
        info=info,
        full=full,
        seals=seals,
        terminal=terminal.tolist(),
    )
    runs.verify(row, tape, hand)
    return row, dict(hand=hand, **tape)


def generate(repo):
    meta = pins()
    cases, arrays = {}, {}
    # Same pinned kernel as Knot. Keep the transient copy inside this directory.
    run = packet.run
    code = check_output(
        ["git", "-C", repo, "show", run.booking.KERNEL + ":" + run.KERNEL_FILE]
    )
    if sha256(code).hexdigest() != run.KERNEL_HASH:
        raise ValueError("unexpected kernel")
    with TemporaryDirectory(dir=HERE) as folder:
        base = Path(folder)
        (base / run.KERNEL_FILE).parent.mkdir(parents=True)
        (base / run.KERNEL_FILE).write_bytes(code)
        (base / "package.json").write_text('{"type":"module"}')
        for name in ARMS:
            row, tape = settle(base, name)
            cases[name] = row
            arrays.update({name + "_" + k: v for k, v in tape.items()})
    if meta != pins():
        raise ValueError("inputs changed")
    packet.save(BOOK, DATA, dict(**meta, cases=cases), arrays)
    print({name: row["info"]["passes"] for name, row in cases.items()})


def load():
    header = json.loads(BOOK.read_bytes())
    cases = header.pop("cases")
    if header != dict(**pins(), file=packet.digest(DATA)) or tuple(cases) != ARMS:
        raise ValueError("receipts")
    with np.load(DATA, allow_pickle=False) as data:
        for name, row in cases.items():
            if row["law"] != law.LAW:
                raise ValueError("law")
            tape = {
                k[len(name) + 1 :]: data[k]
                for k in data.files
                if k.startswith(name + "_")
            }
            h = tape.pop("hand")
            runs.verify(row, tape, h)
            yield name, (row["info"], tape, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
