"""Guided destructive probe after every face has stopped paying."""

from concurrent.futures import ProcessPoolExecutor
from functools import cache
import gzip
from itertools import pairwise
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.loop import move
from model.candidate_laws.duet.openwave.writer import paths

HERE = Path(__file__).parent
ARCHIVE = HERE / "terminal.json.gz"
X, Y = 8, 18
SEED = 202612220006


@cache
def selected():
    results = []
    for writer, settled in [((2, 3, 4, 0), (2, 1, 0)), ((6, 15), (6, 15)), ((), ())]:
        field = paths.field(settled)
        examples = {}
        for p, _ in sorted(paths.routes(X, Y), key=lambda a: (len(a[0]), a[0])):
            score = sum(field.get(e, 0) * g for e, g in paths.field(p).items())
            examples.setdefault(score, p)
        if not writer:
            examples = {0: (X, Y), 1: (8, 3, 4, 0, 6, 15, 5, 19, 9, Y)}
        results.extend((writer, p) for p in examples.values())
    return results


@cache
def sweep(faces, source, target):
    # Ask all twelve faces in a chain ending at the launch home.
    def visit(word):
        if len(word) == 12:
            return word if target in faces[word[-1]] else None
        for i, f in enumerate(faces):
            if i in word:
                continue
            if word and not set(f).intersection(faces[word[-1]]):
                continue
            if not word and source not in f:
                continue
            out = visit(word + (i,))
            if out is not None:
                return out
        return None

    result = visit(())
    assert result is not None
    return result


def experiment(settings):
    i, sign = settings
    writer, probe = selected()[i]
    load = np.ones(20, int)
    if writer:
        load[writer[0]] += 1
        load[writer[-1]] -= 1
    load[X] += sign
    load[Y] -= sign
    sim = law.ExponentialRepair(load, *law.graph())
    sim.hands[:] = np.eye(5)[4]
    sim.energy2 = sim.total()
    rng = np.random.default_rng([SEED, i, int(sign < 0)])
    rows = []
    ticks = [0] * 20
    versions = [0] * 20
    bank = [set() for _ in range(20)]

    def ask(op, stage):
        homes = list(sim.actors(op))
        masks = []
        while True:
            rec, replies = sim.compare(op, rng)
            mask = 0
            for k, h in enumerate(homes):
                q = replies[k]
                assert q["kind"] == "readiness" and q["home"] == h
                bit = int(q["answer"] == "ready")
                mask |= bit << k
                ticks[h] += bit
                versions[h] += 1
            masks.append(mask)
            if rec["outcome"] != "waiting":
                break
        for h in homes:
            bank[h].add(len(rows))
        rows.append(
            [
                stage,
                homes,
                op.index,
                op.choice,
                bytes(masks).hex(),
                [versions[h] for h in homes],
                [ticks[h] for h in homes],
                rec["before"]["reserve2"],
                rec["after"]["reserve2"],
                [r["answer"] for r in replies[len(homes) :]],
                rec["outcome"],
            ]
        )
        return rec["outcome"]

    def carry(path, t, stage):
        for a, b in pairwise(path):
            assert sim.load[a] == 1 + t and sim.load[b] == 1 - t * int(b == path[-1])
            assert ask(move(sim, a, b, t), stage) == (
                "strict" if b == path[-1] else "odd"
            )

    def relax(source, target, stage):
        while True:
            changed = False
            for j in sweep(tuple(sim.face_homes), source, target):
                outcome = ask(law.Opportunity("face", j, 0), stage)
                assert outcome in ("stable", "released")
                changed |= outcome == "released"
            if not changed:
                return
            source = target

    carry(writer, 1, "writer")
    relax(writer[-1] if writer else 0, X, "before")
    carry(probe, sign, "probe")
    relax(Y, Y, "after")
    sim.budget_check()
    assert np.all(sim.load == 1) and np.max(abs(sim.cycles.T @ sim.electric)) <= 2
    adj = paths.graph()
    bound = int(law.sphere._flood(adj)["latest_seal_version"])
    assert law.sphere._consent(sim.load, np.array(adj).T, bound) == 0
    for _ in range(bound):
        bank = [s.union(*(bank[j] for j in adj[h])) for h, s in enumerate(bank)]
    assert all(len(s) == len(rows) for s in bank)
    return json.dumps(rows, default=lambda v: v.item(), separators=(",", ":")).encode()


def generate():
    with ProcessPoolExecutor(max_workers=2) as pool:
        trials = pool.map(
            experiment, [(i, t) for i in range(len(selected())) for t in (1, -1)]
        )
        return b"[" + b",".join(trials) + b"]"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    if "--generate" in sys.argv:
        new = generate()
        if not ARCHIVE.exists():
            ARCHIVE.write_bytes(gzip.compress(new, mtime=0))
        assert gzip.decompress(ARCHIVE.read_bytes()) == new
        print(sha256(new).hexdigest())
