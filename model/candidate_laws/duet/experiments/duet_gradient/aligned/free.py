"""Unsteered ordinary offers. Align the recorded work after every change."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import gzip
import json
from pathlib import Path
import sys
import numpy as np

from .law import Aligned
from .run import ORDER
from ..run import KINDS, OUT, SPARE, duet, publish, seal

SEED = [20261222, 237]
ARCHIVE = Path(__file__).with_name("free.gz")
ORDINARY = 0
SERVICE = 1
MARKED = 2


def release(job):
    row, trial = job
    load = np.ones(20, int)
    load[0], load[4] = (2, 0) if trial % 2 == 0 else (0, 2)
    sim = Aligned(load)
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2.fill(6)
    sim.reserve2[[0, 6]] += SPARE[row]
    sim.energy2 = sim.total()
    sim.check()
    sim.budget_check()
    rng = np.random.default_rng([*SEED, row, trial])
    pages = [bytearray() for _ in range(20)]
    publications = triples = 0
    marked = False
    active = False

    def ask(op, mode):
        homes = sim.actors(op)
        event, answers = sim.compare(op, rng)
        mask = sum(
            (a["answer"] == "ready") << i for i, a in enumerate(answers[: len(homes)])
        )
        tags = [int(a["answer"]) for a in answers[len(homes) :]]
        data = bytes(
            [
                mode,
                KINDS.index(op.kind),
                op.index,
                op.choice,
                mask,
                OUT.index(event["outcome"]),
                len(tags),
                *tags,
            ]
        )
        for h in homes:
            pages[h].extend(data)
        return event

    def approve(face):
        while True:
            status = ask(duet.Opportunity("face", face, 0), SERVICE)["outcome"]
            if status == "stable":
                return
            if status != "waiting":
                raise ValueError("Unexpected face release")

    while True:
        op = duet.proposal(rng, sim)
        sample = active and not {0, 6}.intersection(sim.actors(op))
        event = ask(op, MARKED if sample else ORDINARY)
        if event["before"] != event["after"]:
            active = publications == 0 and op.kind == "load" and op.index == 22
            marked |= active
            corrections = sim.clear(approve, ORDER)
            publications += 1
            triples += len(corrections)
            if active:
                assert sim.load[6] != 1 and np.all(
                    sim.reserve2[[h for h in range(20) if h not in (0, 6)]] == 6
                )
                assert np.max(abs(np.delete(sim.hands[:, :3], [0, 6], axis=0))) < 1e-10
                assert sim.divergence[6] @ sim.work == row * sim.parts
        if event["outcome"] == "strict":
            break
    seal(sim)
    copies = publish(pages)
    # Recover the eligible personal answers from delivered participant books.
    # The digest also commits the unscored contacts and all service attempts.
    digest = sha256()
    words = []
    for h in range(20):
        data = copies[h]
        digest.update(len(data).to_bytes(4, "little"))
        digest.update(data)
        replies = bytearray()
        pos = 0
        while pos < len(data):
            mode, kind, index, choice, mask, _, size = data[pos : pos + 7]
            pos += 7 + size
            if mode == MARKED:
                homes = sim.actors(duet.Opportunity(KINDS[kind], index, choice))
                assert not {0, 6}.intersection(homes)
                replies.append((mask >> homes.index(h)) & 1)
        assert pos == len(data)
        words.append(
            [
                len(replies),
                np.packbits(np.frombuffer(replies, np.uint8)).tobytes().hex(),
            ]
        )
    return [int(marked), words, digest.hexdigest(), publications, triples]


def save(workers, path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    jobs = [(j, i) for i in range(512) for j in range(4)]
    with ProcessPoolExecutor(workers) as pool:
        out = json.dumps(list(pool.map(release, jobs)), separators=(",", ":")).encode()
    if path.exists():
        if gzip.decompress(path.read_bytes()) != out:
            raise ValueError("Different records")
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as f:
            f.write(gzip.compress(out, mtime=0))
    print(len(out), sha256(out).hexdigest())


if __name__ == "__main__":
    save(int(sys.argv[1]), *map(Path, sys.argv[2:]))
