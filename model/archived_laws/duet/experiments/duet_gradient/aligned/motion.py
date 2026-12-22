"""A matched release with no direction chosen by the controller."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import gzip
import json
from pathlib import Path
import sys

import numpy as np

from .law import Aligned
from .run import ORDER
from ..run import duet, publish, seal, KINDS, OUT

ARCHIVE = Path(__file__).with_name("motion.gz")
SEED = [20261222, 238]
PAYMENT = 72
METER = 64
SIZE = (1024, 1024, 128, 128)


def opening(arm, trial):
    load = np.ones(20, int)
    load[5], load[19] = (2, 0) if trial % 2 == 0 else (0, 2)
    sim = Aligned(load)
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2.fill(6)
    sim.reserve2[[5, 1, 15]] += 1
    sim.reserve2[6 if arm in (1, 2) else 0] += PAYMENT
    sim.energy2 = sim.total()
    sim.check()
    sim.budget_check()
    return sim


def release(job):
    arm, trial = job
    rng = np.random.default_rng([*SEED, arm, trial])
    sim = opening(arm, trial)
    pages = [bytearray() for _ in range(20)]

    def ask(op, stage):
        homes = sim.actors(op)
        event, ans = sim.compare(op, rng)
        mask = sum(
            (a["answer"] == "ready") << k for k, a in enumerate(ans[: len(homes)])
        )
        tags = [int(a["answer"]) for a in ans[len(homes) :]]
        data = bytes(
            [
                stage,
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

    def request(kind, e, bit, target):
        while True:
            result = ask(duet.Opportunity(kind, e, bit), 0)["outcome"]
            if result != "waiting":
                if result != target:
                    raise ValueError(f"Expected {target}, got {result}")
                return

    def clear():
        sim.clear(lambda i: request("face", i, 0, "stable"), ORDER)

    if arm < 2:
        for _ in range(PAYMENT):
            request("reserve", 22, arm, "transferred")
    clear()
    for _ in range(METER):
        ask(duet.Opportunity("face", 5, 0), 1)

    while True:
        op = duet.proposal(rng, sim)
        row = ask(op, 2)
        if row["before"] != row["after"]:
            break
    clear()
    # Close all other endings too. Even a reversed move paid its writing bill.
    if row["outcome"] == "odd":
        assert op.index in (5, 21)
        request("load", op.index, 1 - op.choice, "odd")
        clear()
    elif row["outcome"] == "transferred":
        request("reserve", op.index, 1 - op.choice, "transferred")
        clear()
    else:
        assert row["outcome"] == "strict"
    if row["outcome"] != "strict":
        request("load", 8, 0, "strict")
        clear()
    seal(sim)
    sim.budget_check()
    copies = publish(pages)
    # The last ordinary question changed the inventory. Any earlier odd
    # approval held the sign. Decode the question from participant records.
    meters = set()
    ending = set()
    digest = sha256()
    for h in range(20):
        page = copies[h]
        digest.update(len(page).to_bytes(4, "little"))
        digest.update(page)
        pos = 0
        word = bytearray()
        while pos < len(page):
            stage, _, index, _, mask, out, n = page[pos : pos + 7]
            pos += 7 + n
            if stage == 1:
                word.append(mask)
            if stage == 2 and OUT[out] in ("strict", "odd", "transferred"):
                # Only a move has a receiving single with work and phase tags.
                if OUT[out] == "odd" and n == 0:
                    continue
                ending.add((index, out))
        assert pos == len(page)
        if word:
            meters.add(word.hex())
    assert len(ending) == len(meters) == 1
    index, out = ending.pop()
    assert index == op.index and OUT[out] == row["outcome"]
    return [meters.pop(), index, OUT[out], digest.hexdigest()]


def save(workers, path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    jobs = [(j, i) for j, n in enumerate(SIZE) for i in range(n)]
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
