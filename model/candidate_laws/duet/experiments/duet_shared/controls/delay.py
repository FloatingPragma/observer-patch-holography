"""A receiver may hold the half for a fixed number of its own ready load marks."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as duet

from .. import candidate, flight
from ..echo_clocks import FACE, HOLDER, negative_binomial

LOCK = 32
DEADLINE = 24
REQUESTS = 48
NAME = "delayed_receiver"


class Receiver(candidate.SharedRepair):
    """External delay control on a one-half Duet Shared experiment."""

    def __init__(self, origin, seed):
        super().__init__(np.ones(20, int), *flight.layout())
        self.reserve2.fill(6)
        self.reserve2[origin] += 1
        self.energy2 = self.total()
        self.hands[:] = np.eye(5)[4]
        self.remaining = [0] * 20
        self.coins = [np.random.default_rng([seed, h, 91]) for h in range(20)]
        self.check()

    def apply(self, opportunity):
        if opportunity.kind == "reserve":
            donor = self.actors(opportunity)[opportunity.choice]
            if self.remaining[donor]:
                assert self.reserve2[donor] == 7
                before = self.snapshot(opportunity)
                self.check()
                return dict(
                    kind="reserve",
                    index=opportunity.index,
                    choice=opportunity.choice,
                    before=before,
                    after=before,
                    outcome="held",
                )
        return super().apply(opportunity)

    def offer(self, op, rng):
        packet, answers = super().compare(op, rng)
        symbol = None
        if op.kind == "load":
            for ans in answers:
                h = ans["home"]
                if self.remaining[h] and ans["answer"] == "ready":
                    self.remaining[h] -= 1
        if packet["outcome"] == "transferred":
            receiver = self.actors(op)[1 - op.choice]
            symbol = int(self.coins[receiver].integers(2))
            self.remaining[receiver] = symbol * LOCK
        return packet, answers, symbol


def first_return(links, home, deadline=DEADLINE):
    """Early-receipt probabilities from bare contacts and the two clock laws.

    The first holder sees a specified bit. All later intervening homes draw
    their bits independently. No route or earlier payment to this sender
    is used in predicting the first return.
    """
    if deadline < 1 or home not in range(len(links)):
        raise ValueError("Check deadline and home")
    ids = [i for i in range(len(links)) if i != home]
    transition = np.zeros((len(links), len(links)))
    for i, homes in enumerate(links):
        transition[i, list(homes)] = 1 / len(homes)
    reduced = transition[np.ix_(ids, ids)]
    exit_to_home = transition[ids, home]
    free = negative_binomial(deadline - 1, 1, FACE)
    waiting = negative_binomial(deadline - 1, LOCK, FACE / HOLDER)
    slow = np.convolve(waiting, free)[:deadline]
    average = (free + slow) / 2
    # continuation[j,h] starts after h's next departure, before the next
    # holder draws its bit. Solve the zero-count cycles at each degree.
    continuation = np.zeros((deadline, len(ids)))
    lhs = np.eye(len(ids)) - average[0] * reduced
    for j in range(deadline):
        rhs = (
            exit_to_home
            if j == 0
            else reduced @ (average[1 : j + 1] @ continuation[:j][::-1])
        )
        continuation[j] = np.linalg.solve(lhs, rhs)
    return {
        i: [
            float(np.convolve(f, continuation[:, k])[:deadline].sum())
            for f in (free, slow)
        ]
        for k, i in enumerate(ids)
        if i in links[home]
    }


def release(args):
    folder, seed = args
    origin = (0, 13)[seed % 2]
    law = Receiver(origin, seed)
    rng = np.random.default_rng(seed)
    rows = []
    deadlines = {}
    faces = [0] * 20
    paid = 0
    for _ in range(120000):
        op = duet.proposal(rng, law)
        row, answers, bit = law.offer(op, rng)
        homes = list(law.actors(op))
        bits = [a["answer"] == "ready" for a in answers]
        rows.append(
            [
                op.kind,
                op.index,
                op.choice,
                homes,
                bits,
                [a["admitted"] for a in answers],
                row["before"]["reserve2"],
                row["after"]["reserve2"],
                row["outcome"],
                bit,
            ]
        )
        if op.kind == "face":
            for h, b in zip(homes, bits, strict=True):
                faces[h] += b
                if deadlines.get(h) == faces[h]:
                    del deadlines[h]
        if bit is not None:
            paid += 1
            payer = homes[op.choice]
            deadlines.pop(homes[1 - op.choice], None)
            if paid <= REQUESTS:
                assert payer not in deadlines
                deadlines[payer] = faces[payer] + DEADLINE
        if paid >= REQUESTS and not deadlines:
            break
    else:
        raise RuntimeError(f"Unfinished release {seed}")
    raw = flight.encode(rows)
    with (folder / NAME / f"{seed}.json.gz").open("xb") as f:
        f.write(gzip.compress(raw, compresslevel=3, mtime=0))
    return dict(
        law=NAME,
        seed=seed,
        origin=origin,
        contacts=len(rows),
        sha256=sha256(raw).hexdigest(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("clocks", type=Path)
    args = parser.parse_args()
    folder = args.directory
    (folder / NAME).mkdir(parents=True)
    links = json.loads(args.clocks.read_bytes())[candidate.NAME]["links"]
    predictions = {i: first_return(links, i) for i in range(20)}
    (folder / "forecast.json").write_bytes(flight.encode(predictions))
    print(predictions[0], flush=True)
    pins = {
        p.parent.name + "/" + p.name: sha256(p.read_bytes()).hexdigest()
        for p in [
            Path(__file__),
            Path(duet.__file__),
            Path(candidate.__file__),
            Path(__file__).parents[1] / "echo_clocks.py",
            args.clocks,
            folder / "forecast.json",
        ]
    }
    with ProcessPoolExecutor(max_workers=4) as pool:
        runs = list(
            pool.map(release, ((folder, s) for s in range(261005000, 261005064)))
        )
    (folder / "manifest.json").write_bytes(
        flight.encode(dict(pins=pins, runs=runs, numpy=np.__version__))
    )
    print(len(runs), sum(r["contacts"] for r in runs))
