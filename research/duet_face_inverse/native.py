"""Fresh archived Duet Cycle detector streams. Keep raw records outside Git."""
from copy import deepcopy
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

from model.candidate_laws.duet.experiments.duet_cycle.face import execute as ex
from .design import DRAWS, PAID, STOPS, TRIALS, check
from .separate import archived


def encode(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()


def save(path, obj):
    raw = encode(obj)
    with path.open("xb") as f:
        f.write(gzip.compress(raw, mtime=0) if path.suffix == ".gz" else raw)
    return sha256(raw).hexdigest()


def stream(j, i, h, n):
    return np.random.default_rng([20261222, 139900, j, i, h, n])


def opening(i, reference):
    sim, record = ex.prepare(np.random.default_rng([20261222, 224, i]))
    check(encode(record) == encode({k:reference[k] for k in ("edges","contacts","moves")}),
          "preparation mismatch")
    ex.seal(sim)
    return sim, record


def histogram(raw, n):
    check(len(raw) == n and max(raw) < 40, "incorrect trial stream")
    return dict(counts=np.bincount(np.frombuffer(raw, np.uint8), minlength=40).tolist(),
                digest=sha256(raw).hexdigest())


def survey(folder, i, sim):
    reports = []
    for h in range(5):
        sim.debit(0, h)
        distributions = ex.response(sim, h, STOPS)
        for n, size in zip(STOPS, DRAWS, strict=True):
            rng = stream(1, i, h, n)
            block = 2**18
            raw = b"".join(rng.choice(40, min(block, size-start), p=distributions[n])
                           .astype(np.uint8).tobytes() for start in range(0, size, block))
            with (folder/f"neutral-{i}-{h}-{n}").open("xb") as f:
                f.write(raw)
            reports.append(dict(home=h, stop=n, **histogram(raw, size)))
        sim.deposit(raw[-1] % 20)
        ex.seal(sim)
    return reports


def public(reports):
    books = [encode([r["counts"][h] for r in reports if r["home"] == h])
             for h in range(20)]
    received = ex.publish(books)
    return dict(homes=list(range(5)), stops=list(STOPS), draws=list(DRAWS),
                counts=[json.loads(received[h]) for h in range(5)])


def paid(sim, i, h, n):
    sim = deepcopy(sim)
    rng = stream(3, i, h, n)
    delivery = ex.transfer(sim, 5, h, rng)
    start = sim.reserve2.copy()
    outcomes, bills = bytearray(), bytearray()
    for trial in range(TRIALS):
        sim.debit(1, h)
        if trial == 0:
            probability = ex.response(sim, h, [n])[n]
        hit = int(rng.choice(40, p=probability))
        sim.deposit(hit % 20)
        outcomes.append(hit)
        bills.extend(ex.transfer(sim, hit % 20, h, rng))
        ex.seal(sim)
        check(np.array_equal(start, sim.reserve2), "unclosed payment")
    return [delivery.hex(), outcomes.hex(), bills.hex()]


def confirm(sim, i):
    ready = []
    for j in range(12):
        rng = stream(2, i, j, 0)
        op = ex.duet.Opportunity("face", j, 0)
        ready.append(bytes(ex.face(sim, op, rng) for _ in range(TRIALS)).hex())
    ex.seal(sim)
    return dict(ready=ready, paid=[paid(sim, i, h, n)
                                  for h,n in product(range(5, 20), PAID)])


def run(folder):
    check(__debug__ and TRIALS == ex.TRIALS and PAID == ex.STOPS, "native settings")
    folder.mkdir()
    sims = []
    predictions = []
    for i, ref in enumerate(archived()):
        try:
            sim, record = opening(i, ref)
        except Exception as exc:
            save(folder/f"failure-{i}.json", dict(error=repr(exc)))
            raise
        sims.append(sim)
        save(folder/f"opening-{i}.json", record)
        reports = survey(folder, i, sim)
        save(folder/f"survey-{i}.json", reports)
        # One fresh reader per anonymous table. No filename or run index.
        output = subprocess.check_output(
            [sys.executable, "-B", "-m", "research.duet_face_inverse.reader"],
            input=encode(public(reports)))
        predictions.append(json.loads(output))
        print("Survey complete", i, flush=True)
    print("Predictions", save(folder/"sealed.json", predictions), flush=True)
    for i, sim in enumerate(sims):
        digest = save(folder/f"confirmation-{i}.gz", confirm(sim, i))
        print("Confirmation", i, digest, flush=True)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
