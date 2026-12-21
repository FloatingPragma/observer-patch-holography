"""Retain every answer in two prescribed questions after matched arrival."""

from copy import deepcopy
from hashlib import sha256
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.stats import binom
from . import further
from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.receipts import same

PATH = Path(__file__).with_suffix(".json.gz")
RECEIPT = Path(__file__).with_suffix(".json")
SEED = 202612220131
N = 512


def ask(sim, op, rng):
    result, answers = sim.compare(op, rng)
    return [result["outcome"]] + [
        int(x["answer"] == "ready") if x["kind"] == "readiness" else int(x["answer"])
        for x in answers
    ]


def run():
    if not __debug__:
        raise RuntimeError("Use assertions")
    graph = law.graph()
    records = []
    summary = []
    for x in (0, 1):
        for prod in (1, -1):
            success = 0
            split = []
            for t in (1, -1):
                s = t * prod
                base, face, move, *_ = further.prepare(s, t, x, graph)
                rng = np.random.default_rng([SEED, x, s + 1, t + 1])
                series = []
                for _ in range(N):
                    sim = deepcopy(base)
                    a = ask(sim, face, rng)
                    b = ask(sim, move, rng)
                    hit = sim.load[5] == 1 + t
                    assert hit == (b[0] == "odd")
                    assert hit == bool(all(b[1:3]) and (x or a[0] == "released"))
                    series.append([a, b])
                records.append([x, s, t, series])
                split.append(sum(b[0] == "odd" for a, b in series))
                success += split[-1]
            spec = further.run(prod, 1, x, False, graph)
            p = spec["ready_at_1"] * spec["ready_at_5"]
            if not x:
                p *= spec["face_response"] if prod > 0 else 0.0
            lo, hi = map(int, binom.ppf([0.01 / 8, 1 - 0.01 / 8], 2 * N, p))
            assert lo <= success <= hi
            summary.append(
                dict(
                    spare=x,
                    sign_product=prod,
                    hits=split,
                    total=success,
                    expected=2 * N * p,
                    prediction_interval=[lo, hi],
                )
            )
    raw = json.dumps(records, separators=(",", ":")).encode()
    if not PATH.exists():
        PATH.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(PATH.read_bytes()) == raw
    result = dict(
        seed=SEED, per_orientation=N, sha256=sha256(raw).hexdigest(), groups=summary
    )
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(result, indent=1) + "\n")
    assert same(result, json.loads(RECEIPT.read_text()))
    return result


if __name__ == "__main__":
    print(run())
