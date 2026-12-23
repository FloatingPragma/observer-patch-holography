"""Read the switched detector at home 29 on independent repeats of one booking."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from math import log
from pathlib import Path

import numpy as np
from scipy.special import rel_entr

from . import generate, interval, records, repeat

STREAMS = list(range(896, 2944))
CONFIRM = list(range(5000, 7048))
MIN_SLOPE = 0.149
OPENING_UPPER = 0.121961


def lower_probability(plus, n):
    """Lower endpoint from the upper-tail Chernoff inequality for a Bernoulli sum."""
    if not 0 <= plus <= n or n < 1:
        raise ValueError("invalid count")
    observed = plus / n
    lo, hi = 0.0, observed
    if plus:
        for _ in range(60):
            p = (lo + hi) / 2
            cost = n * (rel_entr(observed, p) + rel_entr(1 - observed, 1 - p))
            if cost > log(1000):
                lo = p
            else:
                hi = p
    return max(0.0, lo - 1e-12)


def score(original, root, trials, eps, *, confirm=False):
    streams = CONFIRM if confirm else STREAMS
    if set(trials) != set(streams):
        raise ValueError("incomplete trial list")
    digest, (info, tape, s) = records.panel.receive(original / "spindle", repeat.KEY)
    raw = (original / "spindle/manifest.json").read_bytes()
    if (
        sha256(raw).hexdigest() != records.pinned(records.replay)["spindle"]
        or digest != json.loads(raw)[repeat.KEY]
    ):
        raise ValueError("wrong booking")
    reference = interval.receiver(info, tape, s)
    y = []
    ledger = {}
    for stream in streams:
        row, signs = trials[stream]
        if len(signs) != 2 or not isinstance(signs[1], (bool, np.bool_)):
            raise ValueError("invalid reading")
        ledger[stream] = row
        y.append(bool(signs[1]))
    payload = (json.dumps(ledger, sort_keys=True, indent=2) + "\n").encode()
    (root / "manifest.json").write_bytes(payload)
    lower = lower_probability(sum(y), len(y))
    result = dict(
        booking=repeat.KEY,
        write=repeat.WRITE,
        home=repeat.HOMES[1],
        manifest=sha256(payload).hexdigest(),
        runs=len(y),
        plus=sum(y),
        reference=reference,
        lower=lower,
        epsilon=eps,
        upper_radians=(OPENING_UPPER + eps - lower) / MIN_SLOPE,
    )
    if confirm:
        from .tails import confirmation

        if eps > 234e-9:
            raise ValueError("outside probability allowance")
        result["fixed_tail"] = confirmation(len(y), sum(y))
    return result


def experiment(ldc, root, original, workers, eps, *, confirm=False):
    streams = CONFIRM if confirm else STREAMS
    with ProcessPoolExecutor(max_workers=workers) as pool:
        blocks = pool.map(
            repeat.audit,
            [
                (root, original, ldc / "docs/kernel", streams[j::workers])
                for j in range(workers)
            ],
        )
        trials = {s: v for block in blocks for s, v in block.items()}
    return score(original, root, trials, eps, confirm=confirm)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    for name in ("ldc", "root", "original", "results"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--workers", type=int, default=4)
    cli.add_argument("--existing", action="store_true")
    cli.add_argument("--confirm", action="store_true")
    opt = cli.parse_args()
    streams = CONFIRM if opt.confirm else STREAMS
    if not opt.existing:
        generate.settle(
            opt.ldc.resolve(),
            opt.root.resolve(),
            opt.workers,
            [f"{repeat.KEY}@{s}" for s in streams],
        )
    eps = json.loads(opt.results.read_bytes())["tolerance"]
    print(
        json.dumps(
            experiment(
                opt.ldc, opt.root, opt.original, opt.workers, eps, confirm=opt.confirm
            ),
            indent=2,
            allow_nan=False,
        )
    )
