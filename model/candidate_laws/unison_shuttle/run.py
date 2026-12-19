"""Real Collider runs, through all commitments and a full alternative legal replay."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from functools import partial
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

from ..unison import versions
from ..unison_spindle import trial_booking as booking
from ..unison_spindle.causal_clock import replies
from ..unison_spindle.electric_response.run import SEEDS
from . import law

HERE = Path(__file__).parent
POLARITY = {"quiet": 0, "plus": 1, "minus": -1}


def one(args, instrument=None):
    kernel, target, level, seed, policy, setting, exchange, stream, continuation = args
    key = f"{policy}/L{level}-{seed}/{setting}"
    polarity = 0 if exchange is not None or setting in ("a", "b") else POLARITY[setting]
    if instrument is not None and policy != "shuttle":
        raise ValueError("extra measurements require Shuttle")
    probes = [
        None if instrument is None else instrument(seed, setting) for _ in range(2)
    ]
    if policy == "shuttle":
        result = law.settle(
            level,
            seed,
            kernel,
            polarity,
            exchange=exchange,
            meter_stream=stream,
            continuation=continuation,
            probe=probes[0],
        )
    elif policy == "spindle":
        setup = law.Experiment(False, polarity) if polarity else None
        result = law.spindle.settle(level, seed, kernel, experiment=setup)
    else:
        raise ValueError(policy)
    log, tape, book = result
    versions.audit(log, tape, book)
    other = law.simulate(
        level,
        seed,
        polarity,
        fixed=policy == "spindle",
        late=True,
        exchange=exchange,
        meter_stream=stream,
        continuation=continuation,
        probe=probes[1],
    )
    if other[0] != log:
        raise ValueError("transaction or consent disagreement")
    for original, check in zip(result[1:], other[1:], strict=True):
        if original.keys() != check.keys():
            raise ValueError("column disagreement")
        for k in original:
            np.testing.assert_array_equal(original[k], check[k], strict=True)
    folder = target / key
    folder.mkdir(parents=True, exist_ok=False)
    (folder / "home.json").write_text(
        json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
    )
    np.savez_compressed(folder / "pass.npz", **tape)
    np.savez_compressed(folder / "versions.npz", **book)
    if instrument is not None:
        reports, replay = [p.reports() for p in probes]
        assert reports.keys() == replay.keys()
        for k in reports:
            np.testing.assert_array_equal(reports[k], replay[k], strict=True)
        np.savez_compressed(folder / "counts.npz", **reports)
    print(key, log["passes"], flush=True)
    return key, dict(
        writes=log["passes"],
        strict=log["strict_repairs"],
        files={f: booking.digest(folder / f) for f in booking.FILES},
    )


def run(
    repo,
    target,
    starts,
    policies=("shuttle", "spindle"),
    settings=tuple(POLARITY),
    *,
    interventions=None,
    fresh_meters=None,
    continuations=None,
    instrument=None,
):
    if continuations is not None and (
        policies != ("shuttle",)
        or interventions is not None
        or fresh_meters is not None
        or set(settings) != set(continuations)
    ):
        raise ValueError("invalid continuation panel")
    target.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        path = replies.KERNEL_FILE
        source = subprocess.check_output(
            ["git", "-C", repo, "show", booking.KERNEL + ":" + path]
        )
        if sha256(source).hexdigest() != replies.KERNEL_HASH:
            raise ValueError("wrong kernel")
        (root / path).parent.mkdir(parents=True)
        (root / path).write_bytes(source)
        (root / "package.json").write_text('{"type":"module"}')
        jobs = [
            (
                root,
                target,
                lvl,
                seed,
                policy,
                setting,
                None,
                None,
                None if continuations is None else continuations[setting],
            )
            for lvl, seed in starts
            for setting in settings
            for policy in policies
        ]
        if interventions is not None:
            jobs = [
                (
                    root,
                    target,
                    lvl,
                    seed,
                    "shuttle",
                    setting,
                    exchange,
                    None if fresh_meters is None else fresh_meters[setting],
                    None,
                )
                for lvl, seed, setting, exchange in interventions
            ]
        with ProcessPoolExecutor(max_workers=4) as pool:
            cases = dict(pool.map(partial(one, instrument=instrument), jobs))
    meta = dict(
        collider=booking.KERNEL,
        kernel_sha256=replies.KERNEL_HASH,
        numpy=np.__version__,
        plan=booking.digest(HERE / "PLAN.md"),
        cases=cases,
    )
    if interventions is not None:
        meta["relay_plan"] = booking.digest(HERE / "relay" / "PLAN.md")
        meta["interventions"] = interventions
    if fresh_meters is not None:
        meta["pulse_plan"] = booking.digest(HERE / "pulse" / "PLAN.md")
        meta["fresh_meters"] = fresh_meters
    if continuations is not None:
        meta["twins_plan"] = booking.digest(HERE / "twins" / "PLAN.md")
        meta["continuations"] = continuations
    if instrument is not None:
        meta["instrument"] = instrument.__module__ + "." + instrument.__name__
        meta["measurements"] = {
            key: booking.digest(target / key / "counts.npz") for key in cases
        }
    (target / "manifest.json").write_text(json.dumps(meta, indent=1) + "\n")


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]), [(2, s) for s in SEEDS])
