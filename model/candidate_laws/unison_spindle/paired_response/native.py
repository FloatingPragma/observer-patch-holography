"""Independent check on two unmodified laws with the full Collider kernel."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import numpy as np

from ...unison_loom import archive_math, balance, law as loom
from ...unison_shuttle.archive_draws import Draws
from .. import clock, law, trial_booking
from ..electric_response.records import Panel
from .phase import compare, score
from .returns import project, intervals
from .run import HANDS, check_kernel

SEEDS = tuple(261002 + 1000 * k for k in range(16))


def settle(root, collider, seed, hand):
    folder = root / hand / "records" / f"L2-{seed}"
    subprocess.run(
        [
            "node",
            collider / "tools/unison.mjs",
            "run",
            hand,
            "2",
            str(seed),
            "--out",
            folder,
        ],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    info, tape, signs, receipts = loom.receive(folder)
    if (
        info["level"] != 2
        or len(info["faces"]) != 320
        or [r["receiver"] for r in receipts] != [0, 319]
    ):
        raise ValueError("Wrong sphere or receiver")
    log = json.loads((folder / "home.json").read_bytes())
    if log["seed"] != seed:
        raise ValueError("Wrong seed")
    # Python independently recomputes every integer service and stop.
    # Host BLAS differences need not preserve continuous links over long runs.
    again = law.settle(2, seed) if hand == "spindle" else loom.simulate(2, seed)
    if again[0] != log:
        raise ArithmeticError("Different load history")
    mismatch = again[2]["hand"][: len(signs)] != signs
    if mismatch[: clock.STOP].any():
        raise ArithmeticError("Host arithmetic changes a sign in the declared window")
    # Keep the host result, then replay ALL writes with the portable
    # link and stream arithmetic, including those outside the sign test.
    exchange, stream = HANDS[hand]
    with archive_math.arithmetic(collider / "docs/kernel"):
        portable = loom.simulate(
            2,
            seed,
            exchange=exchange,
            hand_stream=stream,
            draws=Draws(np.random.PCG64(seed)),
        )
    if portable[0] != log:
        raise ArithmeticError("Portable load history differs")
    for key, column in tape.items():
        np.testing.assert_array_equal(portable[1][key], column)
    with np.load(folder / "versions.npz", allow_pickle=False) as journal:
        if set(journal) != set(portable[2]):
            raise ValueError("Missing version columns")
        for key in journal:
            np.testing.assert_array_equal(portable[2][key], journal[key])
    print(hand, seed, len(signs), flush=True)
    return dict(
        files={
            f: sha256((folder / f).read_bytes()).hexdigest()
            for f in trial_booking.FILES
        },
        receipts=receipts,
        host_sign_differences=int(mismatch.sum()),
        first_difference=(
            int(np.nonzero(mismatch)[0][0]) + 1 if mismatch.any() else None
        ),
    )


def generate(root, collider, workers):
    check_kernel(collider)
    root.mkdir(parents=True, exist_ok=False)
    for hand in HANDS:
        base = root / hand
        (base / "records").mkdir(parents=True)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            jobs = {
                f"L2-{seed}": pool.submit(settle, root, collider, seed, hand)
                for seed in SEEDS
            }
            ledger = {key: future.result() for key, future in jobs.items()}
        (base / "manifest.json").write_bytes(
            (json.dumps(ledger, indent=2) + "\n").encode()
        )
        subprocess.run(["node", law.HERE / "delivery.mjs", collider, base], check=True)


def results(root):
    from .read import delivery

    for hand_id, hand in enumerate(HANDS):
        base = root / hand
        ledger = json.loads((base / "manifest.json").read_bytes())
        totals = {"vacancy": Counter(), "double": Counter()}
        rows = {}
        for seed in SEEDS:
            label = f"L2-{seed}"
            info, tape, signs = delivery(
                base / "records" / label, ledger[label], 2, seed
            )
            k, dst, marks, pred = compare(info, tape)
            p = Panel(info, tape, signs)
            D, _, flow, q, _, _, opening, *_ = balance.observations(info, tape, signs)
            # Locate the entering edge by its final marked home and transaction.
            t, e = np.nonzero(p.undisturbed())
            site = p.mesh.pair[e, (p.winner[t, e] * p.mark[t, e] < 0).astype(int)]
            lookup = dict(zip(zip(t, site), e, strict=True))
            if len(lookup) != len(t):
                raise ValueError("Duplicate arrival")
            rows[label] = {}
            for tag, m in (("vacancy", -1), ("double", 1)):
                keep = marks == m
                paths = list(zip(k[keep], dst[keep]))
                components = np.zeros_like(flow[:-1])
                for i, j in paths:
                    edge = lookup[i, j]
                    components[i, edge] = flow[i, edge]
                s = score(pred[keep], hand_id, signs[k[keep], dst[keep]])
                del s["other_source"]
                s.update(project(D, opening[1:], q[1:], components))
                totals[tag].update(s)
                rows[label][tag] = s
        for tag, s in totals.items():
            print(
                hand,
                tag,
                s["n"],
                intervals(s),
                *[s[c] for c in ("reverse", "omit", "other_hand")],
                flush=True,
            )
        (base / "report.json").write_bytes((json.dumps(rows, indent=2) + "\n").encode())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--collider", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.collider:
        generate(args.root, args.collider, args.workers)
    results(args.root)
