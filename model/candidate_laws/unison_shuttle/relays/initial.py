"""Verify the opening loads and margins of the actual steering decisions.

From the repository root, verify the saved arrays and receipts with

    python -m model.candidate_laws.unison_shuttle.relays.initial \\
        ../runs/shuttle-L3-{717002,818010,919006,1020040,1130007}

Add --write to regenerate initial.npz and initial.json from both deliveries.
Each margin is the highest priority minus the runner-up at the isolated home,
including the third outlet even when neither selected spoke wins.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ...chime import sphere
from ..transit import surveys
from . import audit, audit_exit, exit as exits

HERE = Path(__file__).parent
RECEIVERS = (0, 1279)


def margins(info, tape, data):
    _, adjacent, near, _ = audit_exit.geometry(info["faces"])
    T = info["passes"]
    code = sphere._codes(info).reshape(len(adjacent), T, 3)
    signed = (code[:, :, -1] // 3 % 3).astype(np.int8) - 1
    top = []
    pair = []
    checked = []
    for t, i, q, a, b, winner in zip(
        *(data[name] for name in ("t", "i", "q", "a", "b", "winner")), strict=True
    ):
        # The report on label t drives the order on t+1.
        assert 2 <= t < T and signed[i, t - 1] == q and abs(q) == 1
        assert not signed[near[i], t - 1].any()
        priority = {}
        for j, e in adjacent[i].items():
            orientation = int(q) if i < j else -int(q)
            priority[e] = float(orientation * tape["close"][t - 1, e] - 0.5)
        assert a < b and a in priority and b in priority
        order = [adjacent[i][j] for j in tape["lab"][t, i]]
        scores = [priority[e] for e in order]
        checked.append(scores)
        assert scores == sorted(priority.values(), reverse=True)
        decision = 0
        if scores[0] > 0:
            gap = scores[0] - scores[1]
            if not gap > 0:
                raise ValueError(f"positive priority tie at label {t}, home {i}")
            top.append(gap)
            if order[0] in (a, b):
                decision = 1 if order[0] == a else -1
                pair.append(gap)
        assert winner == decision
    return dict(
        selected=len(checked),
        positive=len(top),
        positive_pair=len(pair),
        positive_third=len(top) - len(pair),
        positive_ties=0,
        minimum_margin=min(top, default=None),
        minimum_pair_margin=min(pair, default=None),
        priorities=sha256(np.asarray(checked, dtype="<f8").tobytes()).hexdigest(),
    )


def inspect(job):
    root, seed, pin, receiver = job
    info, tape, digest = surveys.open_survey(root, receiver)
    frozen = json.loads((HERE / "exits.json").read_bytes())["histories"][seed]
    assert (
        digest
        == frozen["manifest"]
        == sha256((pin / "manifest.json").read_bytes()).hexdigest()
    )
    loads = np.asarray(info["initial_loads"], dtype=np.int8)
    assert loads.shape == (1280,) and loads.sum() == 1280
    opening = sphere._codes(info).reshape(len(loads), -1)[:, 0] // 27
    np.testing.assert_array_equal(loads, opening)
    with np.load(HERE / (seed + "-exit.npz"), allow_pickle=False) as table:
        data = dict(table)
    assert exits.digest(data) == frozen["digest"]
    result = dict(
        manifest=digest,
        loads=sha256(loads.tobytes()).hexdigest(),
        **margins(info, tape, data),
    )
    print(
        seed,
        receiver,
        result["positive"],
        result["minimum_margin"],
        file=sys.stderr,
        flush=True,
    )
    return loads, result


def run(roots):
    jobs = [
        (root, key.split("-")[1].split("/")[0], pin, h)
        for root, (key, pin) in zip(roots, audit.PINS, strict=True)
        for h in RECEIVERS
    ]
    arrays, rows = {}, {}
    with ProcessPoolExecutor(2) as pool:
        for (_, seed, _, h), (loads, row) in zip(
            jobs, pool.map(inspect, jobs), strict=True
        ):
            if h == 0:
                arrays[seed] = loads
                rows[seed] = row
            else:
                np.testing.assert_array_equal(arrays[seed], loads)
                assert rows[seed] == row
    return arrays, dict(
        receivers=list(RECEIVERS),
        exits=sha256((HERE / "exits.json").read_bytes()).hexdigest(),
        histories=rows,
    )


def verify(arrays, report):
    assert json.loads((HERE / "initial.json").read_bytes()) == report
    with np.load(HERE / "initial.npz", allow_pickle=False) as saved:
        assert set(saved) == set(arrays)
        for seed, loads in arrays.items():
            assert saved[seed].dtype == np.int8
            np.testing.assert_array_equal(saved[seed], loads)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("roots", nargs=5, type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    arrays, report = run(args.roots)
    if args.write:
        np.savez_compressed(HERE / "initial.npz", **arrays)
        (HERE / "initial.json").write_text(
            json.dumps(report, indent=1, allow_nan=False) + "\n"
        )
    verify(arrays, report)
