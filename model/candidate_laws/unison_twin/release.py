"""Prescribed returns with independent reversals and unassisted controls."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path
import json
import sys
import zipfile

import numpy as np
from ..unison_carry.release import predict
from ..unison_induction.law import collider, KERNEL
from ..unison_induction.records import require
from ..unison_induction.release import pack, restore
from .law import settle, receive
from .routes import Trip

CASES = (
    [
        ("ballot", "pentagon"),
        ("ballot", "rest"),
        ("ports", "pentagon"),
        ("ports", "rest"),
        ("ports", "omit"),
    ]
    + [("ports", side + str(k)) for side in ("out", "back") for k in range(1, 5)]
    + [("ballot", "wild"), ("ports", "wild")]
)
N = 384


def forecast(order, case):
    """Fixed before decoding signs. Empty relay fields mean no complete stay scored."""
    if case == "rest":
        return [2, 2]
    if case == "pentagon":
        return [2, 4] if order == "ballot" else [8, 3]
    if case == "omit":
        return [1, 1]
    require(case in [s + str(k) for s in ("out", "back") for k in range(1, 5)], "case")
    span = 3 * int(case[-1])
    return [span + 1, span - 1, span - 1]


def read(sample, arm, case):
    trip = Trip(case)
    a = trip.origin
    d = receive(sample, arm, (0, 1, trip.vacancy))
    lab, codes = d["lab"], d["codes"]
    initial = np.ones(20, int)
    initial[a], initial[trip.vacancy] = 2, 0
    require(
        np.array_equal(initial, d["loads"][0]) and lab[0, a, 4] == 1 and not lab[:, :, 5].any(),
        "launch",
    )
    (t, h), carry = predict(codes, lab[:, :, :3], -1)
    require(np.array_equal(lab[:, :, 6:9], carry), "carry")
    require(np.argwhere(d["hands"] > 0).tolist() == [[t, h]], "capture")
    old, other, new = codes // 27, codes // 9 % 3, codes // 3 % 3
    moving = (old == 2) & (new == 1) & (other == 1)
    holds = int(((old == 2) & (new == 2)).sum())
    masks = np.zeros_like(lab[:, :, 10:])
    masks[t, h, 2:4] = 1
    if a == h:
        masks[t, h, :2] = 1
    # The first departure has no relay. Follow each local arrival to the next departure.
    for i in range(20):
        onboard = False
        for u, s in np.argwhere(moving[:, i] | ((old[:, i] == 1) & (new[:, i] == 2))):
            if moving[u, i, s]:
                if onboard:
                    masks[u, i, 4 + 2 * s : 6 + 2 * s] = 1
                onboard = False
            else:
                onboard = True
    require(np.array_equal(abs(lab[:, :, 10:].astype(int)), masks), "clock stamps")
    if case == "wild":
        return [int(h), int(moving.sum()), holds, int(lab[t, h, 12]), int(lab[t, h, 13])]
    order = arm.split("_")[0]
    target = forecast(order, case)
    require(h == a and holds == target[1], "traveller route")
    require(
        3 * t + int(np.flatnonzero((old[t, h] == 2) & (other[t, h] == 0))[0]) == target[0],
        "home route",
    )
    readings = lab[t, h, 10:14].tolist()
    edges = sorted((int(i), int(lab[u, i, s])) for u, i, s in np.argwhere(moving))
    if len(target) == 3:
        require(edges == [(0, 1), (1, 0)] and moving[0, a, 0] and moving[t, 1 - a, 0], "echo")
        readings += lab[t, 1 - a, 14:16].tolist()
    elif case == "pentagon":
        require(edges == [(i, (i + 1) % 5) for i in range(5)], "ring")
    else:
        require(not edges, "unexpected release")
    return readings


def one(job):
    ld, out, i, basis, first, size = job
    order, case = CASES[i]
    arm = order + "_" + basis
    path = out / f"{order}-{case}-{basis}-{first}.zip"
    values = []
    with collider(ld) as forward, zipfile.ZipFile(path, "x", zipfile.ZIP_DEFLATED) as z:
        for seed in range(first, first + size):
            raw = pack(settle(seed, arm, Trip(case), forward))
            require(raw == pack(settle(seed, arm, Trip(case))), "independent replay")
            z.writestr(f"{seed}.npz", raw)
            values.append(read(restore(raw), arm, case))
    return path.name, sha256(path.read_bytes()).hexdigest(), values


def run(ld, out, workers):
    out.mkdir(exist_ok=False)
    plan = dict(
        law="Unison Twin",
        status="The final law remains open.",
        kernel=KERNEL,
        numpy=np.__version__,
        bookings={},
        forecasts={},
    )
    jobs = []
    for i, (order, case) in enumerate(CASES):
        n = N if case != "wild" else 32
        if case != "wild":
            plan["forecasts"][order + "-" + case] = forecast(order, case)
        for k, basis in enumerate("xy"):
            first = 30100000 + 2000 * i + 1000 * k
            plan["bookings"][f"{order}-{case}-{basis}"] = [first, n]
            jobs.extend((ld, out, i, basis, j, 32) for j in range(first, first + n, 32))
    (out / "plan.json").write_text(json.dumps(plan, indent=2) + "\n", encoding="utf8")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        info = list(pool.map(one, jobs))
    plan["files"] = {a: b for a, b, _ in info}
    groups = {}
    for path, _, values in info:
        groups.setdefault(path.rsplit("-", 1)[0], []).extend(values)
    plan["results"] = {
        k: (np.sum(v, axis=0).tolist() if "wild" not in k else v) for k, v in groups.items()
    }
    (out / "manifest.json").write_text(json.dumps(plan, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    print("Unison Twin. The final law remains open.")
    run(Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]))
