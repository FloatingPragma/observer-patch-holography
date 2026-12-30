"""Join two equal-cost source flights and expose the original, undriven first ring."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
# The guide registers in payment order.
# fmt: off
CENTRAL = [54, 53, 58, 43, 46, 45, 56, 35, 38, 33]
RETURN = [207, 204, 217, 194, 199, 192, 33]
COMMON = [
    33, 640, 897, 768, 775, 772, 797, 798, 795, 778, 783, 780, 211, 214, 213,
    234, 251, 244, 247, 242, 149, 150, 147, 156, 133
]
SPLIT_CENTRAL = [
    54, 53, 58, 43, 46, 45, 658, 663, 660, 667, 670, 669, 644, 647, 640, 897,
    902, 899, 772, 797, 798, 795, 778, 783, 780, 211, 214, 213, 234, 251, 244,
    247, 242, 149, 150, 147, 156, 133
]
SPLIT_RETURN = [
    207, 202, 245, 250, 235, 238, 233, 168, 175, 172, 185, 162, 167, 164, 451,
    454, 449, 1280, 1409, 800, 161, 166, 165, 188, 191, 186, 181, 182, 177, 224,
    137, 400, 407, 402, 413, 388, 131, 134
]
# fmt: on
# This untouched pocket holds the live gate's resident on the interception trials.
PARK = 1000


def prepare(paths):
    mesh, mount = LAB["THREE"]["build"](
        opposite=True, level=3, layout=LAB["RETURN"]["LAYOUT"], counters=(512, 159)
    )
    hand = mesh.hand.copy()
    for path in paths:
        for u, v in zip(path[:-1], path[1:], strict=True):
            door = mesh.near[u].tolist().index(v)
            hand[u] = door
            mount["roster"][u] = [
                mesh.near[u].tolist(),
                mesh.priority[u].tolist(),
                door,
            ]
    return replace(mesh, hand=hand), mount


def run(mesh, mount, paths, original, source, mode):
    trial = LAB["Trial"](mesh, mount)
    trial.remote_replay(original["cases"][source]["driveGrants"][1:])
    assert [
        trial.funded - trial.opening_dose[0],
        int(trial.sent.sum()) - trial.opening_dose[1],
    ] == [1826, 5478]
    b = trial.bank

    def cut():
        return {
            int(u): int(b.credit[u] + b.debit[u])
            for u in np.flatnonzero(b.credit + b.debit)
        }

    cuts = [cut()]
    ready = {u for path in paths for u in path[:-1]}
    if mode in ("intercept", "replace", "local"):
        ready.remove(33)
        ready.add(PARK)
    relays = sorted(ready)
    assert not b.stock[relays].any()
    b.stock[relays] = 1
    trial.funded += len(relays)
    # One grant at worker 200. Native service alone propagates it to clearance.
    capture = 384 if mode in ("through", "split") else 33
    assert trial.pay(200, [capture]) == capture
    cuts.append(cut())
    assert (b.stock[relays] == 1).all()
    b.stock[relays] = 0
    trial.collected += len(relays)
    if mode in ("replace", "local"):
        inlet = 134 if mode == "local" and source == "identity" else 133
        assert trial.pay(inlet, [384]) == 384
    cuts.append(cut())

    # Identical local query and fresh first-ring survey in every trial.
    first = trial.rings[0]
    first.flight("0")
    cuts.append(cut())
    if mode in ("split", "local"):
        first.flight("4")
    cuts.append(cut())
    ring, paths = mount["layout"][0]
    rim = mount["rims"][0]
    active = [rim[i] for i, _, _ in paths]
    ports = [v for _, v, _ in paths] + [v for v in rim if v not in active]
    pilots = [p for _, _, p in paths]
    assert not b.stock[active].any() and not any(len(b.words(v)) for _, v, _ in paths)
    b.stock[active] = 1
    trial.funded += len(active)
    trial.mark(pilots)
    for i in range(6):
        trial.pay(ring[i], ports)
        trial.mark(pilots)
    assert int(mesh.stock.sum()) + trial.funded == int(b.stock.sum()) + trial.collected
    cuts.append(cut())
    return dict(
        cuts=cuts,
        books={u: b.words(u).tobytes().hex() for u in cuts[-1]},
        grants=trial.funded,
        collected=trial.collected,
    )


def acquire():
    original = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    guides = {
        "joined": [CENTRAL, RETURN, COMMON],
        "separate": [SPLIT_CENTRAL, SPLIT_RETURN],
    }
    cases, mounts = {}, {}
    for layout, paths in guides.items():
        mesh, mount = prepare(paths)
        mounts[layout] = mount
        assert PARK not in mount["roster"]
        modes = (
            ("split",)
            if layout == "separate"
            else ("through", "intercept", "replace", "local")
        )
        for source in ("central", "identity"):
            for mode in modes:
                case = run(mesh, mount, paths, original, source, mode)
                case["layout"] = layout
                cases[source + "/" + mode] = case
    return dict(mounts=mounts, cases=cases, guides=guides, parking=PARK)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if args.record:
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Ten Level 3 delivery and local-replacement histories reproduced.")
