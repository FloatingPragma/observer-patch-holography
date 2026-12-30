"""Run the open paths and the blocked-short control under ordinary Level 202 service."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
design = run_path(str(HERE / "design.py"))
physics = run_path(str(HERE.parents[1] / "energy/recoil/sphere.py"))
S, C = design["source"], design["catch"]
long, short = design["rails"]()
busy = set(short) | {u for path in design["flights"].values() for u in path}
longer = design["lengthen"](long, busy)
rails = [long, longer, design["lengthen"](longer, busy)]

GATES = (2004, 2007, 1988, 1825)
SIDES = (2027, 2000, 1827, 1830)


def acquire(width, window=False, guide=False, guard=False):
    if guard:
        references, short_arm = design["guarded"](window)
    elif window:
        long_arm, short_arm = design["window_rails"]()
        references = [long_arm]
    else:
        references, short_arm = rails, short
    nodes = set().union(*references, short_arm, *design["flights"].values()) | (
        set(SIDES) if guide else set()
    )
    for _ in range(width):
        nodes |= {v for u in nodes for v in physics["chart"](u)}
    mesh = physics["native_map"](nodes)
    loc = {2 * h + k: 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    cases = {}
    for (sector, turn), original in design["flights"].items():
        flight = design["flights"][2, 1] if guide else original
        detours = (len(original) - len(flight)) // 2
        for rail in references:
            for blocked in (False, True):
                for descending in (False, True):
                    stock = np.zeros_like(mesh.stock)
                    hands = np.zeros_like(mesh.hand)
                    priority = np.sort(mesh.near, axis=1)
                    priority[priority == mesh.sink] = -1
                    priority = np.sort(priority, axis=1)
                    if descending:
                        priority = priority[:, ::-1].copy()
                    for path in (rail, flight, short_arm):
                        for u, v in zip(path[1:-1], path[2:]):
                            assert not stock[loc[u]]
                            stock[loc[u]] = 1
                            hands[loc[u]] = physics["chart"](u).index(v)
                    if guide:
                        for index, (g, side) in enumerate(
                            zip(GATES, SIDES, strict=True)
                        ):
                            assert not stock[loc[side]]
                            stock[loc[side]] = 1
                            prev = physics["chart"](g).index(side)
                            back = physics["chart"](side).index(g)
                            assert hands[loc[g]] == (prev + 1) % 3
                            hands[loc[g]] = (prev + int(index >= detours)) % 3
                            hands[loc[side]] = (back + int(index >= detours)) % 3
                    stock[loc[S]] = 4
                    hands[loc[S]] = physics["chart"](S).index(rail[1])
                    if blocked:
                        stock[loc[short_arm[3]]] = 0
                    hands[loc[C]] = physics["chart"](C).index(short[-2])
                    bank = physics["Settlement"](
                        replace(
                            mesh,
                            stock=stock,
                            hand=hands,
                            priority=priority,
                            mask=np.zeros_like(mesh.mask),
                        )
                    )
                    bank.advance()
                    assert bank.settled and bank.stock[mesh.sink] == 0
                    pages = {
                        str(2 * mesh.names[i // 2] + i % 2): bank.words(i)
                        .tobytes()
                        .hex()
                        for i in np.flatnonzero(bank.credit + bank.debit)
                    }
                    for key, word in pages.items():
                        for v in bytes.fromhex(word):
                            if v < 3:
                                assert (
                                    mesh.near[loc[int(key)], v]
                                    == loc[physics["chart"](int(key))[v]]
                                )
                    key = f"{sector}/{turn}/{len(rail) - 1}/{int(blocked)}/{int(descending)}"
                    cases[key] = pages
    return cases


if __name__ == "__main__":
    guard = "--guard" in sys.argv
    if guard:
        sys.argv.remove("--guard")
    guide = "--guide" in sys.argv
    if guide:
        sys.argv.remove("--guide")
    window = "--window" in sys.argv
    if window:
        sys.argv.remove("--window")
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once to create the archive.")
    data = acquire(1, window or guide, guide, guard)
    assert data == acquire(2, window or guide, guide, guard)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    arch = HERE / (
        "guide.json.gz" if guide else "window.json.gz" if window else "books.json.gz"
    )
    if guard:
        arch = arch.with_name("guard-" + arch.name)
    if sys.argv[1:]:
        with arch.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(arch.read_bytes()) == raw
    print("Two widths agree on all", len(data), "trials.")
