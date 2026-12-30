"""Mount two independent late analyzers on the original paid route into X."""

from dataclasses import replace
from functools import cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
REST = run_path(str(HERE.parent / "capture.py"))
LEVELS = run_path(str(HERE.parent / "incident_burst/levels.py"))
OPT, LAB = REST["OPT"], REST["LAB"]
peers = LEVELS["peers"]
X = REST["X"]
SOURCE = 1940
PALETTES = ((1, 2, 4, 0), (2, 4, 8, 0))
SOURCES = (1, 2, 4, 8, 14, 13, 11, 7)
SETTINGS = (3, 12, 5, 10, 9, 6)


@cache
def flight(sense):
    archive = OPT["OPTICAL"]["trials"][f"{sense}/flight"]
    words = bytes.fromhex(archive["prefixes"]["at_D"])
    path = [SOURCE]
    for word in words[::2]:
        path.append(peers(path[-1])[word % 8])
    assert path[-1] == REST["A"]
    path.append(X)
    return path


def tree(target, blocked, ids):
    # Each of four physical leaves can reach the target through exactly
    # three contacts. Quiet internal gates point from child to parent.
    for feeder in peers(target):
        if feeder in blocked or feeder not in ids:
            continue
        limbs = [u for u in peers(feeder) if u != target]
        leaves = [[u for u in peers(limb) if u != feeder] for limb in limbs]
        sites = [feeder, *limbs, *leaves[0], *leaves[1]]
        if (
            len(set(sites)) == 7
            and not set(sites) & blocked
            and all(u in ids and not LEVELS["G"]["drains"](202, u) for u in sites)
        ):
            return [
                [u, limb, feeder, target]
                for limb, group in zip(limbs, leaves)
                for u in group
            ]
    return None


@cache
def board(width, sense):
    mesh, ids, _ = OPT["DRIVE"]["mount"](width, sense, "flight", "V-first")
    stock, hand = mesh.stock.copy(), mesh.hand.copy()

    def aim(u, v):
        hand[ids[u]] = peers(u).index(v)

    aim(REST["A"], X)
    for path in REST["PATHS"]:
        for u, v in zip(path, path[1:]):
            aim(u, v)
    for u in (*REST["LEFT"][1:3], *REST["RIGHT"][1:3], REST["K"], REST["PILOT"]):
        stock[ids[u]] = 1
    for u in (*REST["SPARE"], REST["B"], REST["M"], REST["W"]):
        stock[ids[u]] = 0
    path = flight(sense)
    forbidden = set(flight(1)) | set(flight(-1)) | set(REST["SPARE"])
    forbidden.update(v for route in REST["PATHS"] for v in route)
    forbidden.update(OPT["SITES"])

    def install(paths, merging):
        for branch in paths:
            leaf, limb, stem, target = branch
            for u, v in zip(branch, branch[1:]):
                stock[ids[u]] = 1
                aim(u, v)
            if merging:
                stock[ids[limb]] = stock[ids[stem]] = 0
            forbidden.update(branch[:-1])

    src = tree(SOURCE, forbidden, ids)
    assert src
    install(src, True)
    gates = []
    for offset in (68, 42, 32, 20):
        for j in range(offset, offset - 12, -1):
            u = path[-j]
            if path.count(u) != 1 or stock[ids[u]] != 1:
                continue
            branch = tree(u, forbidden, ids)
            if branch:
                install(branch, False)
                stock[ids[u]] = 0
                gates.append(branch)
                break
        else:
            raise ValueError(f"No independent selector at offset {offset}")
    targets = [group[0][-1] for group in gates]
    cut = path[path.index(targets[0]) - 10]
    first = path[path.index(targets[1]) + 1]
    assert path.count(cut) == path.count(first) == 1
    assert all(
        0 <= idx < mesh.sink
        for branches in [src, *gates]
        for branch in branches
        for u in branch
        for idx in [ids[u]]
    )
    return replace(mesh, stock=stock, hand=hand), ids, src, gates, cut, first
