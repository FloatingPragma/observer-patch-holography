"""Measure the detector width against a variable delay in the same experiment."""

from concurrent.futures import ProcessPoolExecutor
import gzip
import json
from pathlib import Path
from runpy import run_path
import os
import sys

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE / "acquire.py"))
J, X, T, S, H, DUMP, D, N, peers = (
    lab[k] for k in ("J", "X", "T", "S", "H", "DUMP", "D", "N", "peers")
)
lines = (HERE / "guides.txt").read_text().splitlines()
arcs = list(map(int, lines[0].split()))
tree = list(zip(arcs[::2], arcs[1::2], strict=True))
leaves = [v for i, (u, v) in enumerate(tree)
          if v not in arcs[::2] and u not in arcs[2*i+2::2]]
assert len(leaves) == 7
paths = [list(map(int, row.split())) for row in lines[1:]]
roster = set(S) | {X, DUMP, 32674328, 33358336} | set(arcs)
for path in paths:
    roster.update(path)


def panel(args):
    width, sense, arm = args
    mesh, ids, starts = lab["mount"](width, sense, "flight", "V-first")
    assert all(mesh.active[ids[u]] for u in roster)
    names = {i: u for u, i in ids.items()}
    names[-1] = names[mesh.sink] = None
    slots = {str(u): [names[i] for i in mesh.priority[ids[u]]] for u in sorted(roster)}
    trials = {}
    base = mesh.stock.copy()
    for u in roster:
        base[ids[u]] = int(u not in (X, T, DUMP))

    def pose(arm, trips, n):
        hand = mesh.hand.copy()
        toward = {X: J, T: H[-2], D: N if arm == "miss" else X}
        for path in (S, paths[n]):
            toward.update(zip(path[1:-1], path[2:], strict=True))
        toward[J] = H[1] if arm in ("return", "miss") else S[1]
        if arm == "before":
            trips = trips + [(S[7], 32674328)]
        if arm == "after":
            trips = trips + [(S[11], 33358336)]
        for u, v in trips:
            assert v not in toward
            assert peers(u)[peers(u).index(toward[u])-1] == v
            toward[u], toward[v] = v, u
        for u, v in toward.items():
            hand[ids[u]] = peers(u).index(v)
        words = []
        for flip in range(2):
            priority = mesh.priority.copy()
            if flip:
                priority[ids[T]] = priority[ids[T], ::-1].copy()
            words.append(lab["release"](mesh, ids, starts, base.copy(), hand.copy(),
                                        priority, roster, sense, arm, arm != "miss",
                                        width == 9))
        return words

    for n in range(25):
        for m in range(max(n-1, 0), min(n+2, 25)):
            trials[f"{arm}/{m}/{n}"] = pose(arm, tree[:m], n)
    for mask in range(128):
        size = mask.bit_count()
        if size in (0, 1, 6, 7):
            guides = (17, 23)
        elif size in (2, 3):
            guides = (17+size,)
        else:
            continue
        selected = [edge for edge in tree if edge[1] not in leaves
                    or mask & (1 << leaves.index(edge[1]))]
        for n in guides:
            trials[f"{arm}/mask{mask}/{n}"] = pose(arm, selected, n)
    if arm == "return":
        for n in (0, 12, 24):
            trials[f"miss/{n}/{n}"] = pose("miss", tree[:n], n)
    print(width, sense, arm, flush=True)
    return dict(slots=slots, trials=trials)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cases = [(w, s, arm) for w in (8, 9) for s in (-1, 1)
             for arm in ("before", "after", "return")]
    panels = []
    with ProcessPoolExecutor(max_workers=int(os.environ.get("OPTICAL_JOBS", "4"))) as pool:
        for i, part in enumerate(pool.map(panel, cases)):
            if i % 3 == 0:
                panels.append(part)
            else:
                assert panels[-1]["slots"] == part["slots"]
                panels[-1]["trials"].update(part["trials"])
    file = HERE / "extended.json.gz"
    if sys.argv[1:] == ["--write"] and not file.exists():
        file.write_bytes(gzip.compress(json.dumps(panels).encode(), mtime=0))
    assert panels == json.loads(gzip.decompress(file.read_bytes()))
    print("Both optical collars reproduce their original readings.")
