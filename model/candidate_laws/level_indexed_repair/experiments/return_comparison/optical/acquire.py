"""Run the complete caught or diverted optical flight and the unheld clock race."""

from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
layout = run_path(str(HERE / "layout.py"))
SCAN, J, X, S, H, T, SIDE, DUMP = (
    layout[k] for k in ("SCAN", "J", "X", "S", "H", "T", "SIDE", "DUMP")
)
original = run_path(str(SCAN / "speed/acquire.py"))
LAB, D, N, peers, mount, history = (
    original[k] for k in ("LAB", "D", "N", "peers", "mount", "history")
)


def run(width, sense, flip, arm, m, n, empty, reverse):
    mesh, ids, starts = mount(width, sense, "flight", "V-first")
    caught = arm in ("direct", "return")
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    priority = mesh.priority.copy()
    roster = {J, X, T, DUMP}
    for (path, places, spares), bits in zip(SIDE, (m, n), strict=True):
        for u, v in zip(path[1:-1], path[2:], strict=True):
            roster.add(u)
            stock[ids[u]] = 1
            hand[ids[u]] = peers(u).index(v)
        for k, (p, v) in enumerate(zip(places, spares, strict=True)):
            u = path[p]
            roster.add(v)
            assert peers(u)[hand[ids[u]] - 1] == v
            stock[ids[v]] = int(v != empty)
            hand[ids[v]] = peers(v).index(u)
            if bits & (1 << k):
                hand[ids[u]] = peers(u).index(v)
    assert all(mesh.active[ids[u]] for u in roster)
    stock[ids[J]] = 1
    for u in (T, X, DUMP):
        stock[ids[u]] = 0
    start = S[1] if arm in ("direct", "diverted") else H[1]
    for u, v in ((J, start), (X, J), (D, X if caught else N), (T, H[-2])):
        hand[ids[u]] = peers(u).index(v)
    if flip:
        priority[ids[T]] = priority[ids[T], ::-1].copy()
    return release(mesh, ids, starts, stock, hand, priority, roster, sense, arm, caught, reverse)


def release(mesh, ids, starts, stock, hand, priority, roster, sense, arm, caught, reverse):
    """Reproduce every optical entry before starting the downstream instrument."""

    cold = LAB["SP"]["Settlement"](
        replace(mesh, stock=stock, hand=hand, priority=priority)
    ).advance(reverse=reverse)
    assert cold.settled and not LAB["book"](cold) and not cold.mask.any()
    source = [ids[u] for u in starts]
    extra = int(arm == "replacement")
    bank = LAB["reserve"](cold, source + [ids[J]] * (2+extra))
    LAB["admit"](bank, source, reverse=reverse)
    before = LAB["book"](bank)
    key = f"{sense}/" + ("caught" if caught else "diverted")
    assert bank.settled and {str(u): s for u, s in before.items()} == history[key]
    assert set(before).isdisjoint(roster - {X})
    LAB["admit"](bank, [ids[J]]*2, limit=0)
    if extra:
        while not bank.credit[ids[X]]:
            assert not bank.settled
            bank.advance(limit=1, reverse=reverse)
        assert not bank.debit[ids[X]] and not bank.credit[ids[J]]
        LAB["admit"](bank, [ids[J]], limit=0)
    bank.advance(reverse=reverse)
    assert bank.settled and not bank.remaining
    final = LAB["book"](bank)
    assert all(final[u].startswith(words) for u, words in before.items())
    suffix = {str(u): words[len(before.get(u, "")):] for u, words in final.items()
              if words != before.get(u, "")}
    assert set(map(int, suffix)) <= roster
    grants = [[int(v), list(amounts)] for (u, v), amounts in bank.funding_log.items()
              if u == ids[J]]
    return [grants, suffix]


def panel(args):
    width, sense = args
    mesh, ids, _ = mount(width, sense, "flight", "V-first")
    roster = set(S) | set(H) | {X, DUMP} | {u for _, _, spares in SIDE for u in spares}
    names = {i: u for u, i in ids.items()}
    names[-1] = names[mesh.sink] = None
    slots = {str(u): [names[i] for i in mesh.priority[ids[u]]] for u in sorted(roster)}
    trials = {}
    for case in layout["trials"]():
        key = "/".join(map(str, case))
        assert key not in trials
        trials[key] = [run(width, sense, flip, *case, reverse=width == 9) for flip in (0, 1)]
    print(width, sense, len(trials), flush=True)
    return dict(slots=slots, trials=trials)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if sys.argv[1:] == ["--smoke"]:
        for arm in ("direct", "return", "diverted", "miss", "replacement"):
            grants, pages = run(8, 1, 0, arm, 15, 15, 0, False)
            print(arm, grants, pages.get(str(J)), pages.get(str(T)), flush=True)
    else:
        with ProcessPoolExecutor(max_workers=4) as pool:
            panels = list(pool.map(panel, [(w, s) for w in (8, 9) for s in (-1, 1)]))
        assert panels[:2] == panels[2:]
        file = HERE / "races.json.gz"
        if sys.argv[1:] == ["--write"] and not file.exists():
            file.write_bytes(gzip.compress(json.dumps(panels[:2]).encode(), mtime=0))
        assert panels[:2] == json.loads(gzip.decompress(file.read_bytes()))
        print("Both optical collars agree.")
