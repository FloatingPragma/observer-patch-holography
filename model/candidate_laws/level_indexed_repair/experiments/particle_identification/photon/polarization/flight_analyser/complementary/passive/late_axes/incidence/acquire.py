"""Change the beam incidence and the independently paid reference at one catcher."""
from collections import deque
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
S, PAY, MASKS, PAIRS = (BASE[k] for k in ("S", "PAY", "MASKS", "PAIRS"))


def detour(mesh, start, end, excluded):
    queue = deque([[start]])
    seen = (set(excluded) | {start}) - {end}
    while queue:
        route = queue.popleft()
        if route[-1] == end:
            return route
        for v in sorted(map(int, mesh.near[route[-1]])):
            if v < mesh.sink and v not in seen:
                seen.add(v)
                queue.append([*route, v])
    raise ValueError("No alternate incidence on this mounting.")


def campaign(level, layout, old, *, width=8):
    mesh, ids, names, start, ring, _ = BASE["OLD"]["BASE"]["mounting"](level, 22, layout, width=width).args
    original = [ids[u] for u in old["science"]]
    split, old_feeder, catcher, old_witness = original[9], *original[-3:]
    old_ref = ids[layout["routes"][0][1][-2]]
    roots = [[ids[u] for u in path] for path, _ in layout["routes"]]
    colors = [[[ids[u] for u in path] for path in group] for group in old["colors"]]
    tree = BASE["OLD"]["BASE"]["tree"](roots)
    fixed = set(original[:10]) | {old_ref, old_feeder, catcher}
    fixed.update(u for path in roots for u in path)
    fixed.update(u for group in colors for path in group for u in path)
    route = detour(mesh, split, old_witness, fixed)
    geometry = run_path(str(HERE.parent / "geometry.py"))
    blocked = fixed | set(original)
    second_turn = geometry["branches"](mesh, split, ring[1], blocked, 4, False)
    assert len(second_turn) == 4
    frames = {
        "original": (False, old_ref, old_witness),
        "plate": (False, old_ref, old_witness),
        "reference": (False, old_witness, old_ref),
        "beam": (True, old_ref, old_feeder),
        "both": (True, old_feeder, old_ref),
    }
    result = {}
    traces = {}
    for frame, (turned, ref, outlet) in frames.items():
        path = original[:9] + (route if turned else original[9:-2]) + [catcher, outlet]
        assert ref not in path and outlet not in path[:-1]
        groups = [colors[0], second_turn if frame == "plate" else colors[1]]
        # Both palettes are present on the two matched optical-plate runs.
        installed = colors + ([second_turn] if frame in ("original", "plate") else [])
        traces[frame] = dict(science=[names[u] for u in path], reference=names[ref],
                             second_palette=[[names[u] for u in branch] for branch in groups[1]])
        hands = start.copy()
        initial = np.zeros_like(mesh.stock)
        initial[ring[:12]] = 1
        initial[[ring[4], ring[1]]] = 0
        initial[ref] = 1
        initial[outlet] = 0
        initial[[p[0] for p in roots]] = 1
        def aim(u, v):
            hands[u] = mesh.near[u].tolist().index(v)
        for u, children in tree.items():
            initial[u] = 2 - len(children)
            for v in children:
                aim(v, u)
        for group in installed:
            for branch in group:
                for u, v in zip(branch, branch[1:]):
                    initial[u] = 1
                    aim(u, v)
        if frame == "original":
            hands[split] = start[split]
        aim(ring[6], ring[0])
        aim(ref, catcher)
        aim(catcher, outlet)
        if turned:
            initial[route] = 1
            for u, v in zip(route, [*route[1:], catcher]):
                aim(u, v)
        for signal in MASKS:
            for pair in PAIRS:
                modes = ("open", "blank", "dark", "stop") if pair == 9 else ("open",)
                for mode in modes:
                    old_run = old["arms"][f"{signal}/{pair}/12/{mode}"]
                    stock = initial.copy()
                    stock[ring[0]] = int(mode != "dark")
                    ink = np.zeros_like(mesh.mask)
                    ink[ref] = 12
                    for branch, mask in zip(roots, (1, 2, 4, 8), strict=True):
                        ink[branch[0]] = signal & mask
                    inks = [*BASE["PALETTES"], BASE["PALETTES"][1]][:len(installed)]
                    for palette, group in zip(inks, installed, strict=True):
                        for color, branch in zip(palette, group, strict=True):
                            ink[branch[0]] = color
                    opening = S.Settlement(replace(mesh, stock=stock, hand=hands.copy(), mask=ink)).advance()
                    assert not len(opening.tape)
                    origins = [p[0] for p in roots]
                    palette_donors = [p[0] for g in installed for p in g]
                    bank = S.reserve(opening, [*origins, *palette_donors, ref])
                    S.advance_reserved(bank, origins, limit=0)
                    contacts = []
                    plan = [(ids[row[0]], ids[row[1]], row) for row in old_run["contacts"]]
                    if frame == "plate" and mode != "dark":
                        option = 3 if mode == "blank" else BASE["PALETTES"][1].index(
                            max(bit for bit in (1, 2, 4, 8) if bit & pair))
                        old_branch, branch = colors[1][option], second_turn[option]
                        index = next(i for i, (u, _, _) in enumerate(plan) if u == old_branch[0])
                        n = len(old_branch) - 1
                        assert [(u, v) for u, v, _ in plan[index:index+n]] == list(zip(old_branch, old_branch[1:]))
                        plan[index:index+n] = [(u, v, None) for u, v in zip(branch, branch[1:])]
                    for u, v, expected in plan:
                        if (u, v) == (old_ref, catcher):
                            u = ref
                        if u == ref or u in palette_donors:
                            S.advance_reserved(bank, [u], limit=0)
                        row = PAY(bank, u)
                        assert row is not None
                        out, inc, d, c = map(int, row[2:])
                        assert mesh.near[u, out & 7] == v and mesh.priority[v, (inc & 7) - 3] == u
                        paid = [names[u], names[v], out, inc, d, c]
                        if v != catcher and expected is not None:
                            assert paid == expected
                        contacts.append(paid)
                    eligible = np.flatnonzero(bank.stock[:mesh.sink] > 1).tolist()
                    assert eligible == ([] if mode == "dark" else [ring[5]])
                    bank.advance()
                    assert bank.settled
                    records = {str(names[u]): bank.words(u).tobytes().hex()
                               for u in np.flatnonzero(bank.credit + bank.debit)}
                    if frame == "original":
                        assert records == old_run["books"]
                    result[f"{frame}/{signal}/{pair}/{mode}"] = dict(contacts=contacts, books=records)
    used = {int(u) for arm in result.values() for u in arm["books"]}
    chart = {str(u): [[names.get(int(v)) for v in row] for row in (mesh.near[ids[u]], mesh.priority[ids[u]])]
             for u in used}
    return dict(traces=traces, chart=chart, arms=result)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    old = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    layouts = json.loads((HERE.parent.parent.parent / "layouts.json").read_text())
    data = {level: campaign(level, layouts[f"{level}/22"], old[str(level)]) for level in (1, 202)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Reproduced 720 physical incidence exposures.")


if __name__ == "__main__":
    main()
