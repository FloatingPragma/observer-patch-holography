"""Pay a central reader on the two original A order passages and matched blank cuts."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
EXPS = HERE.parents[3]
PHASE = EXPS / "collective_current/phase_transport"
sys.path.insert(0, str(EXPS.parent))

old = run_path(str(PHASE / "opening_chart.py"))
build = run_path(str(old["legacy"] / "mirror_run.py"))["template"]
service = run_path(str(HERE.parent / "repeated_incidence/acquire.py"))
counts, delta, mounted = (service[k] for k in ("counts", "delta", "mounted"))


def take(level, wide, descending, source, cut):
    from continuation import reserve, advance_reserved
    from engine import Settlement

    mesh, index = build(level, wide)
    disc, _, offset = old["chart"](level, 0)
    first, surplus = old["setup"](level, 0, "A", source)
    stock, hand, order = mesh.stock.copy(), mesh.hand.copy(), mesh.priority.copy()
    if descending:
        order.sort(axis=1)
        order = order[:, ::-1].copy()
    for h in first:
        u = 2 * index[h] + disc.distance[h] % 2
        stock[u] += surplus[h]
        hand[u] = first[h]
    bank = Settlement(replace(mesh, stock=stock, hand=hand, priority=order))
    bank.advance(limit=cut, reverse=wide)
    x = 2 * index[disc.home]
    assert offset[disc.home] == 0
    near = list(map(int, bank.near[x]))

    def address(u):
        return 2 * mesh.names[u // 2] + u % 2

    touched = {x, *near}
    for u in near:
        touched.update(map(int, bank.near[u]))
    chart = {
        str(address(u)): [
            [address(int(v)) for v in dirs[u] if v >= 0]
            for dirs in (bank.near, bank.priority)
        ]
        for u in touched
    }
    prefix = {str(address(u)): bank.words(u).tobytes().hex() for u in (x, *near)}
    arms = {}
    branches = {
        "closed": (),
        "side0": (0,),
        "side1": (1,),
        "both": (0, 1),
        "all": (0, 1, 2),
        "local": (0,),
    }
    for reset in ("ordinary", "cycle", "bypass"):
        for gate, permitted in branches.items():
            funds = (
                [x] * 3 if reset == "cycle" else near if reset == "bypass" else []
            ) + ([x] if gate == "local" else [])
            trial = reserve(bank, funds)

            def pay(u):
                base = counts(trial)
                status = int(mounted(trial, [u]))
                book = delta(trial, base)
                assert status in (0, 8) and bool(book) == (status == 0)
                return [status, book]

            seed = [x] * 3 if reset == "cycle" else near if reset == "bypass" else []
            advance_reserved(trial, seed, limit=0)
            cycling = [pay(x) for _ in range(3)] if reset == "cycle" else []
            assert all(e[0] == 0 for e in cycling)
            received = []
            for side in permitted:
                bids = []
                for _ in range(3):
                    bids.append(pay(near[side]))
                    if bids[-1][0] == 8:
                        break
                received.append(bids)
            if gate == "local":
                advance_reserved(trial, [x], limit=0)
            out = []
            for _ in range(8):
                out.append(pay(x))
                if out[-1][0] == 8:
                    break
            assert out[-1][0] == 8
            arms[f"{reset}/{gate}"] = dict(cycle=cycling, bids=received, spend=out)
    return dict(prefix=prefix, arms=arms), chart


def collect():
    cases, charts = {}, {}
    for level in (5, 202):
        for descending in (False, True):
            for source, cut in (("pass+", 5), ("pass-", 7), ("blank", 5), ("blank", 7)):
                row, chart = take(level, False, descending, source, cut)
                assert (row, chart) == take(level, True, descending, source, cut)
                tag = f"{level}/{int(descending)}"
                assert charts.setdefault(tag, chart) == chart
                cases[f"{tag}/{source}/{cut}"] = row
    return dict(rows=cases, charts=charts)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("288 physical challenges reproduced with both work orders.")
