"""Buy work at the three arrival stations, after their actual pulse records close."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
PULSE = run_path(str(HERE.parent / "acquire.py"))
READ = run_path(str(HERE.parent / "read.py"))
WIDE = run_path(str(HERE.parent / "wider.py"))
RIG = WIDE["RIG"]
BASIS = run_path(str(HERE.parents[1] / "half_rate/work_ruler/collars/acquire.py"))
GRID, REGION = BASIS["GRID"], BASIS["REGION"]
from engine import Settlement, totals
from opening import Opening

BUYERS = (64157, 62751, 62737)


def setup(radius):
    origin, coords = WIDE["opening"](44, False)
    names, _, _ = RIG["layout"](202)
    assert tuple(names[p] for p in RIG["STATIONS"]) == BUYERS
    d = REGION["region"](32590, radius)
    homes = [0, 3] + sorted(d.keys() - {0, 3})
    ids = {h: i for i, h in enumerate(homes)}
    n = 2 * len(homes)

    def ix(u):
        return 2 * ids[u // 2] + u % 2

    def name(i):
        return int(2 * homes[i // 2] + i % 2)

    active = np.r_[np.repeat([not GRID["drains"](202, 2 * h) for h in homes], 2), False]
    stock = active.astype(np.int32)
    hand = np.zeros(n + 1, np.int32)
    for i, h in enumerate(origin.names):
        for lane in (0, 1):
            u, j = 2 * i + lane, 2 * ids[h] + lane
            assert origin.active[u] == active[j]
            stock[j], hand[j] = origin.stock[u], origin.hand[u]
    near = np.full((n + 1, 3), n, np.int32)
    rim = np.zeros_like(near, dtype=bool)
    for h in homes:
        for lane in (0, 1):
            i = ix(2 * h + lane)
            if not active[i]:
                continue
            for k in range(3):
                v = GRID["door"](202, 2 * h + lane, k)[0]
                if v // 2 not in ids:
                    rim[i, k] = True
                elif active[ix(v)]:
                    near[i, k] = ix(v)
    prior = np.sort(near, axis=1)
    prior[prior == n] = -1
    arr = Opening(
        202,
        1,
        0,
        homes,
        [],
        3,
        near,
        n,
        stock,
        hand,
        active,
        np.zeros(n + 1, np.uint8),
        prior,
        None,
    )
    candidate = sorted(
        {u for u in BUYERS}
        | {GRID["door"](202, u, k)[0] for u in BUYERS for k in range(3)}
    )
    chart = {u: [name(i) for i in near[ix(u)]] for u in candidate}
    source_ids = {p: ix(2 * origin.names[v // 2] + v % 2) for p, v in coords.items()}
    return arr, ix, source_ids, chart, rim, np.array([d.get(h, 0) for h in homes])


def prefix(bank, ix, coords, arm, delayed, reverse, paths, reference, ticks):
    names, _, contacts = RIG["layout"](202, paths)
    source, initial = reference["books"], reference["cut"]
    start = ix(names[RIG["CENTRE"]])
    motor = ix(names[contacts(RIG["CENTRE"])[1]])
    motor_slot = 3 + list(bank.a.priority[start]).index(motor)
    if delayed:
        for _ in range(16):
            if motor_slot in bank.words(start):
                break
            bank.advance(limit=1, reverse=reverse)
        else:
            raise AssertionError("missing paid source clock")
    for u, stop in initial.items():
        assert bank.words(ix(int(u))).tobytes().hex() == source[u][: 2 * stop]
    early = []
    for side in RIG["ARMS"][arm]:
        for x, y in zip(paths[side], paths[side][1:]):
            t = PULSE["BASE"]["PAY"](bank, coords[x])
            assert list(map(int, t[:2])) == [names[x], names[y]]
            early.append(t)
    assert early == reference["early"]
    decoded = READ["books"](202, {"books": source}, paths)
    sizes = {
        str(names[p]): READ["closed_prefix"](decoded[p], ticks) for p in RIG["STATIONS"]
    }
    for _ in range(150):
        if all(len(bank.words(ix(int(u)))) >= n for u, n in sizes.items()):
            break
        bank.advance(limit=1, reverse=reverse)
    else:
        raise AssertionError("missing receiver interval")
    words = {
        u: bank.words(ix(int(u)))[:size].tobytes().hex() for u, size in sizes.items()
    }
    assert words == {u: source[u][: 2 * size] for u, size in sizes.items()}
    return {"early": early, "sizes": sizes, "books": words}


def survey(radius, all_cuts):
    a, ix, coord, chart, rim, dist = setup(radius)
    src_names = sorted(chart)
    indices = [ix(u) for u in src_names]
    results, records = None, {}
    designs = [(0, "both", False, False)]
    if all_cuts:
        designs = [
            (v, arm, delay, rev)
            for v, arm, delay, rev in (
                (0, "blank", False, False),
                (0, "left", False, False),
                (0, "right", False, False),
                (0, "both", False, False),
                (0, "both", True, True),
                (0, "swapped", True, True),
                (2, "both", False, False),
                (4, "both", True, True),
            )
        ]
    for variant, arm, delay, rev in designs:
        paths = RIG[{0: "PATHS", 2: "TRAIN", 4: "LONG_TRAIN"}[variant]]
        file = {0: "wider", 2: "train", 4: "long_train"}[variant]
        original = json.loads(
            gzip.decompress((HERE.parent / f"{file}.json.gz").read_bytes())
        )
        entry = original[f"202/44/{int(rev)}/{int(delay)}"][arm]
        b = Settlement(a)
        key = f"{variant}/{arm}/{int(delay)}/{int(rev)}"
        records[key] = prefix(
            b,
            ix,
            coord,
            arm,
            delay,
            rev,
            paths,
            entry,
            9 if not variant else 11,
        )
        columns = {}
        # After copying all three completed pulse records, pay the actual grant.
        # Prefix tickets + this legal continuation count the complete exposure.
        for dose, buyer in [(0, None)] + [(n, u) for n in (96, 192) for u in BUYERS]:
            stock = b.stock.copy()
            if buyer is not None:
                stock[ix(buyer)] += dose
            end, _, tail = totals(replace(a, stock=stock, hand=b.hand))
            sent = b.sent + tail
            baseline = int(a.stock.sum() - a.active.sum())
            assert end[-1] == baseline + dose
            assert np.array_equal(end[:-1], a.active[:-1].astype(np.int32))
            active = sent[:-1].reshape(-1, 2, 3).any(axis=(1, 2))
            columns[f"{buyer}/{dose}"] = {
                "issues": sent[indices].tolist(),
                "lastShell": int(dist[active].max()),
                "artificial": int(sent[rim].sum()),
                "natural": int(end[-1] - sent[rim].sum()),
                "paid": int(sent.sum()),
            }
        if results is None:
            results = columns
        assert columns == results
    return {
        "radius": radius,
        "roster": src_names,
        "doors": chart,
        "cuts": records,
        "columns": results,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("radii", type=int, nargs="+")
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    assert __debug__
    for r in args.radii:
        data = survey(r, r == 150)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        f = HERE / f"r{r}.json.gz"
        if args.record and not f.exists():
            f.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(f.read_bytes()) == raw
        print(
            r,
            {k: (v["lastShell"], v["artificial"]) for k, v in data["columns"].items()},
            flush=True,
        )
