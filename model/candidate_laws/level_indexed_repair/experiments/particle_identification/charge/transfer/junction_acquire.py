"""Native two-arm settlements, three independent task readers and outside inquiries."""

from dataclasses import replace
from hashlib import sha256
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
geom = run_path(str(HERE / "junctions.py"))
record = run_path(str(HERE / "acquire.py"))["record"]
from acquire import Q, measure, physical  # noqa: E402


def experiment(cold, ids, roster, p, x, y, labels):
    grants = x.grants(labels[0]) + y.grants(labels[1])
    tested = record(cold, ids, (x.t, p, y.t), roster, grants)
    base, first = measure(cold, ids, grants, roster)
    if not grants:
        return {"flight": tested, "first": first["books"]}

    def query(*steps):
        bank = base
        result = []
        for sites in steps:
            bank, step = measure(bank, ids, sites, roster)
            result.append(step)
        return result

    # Include every outside position of the apparatus, even its empty exits.
    places = set(x + y + (p,)) - {x.w, x.c, y.w, y.c}
    single = {u: query([u])[0]["books"] for u in sorted(places)}
    arms = [arm for arm, name in zip((x, y), labels, strict=True) if name]
    left = [arm.s for arm in arms]
    right = [arm.b for arm in arms]
    return dict(flight=tested, first=first["books"], single=single,
                forward=query(left, right), reverse=query(right, left),
                simultaneous=query(left + right))


def followup(cold, ids, roster, p, x, y):
    queries, turns = {}, {}
    labels = geom["FUNDS"][1:]
    for left, right in product(labels, repeat=2):
        base, first = measure(cold, ids, x.grants(left) + y.grants(right), roster)
        queries[left + "/" + right] = {
            "first": first["books"],
            "SB": measure(base, ids, [x.s, y.b], roster)[1]["books"],
            "BS": measure(base, ids, [x.b, y.s], roster)[1]["books"],
        }
    for arm, ref in ((x, y), (y, x)):
        hand = cold.a.hand.copy()
        hand[ids[arm.w]] = physical.chart(arm.w).index(arm.c)
        rotated = physical.Settlement(replace(cold.a, hand=hand)).advance()
        assert rotated.settled and not rotated.credit.any()
        for label in labels:
            grants = arm.grants(label) + ref.grants("WC")
            turns[f"{arm.w}/{label}"] = record(rotated, ids, (x.t, p, y.t), roster, grants)
    return dict(queries=queries, turns=turns)


def calibration(cold, ids, roster, p, x, y):
    trials = {}
    for arm, ref in ((x, y), (y, x)):
        w, a, b, c = arm[:4]
        common = ref.grants("WC")
        for door, grants in ((a, [w, b, c]), (c, [w, w, b]), (b, [w, w, w])):
            hand = cold.a.hand.copy()
            hand[ids[w]] = physical.chart(w).index(door)
            stock = cold.a.stock.copy()
            stock[ids[b]] = 0
            start = physical.Settlement(replace(cold.a, hand=hand, stock=stock)).advance()
            assert start.settled and not start.credit.any()
            flight = record(start, ids, (w, x.t, p, y.t), roster, grants + common)
            end, first = measure(start, ids, grants + common, roster)
            second, test = measure(end, ids, [arm.s], roster)
            _, last = measure(second, ids, [arm.b], roster)
            trials[f"{w}/{door}"] = dict(flight=flight, first=first["books"],
                                         reply=[test, last])

        # W's own first credit, independent of how many empty visits the
        # laboratory waited through. Register rosters come from the full shots.
        right = ids[w]
        admitted = [ids[u] for u in [w] + common]
        bank = physical.reserve(cold, admitted + [right])
        physical.advance_reserved(bank, admitted, limit=0)
        while bank.credit[right] == 0:
            assert not bank.settled
            bank.advance(limit=1)
        assert bank.credit[right] == 1

        def entries():
            return {u: bank.words(i).tobytes().hex() for u, i in ids.items()
                    if bank.credit[i] + bank.debit[i]}

        prefix = entries()
        physical.advance_reserved(bank, [right])
        assert bank.settled
        trials[f"{w}/credit"] = dict(prefix=prefix, first=entries())
    return trials


def region_openings(width, rosters):
    from acquire import SITES

    cover = set(SITES)
    for _ in range(width):
        cover.update({v for u in cover for v in physical.chart(u)})
    base = physical.native_map(cover)
    ids = {2 * h + lane: 2 * n + lane for n, h in enumerate(base.names)
           for lane in (0, 1)}
    stock = np.zeros_like(base.stock)
    hand = base.hand.copy()
    for u in SITES:
        stock[ids[u]] = 1
        hand[ids[u]] = (u // 8 + u) % 3
    for rev, roster in enumerate(rosters):
        priority = base.priority.copy() if rev else np.sort(base.near, axis=1)
        priority[priority == base.sink] = -1
        yield rev, roster, ids, replace(base, hand=hand, stock=stock, priority=priority)


def calibration_region(width):
    from acquire import SITES

    data = {"rosters": [{}, {}], "edges": {}, "triples": {}}
    for rev, roster, ids, base in region_openings(width, data["rosters"]):
        def trial(w, k, grants, opening):
            directions = base.hand.copy()
            directions[ids[w]] = k
            cold = physical.Settlement(replace(base, hand=directions)).advance()
            assert cold.settled and not cold.credit.any()
            end, issue = measure(cold, ids, grants, roster)
            close = measure(end, ids, sorted(SITES), roster)[1]
            row = dict(issue=issue, close=close["books"])
            if opening:
                row["opening"] = measure(cold, ids, sorted(SITES), roster)[1]["books"]
            return row

        for w in sorted(Q):
            doors = physical.chart(w)
            for k, u in enumerate(doors):
                if u in SITES:
                    data["edges"][f"{rev}/{w}/{k}"] = [
                        trial(w, k, [w], False), trial(w, (k + 1) % 3, [u], False)
                    ]
            if set(doors) <= SITES:
                a, b, c = doors
                data["triples"][f"{rev}/{w}"] = [
                    trial(w, 0, [w, b, c], True), trial(w, 2, [w, w, b], True),
                    trial(w, 1, [w, w, w], True),
                ]
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


def make(width, extra):
    if extra is calibration_region:
        return calibration_region(width)
    data = {"rosters": [{}, {}], "trials": {}}
    for p, x, y in geom["places"](Q):
        cover = set(x + y + (p,))
        for _ in range(width):
            cover.update({v for u in cover for v in physical.chart(u)})
        base = physical.native_map(cover)
        ids = {2 * h + lane: 2 * n + lane for n, h in enumerate(base.names)
               for lane in (0, 1)}
        aims = {p: x.t, **x.preparation(p), **y.preparation(p)}
        hand = base.hand.copy()
        stock = np.zeros_like(base.stock)
        for u, v in aims.items():
            hand[ids[u]] = physical.chart(u).index(v)
            assert base.near[ids[u], hand[ids[u]]] == ids[v]
            if u not in (x.c, y.c):
                stock[ids[u]] = 1
        for rev, roster in enumerate(data["rosters"]):
            priority = base.priority.copy() if rev else np.sort(base.near, axis=1)
            priority[priority == base.sink] = -1
            cold = physical.Settlement(
                replace(base, hand=hand, stock=stock, priority=priority)
            ).advance()
            assert cold.settled and not cold.credit.any()
            if extra:
                data["trials"][f"{p}/{rev}"] = extra(cold, ids, roster, p, x, y)
                continue
            data["trials"][f"{p}/{rev}"] = {
                "/".join(pair): experiment(cold, ids, roster, p, x, y, pair)
                for pair in product(geom["FUNDS"], repeat=2)
            }
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create the missing archive.")
    for extra, name in ((calibration_region, "junction_region"),
                        (calibration, "junction_price"), (followup, "junction_return"),
                        (None, "junction")):
        raw = make(4, extra)
        assert make(7, extra) == raw
        path = HERE / f"{name}.json.gz"
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(name, sha256(raw).hexdigest(), flush=True)
