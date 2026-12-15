"""Standard-library audit of both witnesses using occupied bits and Python integers."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PINS = {
    "open_tail.json": "2af0c89106324da888d3f17d51e82f1eb811462201153614f07451d36e085be9",
    "span_window.json": "04526f337e281da2a3e05f1bfa71e376b5e183787b874428f9aee0f85b4b2f5a",
    "span_window.py": "ca51f6c81a6f025fb60ea0beabd15feffcc9f99602a261c833c4c0cb6c4b8df5",
    "open_tail.py": "c2185592c7553e0dec551070560041038e99ffd5f88d697a3e68e3f4e73925ab",
    "../../research/common_source/motion.py":
        "96070ea9ff4081beb4c5c6bbbd8021367e0b9be3188960d565285a0828cd3db2",
    "../../research/contact_price/release.py":
        "12ab970be97dcdedfefbb3fcbe9daa71b5756c22ff7a08d6b92a274c7e091736",
}
SCALE = 1 << 40
LAYERS = [[8, 4, 0], [9, 3, 7, 1], [6, 10, 2], [5]]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs), "duplicate key")
    return result


def read(path):
    return json.loads(path.read_bytes(), object_pairs_hook=unique)


def same(actual, expected):
    # JSON comparison distinguishes booleans and floating values from integers.
    require(json.dumps(actual, sort_keys=True) == json.dumps(expected, sort_keys=True),
            "wrong inputs or objective")


def expand(pairs, size, negative=False):
    require(type(pairs) is list and len(pairs) <= size, "bad sparse vector")
    result = [0] * size
    previous = -1
    for pair in pairs:
        require(type(pair) is list and len(pair) == 2, "bad entry")
        i, x = pair
        require(type(i) is int and previous < i < size, "invalid or repeated index")
        require(type(x) is int and 0 < abs(x) < 2**46, "bad weight")
        require(not negative or x < 0, "positive inequality weight")
        result[i] = x
        previous = i
    return result


def layout():
    for name, pin in PINS.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == pin, name)
    source = read(HERE / "open_tail.json")
    chart = {key: source[key] for key in ("holders", "priorities", "layers",
                                         "companion", "manifest")}
    layers = []
    ready = [0] * 12
    for k in sorted(range(11), key=chart["priorities"].__getitem__):
        t = max(ready[k:k + 2])
        if t == len(layers):
            layers.append([])
        layers[t].append(k)
        ready[k] = ready[k + 1] = t + 1
    same(layers, LAYERS)
    same(chart["layers"], layers)
    # Site zero is the low bit. Lexicographic site order puts vacancies first.
    masks = sorted((x for x in range(4096) if x.bit_count() == 9),
                   key=lambda x: f"{x:012b}"[::-1])
    initial = sorted(masks.index(511 << k) for k in range(4))
    hits = [int(x & 2049 == 2049) for x in masks]
    require(len(masks) == 220 and len(masks) - len(initial) == 216
            and sum(hits) == 120, "domain")
    return chart, masks, initial, hits


def verify_case(case, stops, floor, masks, initial, hits):
    require(type(case) is dict and set(case) == {
        "stops", "floor_per_million", "numerator", "denominator", "y", "w"
    }, "case fields")
    same([case["stops"], case["floor_per_million"], case["denominator"]],
         [stops, floor, SCALE * len(stops)])
    gates, reads = [], []
    for count, layer in enumerate(LAYERS * 2 + LAYERS[:1], 1):
        gates.extend(layer)
        if count in stops:
            reads.append(len(gates))
    same(reads, [25] if len(stops) == 1 else [10, 14, 25])
    # Each edge has 45 two-pattern orbits and 130 singletons.
    y = expand(case["y"], 25 * 175 + 1)
    w = expand(case["w"], 25 * 180, negative=True)
    index = {x: j for j, x in enumerate(masks)}
    d = [[SCALE * hit if t in reads else 0 for hit in hits] for t in range(26)]
    for j in index.values():
        d[0][j] -= y[-1]
    a = b = 0
    for t, k in enumerate(gates):
        before, after = d[t], d[t + 1]
        for j, x in enumerate(masks):
            pair = (x >> k) & 3
            if pair == 1:  # left occupied, handled with its mate
                continue
            orbit = [j] if pair != 2 else [j, index[x ^ (3 << k)]]
            for i in orbit:
                before[i] -= y[a]
                after[i] += y[a]
            a += 1
            if pair == 2:
                for u, v in (orbit, orbit[::-1]):
                    for z in orbit:
                        before[u] += 5 * w[b]
                        before[v] -= 2 * w[b]
                        after[z] += 7 * w[b]
                        b += 1
        require((a, b) == (175 * (t + 1), 180 * (t + 1)), "gate dimensions")
    lower = y[-1] + min(d[0][i] for i in initial) + sum(map(min, d[1:]))
    same(case["numerator"], lower)
    require(10**6 * lower > floor * SCALE * len(stops), "floor not proved")
    return Fraction(lower, SCALE * len(stops))


def verify(receipt):
    chart, masks, initial, hits = layout()
    require(type(receipt) is dict and "cases" in receipt, "missing cases")
    same({k: v for k, v in receipt.items() if k != "cases"},
         dict(guide=chart, initial=initial, scale=SCALE, sha256=PINS,
              objective="occupied 0 AND 11"))
    cases = receipt["cases"]
    require(type(cases) is list and len(cases) == 2, "need both cases")
    for case, (stops, floor) in zip(cases, (([9], 195), ([3, 5, 9], 7770)), strict=True):
        bound = verify_case(case, stops, floor, masks, initial, hits)
        print(stops, bound, ">", floor, "per million")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    verify(read(parser.parse_args().receipt))
