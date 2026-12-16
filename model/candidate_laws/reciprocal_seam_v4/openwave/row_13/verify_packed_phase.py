"""Reconstruct the endpoint effects with a rational colour basis and complex balls."""

import argparse
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx, fmpz_mat

HERE = Path(__file__).resolve().parent
BITS = 160
UNIT = 10**14
PINS = {
    "packed_release.json": "15fb8fef898ec72df92737cfc0c8c29dec4598d30f317d898f94cff92419966e",
    "test_packed_release.py": "b743ad8e8a694dbae7f3aeedf889cbb9234c6ba2a62c32975f147d486f9da8c8",
    "open_tail.py": "c2185592c7553e0dec551070560041038e99ffd5f88d697a3e68e3f4e73925ab",
    "escape.py": "75cbb5e2859d017d435994fe07fdcd644c8a15a35383d23409b1586baf8d8856",
    "../../research/common_source/motion.py":
        "96070ea9ff4081beb4c5c6bbbd8021367e0b9be3188960d565285a0828cd3db2",
    "../../research/contact_price/release.py":
        "12ab970be97dcdedfefbb3fcbe9daa71b5756c22ff7a08d6b92a274c7e091736",
    "../../dynamics.py": "23e1387e6a95dd451222821df3fa17fb4aacb36c1f1f78fa3013ef4d74098e0a",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique(pairs):
    result = dict(pairs)
    require(len(pairs) == len(result), "duplicate key")
    return result


def reject(value):
    raise ValueError(f"expected integer, got {value}")


def read(path):
    return json.loads(path.read_bytes(), object_pairs_hook=unique,
                      parse_float=reject, parse_constant=reject)


def same(actual, expected):
    require(json.dumps(actual, sort_keys=True, allow_nan=False)
            == json.dumps(expected, sort_keys=True), "receipt differs")


def support(layers):
    """Propagate dependencies forward. A link keeps its own history during waits."""
    sites, links = [0] * 12, [0] * 11
    masks = []
    for layer in [[]] + layers * 3 + layers[:1]:
        for k in layer:
            deps = sites[k] | sites[k + 1] | links[k] | (1 << k)
            sites[k] = sites[k + 1] = links[k] = deps
        masks.append([sites[0], sites[11], sites[0] | sites[11]])
    require(all(not (joint & 32) for _, _, joint in masks[:13]), "early crossing")
    require(masks[13][2] == 2047 and not (masks[13][1] & 32), "last crossing")
    return masks


def inputs():
    for path, digest in PINS.items():
        require(sha256((HERE / path).read_bytes()).hexdigest() == digest, path)
    guide = read(HERE / "packed_release.json")["guide"]
    layers = []
    last = [-1] * 12
    for k in sorted(range(11), key=guide["priorities"].__getitem__):
        t = 1 + max(last[k:k + 2])
        if t == len(layers):
            layers.append([])
        layers[t].append(k)
        last[k] = last[k + 1] = t
    same(layers, guide["layers"])
    same(layers, [[8, 4, 0], [9, 3, 7, 1], [6, 10, 2], [5]])
    return dict(guide=guide, sources=PINS,
                revision="696b81894a9b5c7c125f27eb91b669ece410c28e",
                layers_sha256=sha256(json.dumps(layers, separators=(",", ":")).encode()).hexdigest(),
                bonds_L_R_J=support(layers), left_counts=[6, 5, 4, 3],
                words={"N": "CCUCCDCCD", "P": "CCDCCUCCU"}, entering={"N": 0, "P": -3},
                placements=[0, 1], colour="det(123) det(456) on positive ranks",
                release="20261203-electric-seams-v1", level=202, radius=7904,
                origin="before A", stop=13, outcomes=["00", "01", "10", "11", "L", "R", "J"],
                bits=BITS, unit=UNIT, radius_units=1, joint_floor_ppm={"N": 650, "P": 200})


def colour():
    """Columns are signed determinants on complementary triples, each of norm 6."""
    words = sorted(set(permutations("112233")))
    require(len(words) == 90, "colour words")

    def sign(w, triple):
        a, b, c = (int(w[i]) for i in triple)
        return (b - a) * (c - a) * (c - b) // 2

    columns = []
    for i, j in combinations(range(1, 6), 2):
        a = (0, i, j)
        b = sorted(set(range(6)) - set(a))
        col = [sign(w, a) * sign(w, b) for w in words]
        if fmpz_mat(columns + [col]).rank() > len(columns):
            columns.append(col)
    basis = fmpz_mat(columns).transpose()
    gram = basis.transpose() * basis
    require(len(columns) == 5 and all(gram[i, i] == 36 for i in range(5)), "Gram")
    actions = []
    for k in range(5):
        perm = [words.index(w[:k] + w[k:k + 2][::-1] + w[k + 2:]) for w in words]
        moved = fmpz_mat([[col[i] for col in columns] for i in perm])
        action = gram.inv() * (basis.transpose() * moved)
        require(basis * action == moved and action.transpose() * gram * action == gram,
                "colour closure")
        actions.append(acb_mat(action))
    return acb_mat(gram) / 36, actions


def coefficients(e, other):
    """Full active column including its own electric price."""
    g = arb.pi() / 4
    a, b = arb(e * e) / 108, arb(other * other) / 108
    d = (b - a) / 2
    w = (g * g + d * d).sqrt()
    phase = acb(0, -g - (a + b) / 2).exp()
    s = w.sin() / w
    return phase * acb(w.cos(), d * s), phase * acb(0, g * s)


def centre(value):
    n = (value * UNIT + arb(1) / 2).floor().unique_fmpz()
    if n is None:  # Exact half-grid ties can straddle the rounding cut.
        n = (value * UNIT).floor().unique_fmpz()
    require(n is not None and abs(value * UNIT - n) < 1, "unresolved rounding")
    return int(n)


def compress(bank, metric, size):
    effects = [acb_mat(size, size) for _ in range(4)]
    for word, x in bank.items():
        idx = 2 * (word[0] != ".") + (word[-1] != ".")
        effects[idx] += x.conjugate().transpose() * metric * x
    total = sum(effects, acb_mat(size, size))
    for i in range(size):
        for j in range(size):
            target = int(i == j)
            require(total[i, j].contains(target)
                    and abs(total[i, j] - target) < arb("1e-22"), "isometry")
    return effects + [effects[2] + effects[3], effects[1] + effects[3], effects[3]]


def readings(effects):
    rows = {k: [] for k in ("plus", "minus", "plus_i", "minus_i", "mixture", "delta")}
    matrices = []
    for h in effects:
        u, v, r, s = h[0, 0].real, h[1, 1].real, h[0, 1].real, h[0, 1].imag
        matrices.append(list(map(centre, (u, v, r, s))))
        m = (u + v) / 2
        for row, value in zip(rows.values(), (m+r, m-r, m-s, m+s, m, 2*r), strict=True):
            row.append(centre(value))
    return dict(effects=matrices, **rows)


def propagate(body, entering, layers, metric, swaps, law):
    """One sparse bank of stock words. Each value carries five colour rows."""
    size = 4 if law == "registered" else 2
    bank = {}
    for j in range(size):
        x = acb_mat(5, size)
        x[0, j] = 1
        bank["." * j + body + "." * (3 - j)] = x
    if law == "paused":
        # The two diagonal phases have unit modulus on separate words.
        return readings(compress(bank, metric, size)), None

    @lru_cache(None)
    def cuts(word):
        e, ans = entering, []
        for label in word:
            e += {"C": 1, "U": 0, "D": -3, ".": 0}[label]
            ans.append(e)
        require(e == 0, "exterior")
        return ans[:-1]

    @lru_cache(None)
    def phase(price):
        return acb(0, -arb(price) / 108).exp()

    @lru_cache(None)
    def turn(e, other):
        a, b = coefficients(e, other)
        if law == "omit_incoming":
            undo = phase(-e * e)
            return undo * a, undo * b
        return a, b

    identity = acb_mat(fmpz_mat([[int(i == j) for j in range(5)] for i in range(5)]))
    signed = [((identity + s) - acb(0, 1) * (identity - s)) / 2 for s in swaps]
    parent = None
    for count, layer in enumerate(layers * 3 + layers[:1], 1):
        if law == "registered":
            for word, x in bank.items():
                idle = sum(e * e for k, e in enumerate(cuts(word)) if k not in layer)
                bank[word] = phase(idle) * x
        for k in layer:
            out = {}
            for word, x in bank.items():
                left, right = word[k:k + 2]
                e = cuts(word)[k]
                if left == right:
                    if left == "C":
                        x = signed[word[:k].count("C")] * x
                    if law == "registered":
                        x = phase(e * e) * x
                    out[word] = x
                    continue
                peer = word[:k] + right + left + word[k + 2:]
                other = cuts(peer)[k]
                a, b = turn(e, other) if law != "unpriced" else turn(0, 0)
                for target, y in ((word, a * x), (peer, b * x)):
                    out[target] = out[target] + y if target in out else y
            bank = out
        if count == 9 and size == 4:
            h = compress(bank, metric, size)[-1]
            z = acb_mat([[1], [-1], [acb(0, 1)], [acb(0, -1)]])
            parent = centre((z.conjugate().transpose() * h * z)[0, 0].real / 4)
            require(parent == centre(sum(h[i, i].real for i in range(4)) / 4), "parent")
            bank = {w: acb_mat([[x[i, 0], x[i, 1]] for i in range(5)]) for w, x in bank.items()}
            size = 2
        if count == 12 and law == "registered":
            boundary = readings(compress(bank, metric, size))
            require(all(row[2:] == [0, 0] for row in boundary["effects"]), "boundary")
    result = readings(compress(bank, metric, size))
    if law == "registered":
        result["at_12"] = boundary
    return result, parent


def compute():
    spec = inputs()
    results = {}
    with ctx.workprec(BITS):
        metric, swaps = colour()
        for side, body in spec["words"].items():
            record = {}
            for law in ("registered", "unpriced", "paused", "omit_incoming"):
                record[law], parent = propagate(body, spec["entering"][side],
                                                spec["guide"]["layers"], metric, swaps, law)
                if parent is not None:
                    record["parent_joint_9"] = parent
            live, free = record["registered"]["delta"], record["unpriced"]["delta"]
            require(live[6] - 1 > spec["joint_floor_ppm"][side] * (UNIT // 10**6)
                    and live[4] > 1 and live[5] == 0, "registered sign")
            require(free[6] > 1 and (live[6] - free[6]) * (1 if side == "N" else -1) > 2,
                    "electric sign")
            results[side] = record
    same(results["N"]["unpriced"], results["P"]["unpriced"])
    return dict(inputs=spec, predictions=results)


def verify(path):
    received = read(path)
    same(received["inputs"], inputs())
    same(received, compute())
    for side, record in received["predictions"].items():
        print(side, "joint contrast in units of 1e-14", record["registered"]["delta"][6], "+/- 1")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    verify(parser.parse_args().receipt)
