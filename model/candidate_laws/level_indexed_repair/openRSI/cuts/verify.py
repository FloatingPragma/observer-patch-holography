"""Exact certificates from a Level 0 transfer graph. See README.md for provenance."""

import argparse
import csv
from hashlib import sha256
from itertools import product
from math import gcd
import re
from collections import Counter
from functools import lru_cache
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LETTERS = "ABCDEFGO"
PRIME = 1009


def acquire(reverse=False):
    """Keep only book entries after the settled prefix, including their local dates."""
    sys.path.insert(0, str(HERE.parents[4]))
    from model.candidate_laws.level_indexed_repair import (
        Settlement,
        advance_reserved,
        prepare,
        reserve,
    )

    bank = Settlement(prepare(0, placement=1, seed=1477, stock=4)).advance(
        reverse=reverse
    )
    flight = reserve(bank, [0])
    advance_reserved(flight, [0], reverse=reverse)
    assert bank.settled and flight.settled

    def observer(address):
        return 2 * int(address[0]) + address[1]

    entries = []
    for h in range(38):
        # At Level 0 the two collector registers at home 19 keep no books.
        prefix = len(bank.words(h))
        for event in flight.journal(h):
            if event["version"] <= prefix:
                continue
            payer, door, ordinal = event["contact"]
            peer = event["peer"]
            entries.append(
                [
                    h,
                    event["version"],
                    event["clock"]["credit"],
                    event["kind"],
                    None if peer is None else observer(peer),
                    observer(payer),
                    door,
                    ordinal,
                    event["packetLabels"],
                ]
            )
    return dict(
        opening=bank.report()["historyDigest"],
        release=flight.report()["historyDigest"],
        fields="owner version credit kind peer sender door ordinal payload",
        entries=entries,
    )


def contacts(record):
    issues, receipts = {}, {}
    preceding = {}
    lost = 0
    for h, ver, credit, kind, peer, sender, door, ordinal, payload in record["entries"]:
        if h in preceding:
            v, c = preceding[h]
            assert ver == v + 1 and credit == c + (kind == "credit")
        preceding[h] = ver, credit
        ticket = sender, door, ordinal
        if kind == "debit":
            assert h == sender and ticket not in issues
            if peer is None:
                lost += 1
                continue
            issues[ticket] = (peer, payload)
        else:
            assert kind == "credit" and peer == sender and ticket not in receipts
            receipts[ticket] = (h, payload)
    assert issues == receipts and lost == 1
    edges = Counter(tuple(sorted((u, v))) for (u, _, _), (v, _) in receipts.items())
    assert len(edges) == 46 and sum(edges.values()) == 129
    assert all(u != v for u, v in edges)
    return sorted((u, v, w) for (u, v), w in edges.items())


def tables(edges):
    """Minimize the number of split tickets over every nonterminal binary choice.

    Each factor stores two costs side by side, measured and unit-weight control.
    Eliminate one interior observer at a time. This is exact variable elimination,
    independent of the maximum-flow search used to select the witnesses.
    """
    vertices = set(x for u, v, w in edges for x in (u, v))
    assert len(vertices) == 35
    factors = []
    for u, v, w in edges:
        factors.append(
            ({u, v}, np.array([[[0, 0], [w, 1]], [[w, 1], [0, 0]]], dtype=np.int32))
        )

    def add(terms):
        scope = set.union(*(s for s, a in terms))
        order = sorted(scope)
        z = sum(
            a.reshape(tuple(2 if i in s else 1 for i in order) + (2,)) for s, a in terms
        )
        return scope, z

    @lru_cache(None)
    def eliminate(ordered):
        work = factors.copy()
        inside = vertices.difference(ordered)
        while inside:

            def degree(x):
                return len(set.union(*(s for s, _ in work if x in s))), x

            x = min(inside, key=degree)
            scope, z = add([(s, a) for s, a in work if x in s])
            work = [(s, a) for s, a in work if x not in s]
            work.append((scope - {x}, z.min(axis=sorted(scope).index(x))))
            inside.remove(x)
        scope, z = add(work)
        assert sorted(scope) == list(ordered)
        return z

    def read(terminals):
        assert len(set(terminals)) == len(terminals) == 8 and set(terminals) <= vertices
        ordered = tuple(sorted(terminals))
        z = eliminate(ordered)
        # Last varying index is A, so masks 1 to 127 use A as the low bit.
        z = z.transpose([ordered.index(t) for t in reversed(terminals)] + [8])
        return z[0].reshape(128, 2).T

    return read


def region(word):
    assert word and set(word) <= set(LETTERS[:-1]) and len(set(word)) == len(word)
    return sum(1 << LETTERS.index(s) for s in word)


def prove(f):
    left, right, mapping = f["lhs"], f["rhs"], f["map"]
    w = f.get("lhs_weights", [1] * len(left))
    assert len(w) == len(left) and all(type(i) is int and i > 0 for i in w)
    assert len(mapping) == 1 << len(left)
    assert all(type(a) is int and 0 <= a < (1 << len(right)) for a in mapping)

    def code(side, p):
        return sum(1 << j for j, word in enumerate(side) if p in word)

    def distance(x):
        return sum(weight for j, weight in enumerate(w) if (x >> j) & 1)

    signature = []
    for p in LETTERS:
        assert mapping[code(left, p)] == code(right, p)
        distances = sorted(
            distance(code(left, p) ^ code(left, q)) for q in LETTERS if q != p
        )
        assert distances[0] > 0
        signature.append(tuple(distances))
    for i, value in enumerate(mapping):
        for j, weight in enumerate(w):
            assert (value ^ mapping[i ^ (1 << j)]).bit_count() <= weight
    a = np.zeros(128, dtype=np.int32)
    for word, coeff in zip(left + right, w + [-1] * len(right), strict=True):
        assert a[region(word)] == 0
        a[region(word)] = coeff
    assert any(a[i] == -1 and i.bit_count() in (2, 6) for i in range(128))
    return a, tuple(sorted(signature))


def minor(rows, delete):
    """A nonzero residue proves a nonzero integer determinant."""
    a = [[int(x) for i, x in enumerate(row) if i not in (0, delete)] for row in rows]
    assert len(a) == 126 and all(len(r) == 126 for r in a)
    det = 1
    for j in range(126):
        r = next(i for i in range(j, 126) if a[i][j] % PRIME)
        if r != j:
            a[j], a[r] = a[r], a[j]
            det = -det
        pivot = a[j][j]
        det = det * pivot % PRIME
        inv = pow(pivot, -1, PRIME)
        for row in a[j + 1 :]:
            c = row[j] * inv % PRIME
            if c:
                for k in range(j + 1, 126):
                    row[k] = (row[k] - c * a[j][k]) % PRIME
    assert det
    return det


def export(folder, facets, edges):
    """Local files in the format used by published examples. No network access."""
    folder.mkdir(parents=True, exist_ok=False)
    specs = []
    for f in facets:
        name = f["name"]
        weights = f.get("lhs_weights", [1] * len(f["lhs"]))
        specs.append(
            dict(
                name=name,
                lhs=list(zip(f["lhs"], weights)),
                rhs=[[s, 1] for s in f["rhs"]],
                map_file=name + ".map",
                graphs_file=name + ".json",
            )
        )
        width = (len(f["rhs"]) + 7) // 8
        (folder / (name + ".map")).write_bytes(
            b"".join(x.to_bytes(width, "little") for x in f["map"])
        )
        graphs = []
        for terminals in f["paid"]:
            labels = dict(zip(terminals, LETTERS, strict=True))
            graphs.append(
                [
                    [labels.get(u, f"v{u}"), labels.get(v, f"v{v}"), w]
                    for u, v, w in edges
                ]
            )
        (folder / (name + ".json")).write_text(json.dumps(dict(graphs=graphs)))
    (folder / "facets.json").write_text(json.dumps(dict(facets=specs), indent=2) + "\n")


def mask(word):
    assert len(set(word)) == len(word) and set(word) <= set(LETTERS)
    return sum(1 << LETTERS.index(k) for k in word)


def reduced(bits):
    return min(bits, bits ^ 255)


def archive_rows(path):
    """Optional provenance check on the public list, including repeated terms."""
    assert sha256(path.read_bytes()).hexdigest() == (
        "5cea947380ca34c311c2a2f14e1ed962c68d9d583153fe8819ccd529d919171d"
    )
    rows = []
    with path.open(newline="", encoding="utf-8") as stream:
        for source in csv.DictReader(stream):
            q = [0] * 128
            for side, sign in zip(source["terms"].split(">="), (1, -1), strict=True):
                for item in side.split():
                    n, word = re.fullmatch(r"([0-9]*)([A-Z]+)", item).groups()
                    q[reduced(mask(word))] += sign * int(n or "1")
            q[0] = 0
            factor = gcd(*q)
            terms = [[m, x // factor] for m, x in enumerate(q) if x]
            rows.append([source["source"], source["entry"], terms])
    return rows


def comparison_signature(q):
    """An invariant. Equality of signatures is not used to infer equivalence."""
    rows = []
    for i in range(8):
        row = []
        for j in range(8):
            if i != j:
                row.append(sum(x for m, x in q if x > 0 and ((m >> i) ^ (m >> j)) & 1))
        rows.append(tuple(sorted(row)))
    return tuple(sorted(rows))


def change(move):
    """Add one alternating three-variable difference with a conditioning set."""
    a, b, c, w = map(mask, move)
    assert min(a, b, c, w) > 0
    assert a.bit_count() == b.bit_count() == c.bit_count() == 1
    assert a + b + c + w == a | b | c | w
    out = np.zeros(128, dtype=np.int32)
    for take in product((0, 1), repeat=3):
        region_bits = w + sum(k * t for k, t in zip((a, b, c), take))
        out[reduced(region_bits)] += (-1) ** sum(take)
    out[0] = 0
    return out


def check(record, facets, prior, panel):
    edges = contacts(record)
    read = tables(edges)
    assert len(panel["sets"]) == 1600 and len(panel["orders"]) == 8
    assignments = [
        tuple(vertices[i] for i in order)
        for order in panel["orders"]
        for vertices in panel["sets"]
    ]
    assert len(set(assignments)) == 12800
    paid, unit = np.stack([read(a) for a in assignments], axis=1)
    assert len(prior) == 103
    known = {comparison_signature(q) for _, _, q in prior}
    seeds = {tag: q for source, tag, q in prior if source in ("Target", "#7744")}
    assert len(known) == 63
    seen = set()
    results = {}
    for f in facets:
        name = f["name"]
        assert name not in results and re.fullmatch("O[0-9]{2}", name)
        coeff, sig = prove(f)
        assert all(k == 1 for k in f.get("lhs_weights", []))
        assert sig not in known and sig not in seen
        seen.add(sig)
        q = change(f["move"])
        for m, weight in seeds[f["seed"]]:
            q[m] += weight
        assert np.array_equal(q, coeff)
        assert sig == comparison_signature(list(enumerate(q)))
        hits = paid @ coeff
        control = unit @ coeff
        assert hits.min() == 0 and control.min() >= 0
        indices = f["indices"]
        assert len(set(indices)) == len(indices) == 126
        assert all(type(i) is int and 0 <= i < len(assignments) for i in indices)
        assert np.all(hits[indices] == 0)
        f["paid"] = [assignments[i] for i in indices]
        omit = next(i for i in range(1, 128) if coeff[i] < 0)
        results[name] = dict(
            omit=omit,
            det=minor(paid[indices], omit),
            tight=int(np.sum(hits == 0)),
            unit_tight=int(np.sum(control == 0)),
            lost=int(np.sum(control[indices] != 0)),
        )
        print(name, results[name], flush=True)
    assert len(results) == 17
    return edges, results


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true", help="use the stored Level 0 books")
    parser.add_argument("--prior", type=Path, help="check a local copy of the public inputs.csv")
    parser.add_argument("--export", type=Path, help="expand the certificates in a new folder")
    args = parser.parse_args()

    def load(stem):
        return json.loads((HERE / (stem + ".json")).read_text())

    record = load("receipts")
    if not args.offline:
        assert acquire() == record
        assert acquire(reverse=True)["entries"] == record["entries"]
        print("Both service orders agree with the stored receipts.", flush=True)
    facets, prior = load("facets"), load("reference")
    if args.prior:
        assert archive_rows(args.prior) == prior
    edges, results = check(record, facets, prior, load("panel"))
    assert results == load("results")
    if args.export:
        export(args.export, facets, edges)
    print("17 local certificates passed. No official score was requested.")


if __name__ == "__main__":
    main()
