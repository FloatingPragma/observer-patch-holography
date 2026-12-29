"""Measure quadrature on nested funding boundaries under phase comparisons between donors."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = HERE.parent
remote = run_path(str(LAB / "read_remote.py"))
read = remote["read"]
CORE = (0, 2, 4, 6)


def covariance(x, y):
    n = len(x)
    return sum(a * b for a, b in zip(x, y, strict=True)) / n - sum(x) * sum(y) / n**2


def acquire():
    suite = read["load"](LAB / "pattern-books.json.gz")
    fresh = read["load"](LAB / "fresh-remote-books.json.gz")
    out = {}
    prefixes = {}
    for seed in (1500, 1504):
        src = (
            remote["get_source"](seed) if seed == 1500 else fresh["sources"][str(seed)]
        )
        cold = {int(h): s for h, s in src["sites"].items()}
        (sink,) = {v for s in cold.values() for v in s["near"] if v not in cold}
        cuts = list(read["rims"](cold, sink))
        gates = {v for _, v in cuts[8][1]}
        halo = sorted(cuts[8][0] - cuts[7][0])[:4]
        assert halo == [26, 30, 62, 64]
        layers = {
            h: i
            for i, (region, edges) in reversed(list(enumerate(cuts)))
            for h in region
        }
        for m in range(16):
            prefix = read["book"](src["modes"]["location"]["runs"][str(m)]["words"])
            sites = read["after_source"](cold, prefix)
            bits = tuple(sites[h]["debit"] - sites[h]["credit"] - 3 for h in CORE)
            assert all(b in (0, 1) for b in bits)
            marks = tuple(Q(2 * b - 1, 2) for b in bits)
            assert marks == tuple(Q(1, 2) - ((m >> i) & 1) for i in range(4))
            prefixes[seed, m] = tuple(prefix.get(h, b"") for h in halo)
            for k in range(16):
                key = f"{seed}/{m}/{k}"
                raw = suite["books"][key]
                early = read["book"](suite["early"][key + "/during"]["tapes"]["early"])
                during = read["after_source"](sites, early)
                after = read["after_source"](during, read["book"](raw["probes"]))
                late = read["book"](raw["late"])
                pre, _ = read["payments"](sites, early)
                post, _ = read["payments"](after, late)
                _, _, c, o, tickets = remote["measure"](sites, early, raw, cuts, gates)

                def net(flow, h):
                    return sum(n * ((u == h) - (v == h)) for (u, v), n in flow.items())

                contributions = []
                for i, h in enumerate(halo):
                    a, b = net(pre, h), net(post, h)
                    assert a + b == 2 and min(a, b) >= 0
                    value = Q(a - b, 2)
                    assert value == (-2 * marks[i] if k >> i & 1 else 0)
                    contributions.append(value)
                assert c == sum(marks) and o == c + sum(contributions)
                target = next(dst[0] for ticket, _, dst in tickets if ticket[0] == 43)
                out[seed, m, k] = (c, o, tuple(contributions), marks, layers[target])
    return out, prefixes


def menu(m, pairs, disagree):
    return sum(1 << i for i, j in pairs if (bool((m >> i ^ m >> j) & 1) == disagree))


def experiment(rows, seed, pairs, disagree):
    selected = [rows[seed, m, menu(m, pairs, disagree)] for m in range(16)]
    for c, o, ann, marks, dst in selected:
        for i, j in pairs:
            predicted = marks[j] - marks[i] if disagree else -(marks[i] + marks[j])
            assert ann[i] == predicted
    c, o = zip(*[(x[0], x[1]) for x in selected], strict=True)
    a = [sum(x[2]) for x in selected]
    assert sum(c) == sum(a) == sum(o) == 0
    n = len(pairs)
    values = tuple(covariance(v, w) for v, w in [(c, c), (a, a), (c, a), (o, o)])
    expected = (
        1,
        Q(n, 2),
        0 if disagree else -Q(n, 2),
        1 + Q(n if disagree else -n, 2),
    )
    assert values == expected
    return Counter(a), sum(row[4] == 6 for row in selected), values


def local_books(prefixes, head, partner, seed, with_bit=False):
    groups = {}
    for m in range(16):
        p = prefixes[seed, m][head]
        word = (p, (m >> head) & 1) if with_bit else p
        expected = bool(((m >> head) ^ (m >> partner)) & 1)
        groups.setdefault(word, {True: [], False: []})[expected].append(m)
    collision = next(
        ((v[False][0], v[True][0]) for v in groups.values() if v[True] and v[False]),
        None,
    )
    return collision


def check():
    rows, prefixes = acquire()
    pairs = [(p,) for p in permutations(range(4), 2)]
    doubles = [
        (p[0], q[0]) for p, q in combinations(pairs, 2) if len(set(p[0] + q[0])) == 4
    ]
    assert len(pairs) == len(doubles) == 12
    result = {}
    for seed in (1500, 1504):
        fixed_cov = []
        for k in range(16):
            cs = [rows[seed, m, k][0] for m in range(16)]
            inc = [sum(rows[seed, m, k][2]) for m in range(16)]
            assert not sum(cs) and not sum(inc)
            cov = covariance(cs, inc)
            assert cov == -Q(k.bit_count(), 2) and covariance(inc, inc) == k.bit_count()
            fixed_cov.append(str(cov))
        profiles = {}
        for pairing in [*pairs, *doubles]:
            a, n, v = experiment(rows, seed, pairing, True)
            b, k, w = experiment(rows, seed, pairing, False)
            assert a == b
            label = " ".join(f"{i},{j}" for i, j in pairing)
            profiles[label] = [n, k]
        identifiable = {}
        for pair in pairs:
            i, j = pair[0]
            identifiable[f"{i},{j}"] = [
                local_books(prefixes, i, j, seed, aug) for aug in (False, True)
            ]
        result[str(seed)] = dict(
            disjointPairMenus=len(profiles),
            fixedCovariances=fixed_cov,
            inwardArrivalsAt43=profiles,
            undecidablePlacementPairs=identifiable,
        )
    return result


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Enable assertions")
    output = json.dumps(check(), indent=2) + "\n"
    path = HERE / "results.json"
    if args.record:
        path.write_text(output)
    assert path.read_text() == output
    print(
        "All measured shell sums, conditional source contrasts, local comparisons and new probe tests passed."
    )
