"""Compare every owner's first vacancy with transported weak and coloured packets."""

from __future__ import annotations

import argparse
import json
import subprocess
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import chain, combinations, pairwise, product
from pathlib import Path

import networkx as nx
import numpy as np

from ...row_13.released_field.complete_sphere import Meter, enrollment, require
from .measure import HERE, MANIFESTS, OLD, PROBE, RELEASE, SOURCE, TIPS, colour_arms

# Integer arithmetic for every pulse, including changed electrodes.
UNIT = 42
PAIRS = ((0, 4), (9, PROBE))


def units(values):
    return [str(F(x, UNIT)) for x in values]


class Book:
    def __init__(self, graph, prior):
        self.g = graph
        self.meter = Meter(graph)
        self.n = len(graph)
        self.edges = sorted(tuple(sorted(e)) for e in graph.edges)
        self.index = {
            (x, y): (k, s)
            for k, (i, j) in enumerate(self.edges)
            for x, y, s in [(i, j, 1), (j, i, -1)]
        }
        self.tree = nx.Graph(prior["tree"])
        require(
            set(self.tree) == set(graph)
            and nx.is_tree(self.tree)
            and all(graph.has_edge(*e) for e in self.tree.edges),
            "Return tree",
        )
        self.spare = prior["unmoved_spare"]
        self.target = prior["receivers"]
        self.routes = {}
        self.fixed = (
            set(OLD) | {PROBE, self.spare} | set(chain.from_iterable(self.target))
        )
        self.extra, self.sink = sorted(set(self.g) - self.fixed)[:2]

    def path(self, a, b):
        if (a, b) not in self.routes:
            route = nx.shortest_path(self.tree, a, b)
            self.routes[a, b] = [(x, y, *self.index[x, y]) for x, y in pairwise(route)]
        return self.routes[a, b]

    def swap(self, a, b, labels, f, table):
        legs = self.path(a, b)
        for i, j, k, s in legs + legs[-2::-1]:
            f[k] += s * table[labels[i]][labels[j]]
            labels[i], labels[j] = labels[j], labels[i]

    def incident(self, f):
        d = [0] * self.n
        for (a, b), v in zip(self.edges, f, strict=True):
            d[a] += v
            d[b] -= v
        return d

    def calibration(self, b):
        """Construct both a tree solution and the orthogonal gradient solution."""
        require(sum(b) == 0, "Impossible reciprocal calibration")
        z = [0] * len(self.edges)
        for i, y in enumerate(b):
            for _, _, k, s in self.path(i, 0):
                z[k] += s * y
        v = self.meter.exact @ np.array(b, dtype=object)
        grad = [v[a] - v[c] for a, c in self.edges]
        den = self.meter.den
        require(
            self.incident(z) == b and self.incident(grad) == [den * x for x in b],
            "Calibration on every owner",
        )
        require(
            sum(t * (x * den - t) for t, x in zip(grad, z, strict=True)) == 0,
            "Cycle difference",
        )
        return {
            "vacancy_nonzero": {str(i): str(F(y, UNIT)) for i, y in enumerate(b) if y},
            "tree_offsets": [
                [a, c, str(F(x, UNIT))]
                for (a, c), x in zip(self.edges, z, strict=True)
                if x
            ],
            "gradient_half_norm_squared": str(
                F(sum(x * x for x in grad), 2 * (UNIT * den) ** 2)
            ),
        }


def trial(
    book, arm, colours, native, table, *, transported=False, extra=False, offset=False
):
    """Use each owner only at its own home, service, delivery or vacancy record."""
    first, second = arm["first"], arm["second"]
    labels = [0] * book.n
    f = [0] * len(book.edges)
    if offset:
        f[book.index[0, 4][0]] = UNIT // 6
    for i, x in zip(TIPS, colours, strict=True):
        labels[i] = x
    if extra:
        labels[book.extra] = 1
    for pair, reverse in zip(PAIRS, (first, second), strict=True):
        labels[pair[0 if transported else reverse]] = 6
    home = book.incident(f)
    vacant = {i: home[i] for i, x in enumerate(labels) if x == 0}
    for pair, reverse in zip(PAIRS, (first, second), strict=True):
        if reverse and transported:
            book.swap(*pair, labels, f, table)
    prior = f.copy()

    # Calibrate the initial and resulting probe by independent copies.
    def read_probe():
        x, y = labels.copy(), f.copy()
        before = book.incident(y)[book.spare]
        book.swap(PROBE, book.spare, x, y, table)
        amount = book.incident(y)[book.spare] - before
        book.swap(PROBE, book.spare, x, y, table)
        require((x, y) == (labels, f), "Probe inverse")
        return amount

    entrance = read_probe()
    for j, (a, b) in enumerate(PAIRS):
        x, y = labels[a], labels[b]
        (term,) = [
            t
            for t in native["repair"][x][y]
            if t["left"] == arm["labels"][2 * j] and t["coin"] == arm["coins"][j]
        ]
        require(arm["collars"][j] == term["collar"], "Strict collar")
        k, s = book.index[a, b]
        f[k] += s * term["changeThirds"] * (UNIT // 3)
        labels[a], labels[b] = term["left"], term["right"]
    exit_amount = read_probe()
    require(entrance - exit_amount == arm["total"] * (UNIT // 3), "Exterior pulse")
    forecast = [F(-exit_amount + sum(d) * (UNIT // 3), 3) for d in arm["contrasts"]]
    formed = book.incident(f)
    for a, b in zip(OLD, chain.from_iterable(book.target), strict=True):
        book.swap(a, b, labels, f, table)
    delivered = book.incident(f)
    require(all(labels[i] == 0 for i in OLD), "Discharged sites")
    relative = [
        (i, j, F(v - w, UNIT // 3))
        for (i, j), v, w in zip(book.edges, f, prior, strict=True)
        if w != v
    ]
    book.swap(PROBE, book.spare, labels, f, table)
    if extra:
        book.swap(book.extra, book.sink, labels, f, table)
    final = book.incident(f)
    for i, x in enumerate(labels):
        if x == 0:
            require(vacant.setdefault(i, final[i]) == final[i], "Repeated vacancy")
    require(set(vacant) == set(book.g), "Every observer has supplied a vacancy")
    b = [vacant[i] for i in book.g]
    require(
        all(v - b[i] == table[0][labels[i]] for i, v in enumerate(final)),
        "Final corrected owner readings",
    )

    def cuts(d, groups):
        return [sum(d[i] - b[i] for i in row) for row in groups]

    observed = cuts(delivered, book.target)
    require(
        observed == cuts(formed, SOURCE) and cuts(delivered, SOURCE) == [0] * 3,
        "Source and remote cuts",
    )
    return b, forecast, observed, relative, entrance, exit_amount


def odd_returns(book, words, table):
    """Keep sharp electric output when comparing idle with a returned tip exchange."""
    rates = {}
    for a, b in combinations(TIPS, 2):
        overlap = 0
        for word, amplitude in words.items():
            labels = [0] * book.n
            f = [0] * len(book.edges)
            for i, x in zip(TIPS, word, strict=True):
                labels[i] = x
            labels[0] = labels[9] = 6
            book.swap(a, b, labels, f, table)
            if not any(f):
                overlap += amplitude * words.get(tuple(labels[i] for i in TIPS), 0)
        rates[a, b] = F(len(words) - overlap, 2 * len(words))
    return rates


def programme(archive, ldc):
    graph = enrollment(archive)
    prior_raw = (HERE / "readings.json").read_bytes()
    prior = json.loads(prior_raw)
    book = Book(graph, prior)
    extra = [str(ldc)] if ldc else []
    raw = subprocess.check_output(["node", str(HERE / "formation.mjs"), *extra])
    weak = json.loads(raw)
    native = json.loads(
        subprocess.check_output(
            [
                "node",
                str(
                    HERE.parents[2]
                    / "particles/standard_model/quark_flavour/columns.mjs"
                ),
                *extra,
            ]
        )
    )
    require(
        weak["unit"] == 3
        and sha256(raw).hexdigest() == prior["weak_forecast_sha256"]
        and native["wasm_sha256"] == prior["wasm_sha256"] == weak["wasm_sha256"]
        and native["reader_sha256"] == prior["reader_sha256"]
        and prior["level1_manifest_sha256"] == MANIFESTS["level1"],
        "Prior inputs",
    )
    table = [
        [terms[0]["changeThirds"] * (UNIT // 3) for terms in row]
        for row in native["exchange"]
    ]
    q = table[0]
    for x, y in product(range(7), repeat=2):
        (term,) = native["exchange"][x][y]
        require(
            (term["left"], term["right"], term["amplitudeHalves"], term["collar"])
            == (y, x, 2, None)
            and table[x][y] == q[y] - q[x],
            "Whole native exchange",
        )
    require(q[0] == q[4] == 0 and q[5] == q[6] == -UNIT, "Weak transfer standard")
    words, pairs, _ = colour_arms()
    reports = prior["both_coins_zero"]

    def key(arm):
        return (
            PAIRS[0][arm["first"]],
            "double" if arm["second"] else "vacant",
            tuple(arm["labels"]),
        )

    ledger = {
        (r["first_double"], r["outward_probe_begins"], tuple(r["centre_labels"])): r
        for r in reports
    }
    require(len(ledger) == 16, "Distinct formation reports")
    by_home = {}
    transported_home = None
    counts = Counter()
    results = []
    for arm in weak["alternatives"]:
        report = ledger[key(arm)]
        for word in words:
            b, forecast, observed, current, entrance, exit_amount = trial(
                book, arm, word, native, table
            )
            require(
                current == [tuple(x) for x in report["ending_nonzero_links"]]
                and units(observed) == report["carried"],
                "Earlier delivery",
            )
            require(
                forecast == observed and sum(forecast) in (0, UNIT),
                "Repaired prediction",
            )
            require(
                sum(b) == 0 and by_home.setdefault(key(arm)[:2], b) == b,
                "One zero per home",
            )
            kept = trial(book, arm, word, native, table, transported=True)
            if transported_home is None:
                transported_home = kept[0]
            require(
                kept[0] == transported_home
                and kept[1:] == (forecast, observed, current, entrance, exit_amount),
                "Single shared zero after real reversals",
            )
            counts["fresh_home"] += 1
            counts["same_home_booked_reversals"] += 1
        if arm["coins"] == [0, 0]:
            results.append(
                {
                    "first_double": key(arm)[0],
                    "probe_entrance_and_exit": units([entrance, exit_amount]),
                    "weak_outputs": [*arm["labels"], arm["probe"]],
                    "uncorrected_forecast": report["prediction"],
                    "probe_forecast": units(forecast),
                    "corrected_source_and_recipient": units(observed),
                }
            )
    require(len(results) == 16, "Coverage")
    require(len(set(map(tuple, by_home.values()))) == 4, "Distinct counter resets")
    native_odd = odd_returns(book, words, table)
    require(
        [p for p, v in native_odd.items() if v == 1] == pairs,
        "Pairs recovered on native returns",
    )
    shifted = trial(
        book, weak["alternatives"][0], next(iter(words)), native, table, offset=True
    )
    require(
        shifted[0] != transported_home
        and sum(shifted[0]) == 0
        and shifted[1] == shifted[2],
        "Offset covariance",
    )
    controls = []
    for x, extra_stock in [
        (0, False),
        (7, False),
        (28, False),
        (42, False),
        ((0, 14, 28), False),
        ((7, 7, 28), False),
        (q[1], True),
        (12, True),
    ]:
        changes = (x, x, x) if isinstance(x, int) else x
        charges = q.copy()
        charges[1:4] = changes
        changed = [[charges[b] - charges[a] for b in range(7)] for a in range(7)]
        odd = odd_returns(book, words, changed)
        residual = 2 * UNIT - 2 * sum(changes) - extra_stock * changes[0]
        same = 0
        samples = 0
        offsets = set()
        for arm in weak["alternatives"]:
            if arm["coins"] != [0, 0]:
                continue
            for word in words:
                b, forecast, observed, _, _, _ = trial(
                    book, arm, word, native, changed, extra=extra_stock
                )
                require(sum(b) == residual, "Vacancy residual")
                if key(arm)[:2] == (0, "vacant"):
                    offsets.add(tuple(b))
                same += int(forecast == observed)
                samples += 1
        # Omitting one owner's vacancy lets its equation absorb any residual.
        incomplete = b.copy()
        incomplete[book.sink] -= residual
        book.calibration(incomplete)
        require(
            (same == samples) == (changes == (q[1],) * 3)
            and (all(odd[p] == 1 for p in pairs)) == (len(set(changes)) == 1),
            "Changed source or meter",
        )
        controls.append(
            {
                "colour": units(changes),
                "extra_colour": extra_stock,
                "vacancy_sum": str(F(residual, UNIT)),
                "one_missing_vacancy_fits": True,
                "distinct_vacancy_vectors_at_fixed_home": len(offsets),
                "odd_on_pairs": [str(odd[p]) for p in pairs],
                "all_three_agree": same,
                "tested": samples,
            }
        )
    return {
        "release": RELEASE,
        "level1_manifest_sha256": MANIFESTS["level1"],
        "wasm_sha256": native["wasm_sha256"],
        "reader_sha256": native["reader_sha256"],
        "delivery_receipt_sha256": sha256(prior_raw).hexdigest(),
        "owners": len(graph),
        "seams": len(book.edges),
        "weak_unit_raw": weak["unit"],
        "counts": dict(counts),
        "probe_comparison": results,
        "native_odd_histogram": {
            str(k): v for k, v in Counter(native_odd.values()).items()
        },
        "reset_calibrations": {
            f"double_{a}_probe_{p}": book.calibration(b)
            for (a, p), b in by_home.items()
        },
        "booked_reversals_calibration": book.calibration(transported_home),
        "offset_0_to_4_plus_one_sixth": book.calibration(shifted[0]),
        "control_extra_owner": book.extra,
        "missing_vacancy_owner": book.sink,
        "controls": controls,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    record = programme(args.archive, args.ldc)
    out = HERE / "vacancies.json"
    if args.write:
        out.write_text(json.dumps(record, indent=2) + "\n")
    else:
        require(record == json.loads(out.read_bytes()), "Vacancy comparison changed")
    print(record["counts"], record["native_odd_histogram"])
