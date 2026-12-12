"""Read observer 57's immutable origin book on the optically tested masks."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import fsum, log
from types import SimpleNamespace

from .... import engine
from ...row_26.operational_coarea.consensus_code import instrument as optics
from ...row_26.operational_coarea.consensus_code import stock_transfer as stock
from .screen_fraction import ARCHIVE, CENTER
from .star_response import HERE, require

Y = 57


def traces(ports, loads):
    """Two live schedules, the distance compiler and all duplicate offers."""
    runs = []
    for order in ("ascending", "descending"):
        histories, digest, _ = engine.reference.run(ports, loads, order)
        runs.append(digest)
    require(runs[0] == runs[1], "Order-dependent journal")
    journal = engine.observer_journal(ports, loads, Y)
    history = histories[Y]
    require(
        len(history) == journal["seal_version"]
        and history[-1].known == (1 << len(ports)) - 1,
        "Incomplete book",
    )
    routes = []
    payloads = []
    repeated = 0
    origins = set()
    for t, record in enumerate(history):
        for v in engine.reference.indices(record.added):
            require(v not in origins, "Repeated sharp reading")
            origins.add(v)
            require(engine.reference.read(record, v) == loads[v], "Changed load")
        if t:
            live = tuple(
                (slot, peer, version, tuple(engine.reference.indices(mask)))
                for slot, peer, version, mask in record.deliveries
            )
            expected = journal["versions"][t - 1]
            compiled = tuple(
                (
                    row["port_slot"],
                    row["supplier"],
                    row["supplier_version"],
                    tuple(j for j, _ in row["readings"]),
                )
                for row in expected["deliveries"]
            )
            require(live == compiled, "Supplier or version changed")
            routes.append(live)
        # At the seal the same earlier origins can be offered yet again.
        incoming = [
            histories[j][min(t, len(histories[j]) - 1)].known for _, j in ports[Y]
        ]
        fresh = 0 if t + 1 == len(history) else history[t + 1].added.bit_count()
        repeated += sum(item.bit_count() for item in incoming) - fresh
        payloads.append(tuple((v, loads[v]) for v in sorted(origins)))
    require(len(origins) == len(ports) and repeated > 0, "Missing repetition test")
    return tuple(routes), tuple(payloads), repeated


def read_books():
    w, _ = optics.release(1, CENTER, ARCHIVE)
    peers = optics.ordering(w, CENTER, 0)
    require(peers == [Y, 58, 56], "Pilot changed")
    outer = optics.neighbourhood(w, CENTER, peers)
    examples, seals = [], []
    receipt = sha256()
    for k, withheld in enumerate(peers):
        board = optics.enroll(w, CENTER, withheld)
        ports = [
            [(j, int(v)) for j, v in enumerate(row) if board["enrolled"][i, j]]
            for i, row in enumerate(w["peers"])
        ]
        # This preparation requires the whole sphere in one component.
        # rest_tree and the receiver's seal both check that requirement.
        chart = SimpleNamespace(**board, member=[True] * len(ports))
        paths = optics.rest_tree(chart, CENTER, peers)
        summary = set()
        cache = {}
        for word in optics.openings(k):
            sites, bonds = optics.regional_input(CENTER, peers, outer, k, word)
            _, charges = optics.balance(CENTER, peers, paths, sites, bonds)
            # Choose one color for each compensating +1/3 donor. All other
            # exterior sites carry the neutral upper single, also of load one.
            labels = [sites.get(i, 1 if i in charges else 4) for i in range(len(ports))]
            require(
                all(
                    optics.CHARGE[label] == charges.get(i, 0)
                    for i, label in enumerate(labels)
                ),
                "Wrong charged preparation",
            )
            loads = [optics.load(j) for j in labels]
            # The renewal kernel only receives mutual ports and sharp loads.
            # Reuse the trace for identical inputs, never for a new alphabet.
            key = tuple(loads)
            if key not in cache:
                cache[key] = traces(ports, loads)
            routes, payloads, repeated = cache[key]
            summary.add((len(payloads), repeated))
            receipt.update(json.dumps((k, word, routes, payloads[-1])).encode())
            examples.append((k, word[1], word[2], routes, payloads))
        require(len(summary) == 1, "Nonconstant acquisition depth on a mask")
        seal, repeated = next(iter(summary))
        seals.append(
            dict(
                closed=withheld,
                seal=seal,
                inserted=len(ports) - 1,
                repeated_offers_including_seal=repeated,
            )
        )
    require(len(examples) == 105, "Incomplete optical sample")
    return examples, seals, receipt.hexdigest()


def factors(n):
    out = Counter()
    prime = 2
    while prime * prime <= n:
        while n % prime == 0:
            out[prime] += 1
            n //= prime
        prime += 1
    if n > 1:
        out[n] += 1
    return out


def derivatives(samples):
    """Tangent probabilities per unit change in P(first port closed)."""
    b, c = stock.independent_tilt()

    def normalize(scores):
        mean = Q(sum(scores), len(scores))
        delta = [Q(z - mean, len(scores)) for z in scores]
        dx = sum(t for t, r in zip(delta, samples, strict=True) if r[0] == 0)
        require(dx > 0 and sum(delta) == 0, "No source displacement")
        return [t / dx for t in delta]

    return {
        "calibrated": normalize([b[i] + c[j] for _, i, j, *_ in samples]),
        "compensated": normalize([compensated(i, j) for _, i, j, *_ in samples]),
        "vacancy": normalize([int(i == 0) for _, i, *_ in samples]),
        "mask": normalize([int(k == 0) for k, *_ in samples]),
    }


def compensated(b, c):
    return {(0, 0): 2, (4, 0): -6, (4, 4): 3}.get((b, c), 0)


def classify(keys, paths):
    """Exact dH/dx as coefficients of logs of primes, at equal word weights."""
    sizes = Counter(keys)
    slopes = {}
    for name, direction in paths.items():
        grouped = Counter()
        for key, delta in zip(keys, direction, strict=True):
            grouped[key] += delta
        result = Counter()
        for key, num in sizes.items():
            for prime, power in factors(num).items():
                result[prime] -= grouped[key] * power
        slopes[name] = {str(p): str(v) for p, v in sorted(result.items()) if v}
    return dict(
        symbols=len(sizes),
        entropy_nats=round(fsum(-(n / 105) * log(n / 105) for n in sizes.values()), 12),
        log_coefficients=slopes,
    )


def run():
    samples, seals, digest = read_books()
    paths = derivatives(samples)
    keys = {}
    for t in range(max(s["seal"] for s in seals)):
        keys[t] = [
            (route[:t], payload[min(t, len(payload) - 1)])
            for _, _, _, route, payload in samples
        ]
    changes, previous = {}, {}
    for t, values in keys.items():
        reports = {
            "routes": classify([r for r, _ in values], paths),
            "sharp_journal": classify(values, paths),
        }
        if reports != previous:
            changes[t] = reports
        previous = reports
    full = keys[max(keys)]
    # Test the entire relation on the 105 openings, including coincidences
    # across masks. A selector may act only on the journal's actual atoms.
    sharp = [(k, optics.load(b), optics.load(c)) for k, b, c, *_ in samples]
    require(
        len(set(zip(sharp, full, strict=True))) == len(set(full)) == len(set(sharp)),
        "Journal is not equivalent to the three sharp classes",
    )
    require(
        len(set(zip([a[0] for a in samples], [r for r, _ in keys[2]], strict=True)))
        == len({r for r, _ in keys[2]})
        == 3,
        "Routes did not resolve the signed labels",
    )
    plus_charges = [
        (key, optics.CHARGE[b], optics.CHARGE[c])
        for key, (_, b, c, *_) in zip(full, samples, strict=True)
    ]
    early = [(k, k == 2 and b == 0) for k, b, *_ in samples]
    late = [(k, b == 0) for k, b, *_ in samples]
    for report, source in ((early, keys[2]), (late, full)):
        require(
            len(set(zip(report, source, strict=True))) == len(set(source)),
            "Extra flag was not measurable at the stated version",
        )
    compare = {
        "vacancy_flag_when_B_reported_by_version_2": classify(early, paths),
        "vacancy_flag_by_seal": classify(late, paths),
        "terminal_loads_only": classify([p for _, p in full], paths),
        "journal_with_external_B_C_charges": classify(plus_charges, paths),
        "all_microletters": classify([(k, b, c) for k, b, c, *_ in samples], paths),
        "reread": classify([(s, s) for s in full], paths),
    }
    require(compare["reread"] == previous["sharp_journal"], "New data on reread")
    for path in ("vacancy", "compensated", "calibrated"):
        require(
            compare["vacancy_flag_by_seal"]["log_coefficients"][path]
            == {"2": "3", "3": "3"},
            "Unexpected five-letter code response",
        )
        require(
            compare["vacancy_flag_when_B_reported_by_version_2"]["log_coefficients"][
                path
            ]
            == {"2": "3/2", "3": "3/2", "7": "1/2"},
            "Unexpected early code response",
        )
    require(
        previous["routes"]["log_coefficients"] == {n: {"7": "1"} for n in paths},
        "Lost the optical signal",
    )
    require(
        compare["journal_with_external_B_C_charges"]["log_coefficients"]["calibrated"]
        == {"3": "3/7"},
        "Different response with additional charges",
    )
    return dict(
        observer=Y,
        source_manifest_sha256=optics.run.MANIFESTS[1],
        source_journal_sha256=optics.JOURNALS[1],
        new_receiver_sha256=digest,
        sharp_atoms=[list(row) + [n] for row, n in sorted(Counter(sharp).items())],
        seals=seals,
        readings_at_first_changed_version=changes,
        channels=compare,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    text = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if parser.parse_args().verify:
        require(
            (HERE / "renewal-57.json").read_text() == text, "Changed pilot comparison"
        )
        print(
            "Verified 105 receiver books, three acquisition comparisons and four source variations"
        )
    else:
        print(text, end="")
