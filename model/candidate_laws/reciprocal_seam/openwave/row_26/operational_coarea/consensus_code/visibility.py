"""Price the records a central observer can distinguish during the first five renewals."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import fsum, log
from pathlib import Path

import numpy as np

from ..... import engine
from ...agreed_records.replay import read_kernel
from ...rim_capacity.acquire import outside_readers
from .instrument import (
    CHARGE,
    HERE,
    JOURNALS,
    enroll,
    load,
    neighbourhood,
    release,
    require,
    run,
)
from .stock_transfer import independent_tilt

OBS = engine.reference
VERSION = (1, 4, 5)
PUBLIC = (
    "mask",
    "catalog_1",
    "catalog_4",
    "catalog_5",
    "sealed",
    "vacancy",
    "charge",
    "catalog_5_and_charge",
    "outside",
)


def service_plan(wiring, x, peers, closed):
    """Re-seal only the central enrollments. Give X and its three peers the first ballots."""
    w = enroll(wiring, x, closed)
    graph = [list(map(int, row)) for row in w["peers"]]
    n = len(graph)
    order = [x, *peers, *sorted(set(range(n)) - {x, *peers})]
    position = dict(zip(order, range(n), strict=True))
    last = [0] * n
    services = []
    for a in order:
        for b in sorted(graph[a], key=position.get):
            if position[b] <= position[a]:
                continue
            s, t = graph[a].index(b), graph[b].index(a)
            depth = 0
            if w["enrolled"][a, s]:
                footprint = [a, b, *graph[a], *graph[b]]
                depth = 1 + max(last[j] for j in footprint)
                for j in footprint:
                    last[j] = depth
            services.append((a, b, s, t, depth))
    return services


def native(wiring, plan, stocks, kernel):
    """Project the native repair columns to the paired Book fields used by native_inputs.

    The low four bits of a contact encode the incident pre-service loads.
    Abstentions are marked separately and are never supplied to a reader.
    """
    n = len(stocks)
    rows = np.zeros((n, 48), dtype=np.uint8)
    rows[:, 0] = list(map(load, stocks))
    live = stocks.copy()
    birth = []
    for a, b, s, t, depth in plan:
        u, v = live[a], live[b]
        status = 3
        if depth:
            col = kernel["columns"][f"{u},{v}"]
            outcomes = {(load(i), load(j)) for i, j, _, _ in col}
            require(
                len(outcomes) == 1 and sum(r[3] for r in col) == 4,
                "Different sharp history",
            )
            status = int(outcomes != {(load(u), load(v))})
            if status:
                birth.append((a, b))
            # The two weak exits have the same loads. Every remaining contact
            # of either stock is quiet, so either exit yields the same journal.
            live[a], live[b] = col[0][:2]
            rows[a, 7] |= 1 << s
            rows[b, 7] |= 1 << t
        for i, j, p, q in ((a, s, u, v), (b, t, v, u)):
            rows[i, 4 + j] = load(p) | (load(q) << 2) | (status << 4)
            rows[i, 8 + 2 * j : 10 + 2 * j] = [depth % 256, depth // 256]

    def decode():
        return engine.native_inputs(wiring["peers"], wiring["back"], rows)

    ports, loads = decode()
    # The C++ diagnostic row can have operands even where there was no
    # mutual comparison. Erase every such operand and require identical inputs.
    panel = rows[:, 4:7]
    panel[panel >> 4 == 3] = 48
    require(decode() == (ports, loads), "Used an unobserved operand")
    return ports, loads, birth


def published(history):
    """An owner sees its own initial load, and the messages in each committed entry."""
    return tuple(
        tuple(
            (
                slot,
                peer,
                step,
                tuple((j, OBS.read(entry, j)) for j in OBS.indices(bits)),
            )
            for slot, peer, step, bits in entry.deliveries
        )
        for entry in history[1:]
    )


def chain(logs, center, origin):
    """Reconstruct the supply path backwards using only each contacted observer's replies."""
    index = center
    steps = []
    while index != origin:
        (found,) = [
            (at, peer, parent, z)
            for at, msgs in enumerate(logs[index], 1)
            for _, peer, parent, notes in msgs
            for label, z in notes
            if label == origin
        ]
        at, peer, parent, z = found
        require(
            parent == at - 1
            and (not steps or steps[-1][0] == at + 1 and steps[-1][2] == z),
            "Broken report chain",
        )
        steps.append((at, index, z))
        index = peer
    require(steps[-1][0] == 1, "Missing final supplier")
    return [center, *[row[1] for row in steps[1:]], origin]


def read_journal(ports, loads, x, peers):
    """Literal versioned writes with opposite dispatches and a compiled cross-check."""
    histories, _, _ = OBS.run(ports, loads, "ascending", reference_digest=False)
    opposite, _, _ = OBS.run(ports, loads, "descending", reference_digest=False)
    require(histories == opposite, "Dispatch-dependent observations")
    logs = [published(h) for h in histories]
    actual = logs[x]
    j = engine.observer_journal(ports, loads, x)
    compiled = tuple(
        tuple(
            (
                d["port_slot"],
                d["supplier"],
                d["supplier_version"],
                tuple(map(tuple, d["readings"])),
            )
            for d in v["deliveries"]
        )
        for v in j["versions"]
    )
    require(
        actual == compiled and j["initial_load"] == 2, "Different observer transcript"
    )
    direct = {a for _, a, _, _ in actual[0]}
    (missing,) = set(peers) - direct
    paths = [chain(logs, x, s) for s in peers[1:]]
    for path in paths:
        z = OBS.read(histories[x][len(path) - 1], path[-1])
        require(
            OBS.read(histories[path[-1]][0], path[-1]) == z,
            "Home did not attest report",
        )
    return peers.index(missing), paths, actual


def lookup(log, origin, version):
    values = [
        z
        for d in log[:version]
        for _, _, _, notes in d
        for i, z in notes
        if i == origin
    ]
    require(len(values) <= 1, "Duplicate incoming origin")
    return values[0] if values else None


def price(groups, score, small):
    """Squared response per unit mean-square score on a public partition."""
    n = len(score)
    mean = F(sum(score), n)
    square = F(0)
    response = F(0)
    for group in groups:
        z = F(sum(score[i] for i in group), len(group)) - mean
        square += z * z * len(group) / n
        response += z * sum(small[i] for i in group) / n
    require(square > 0, "Unused score")
    return response**2 / square


def divergence(groups, weights):
    return fsum(
        float(m) * log(float(m * len(weights) / len(g)))
        for g in groups
        if (m := F(sum(weights[i] for i in g), sum(weights)))
    )


def costs(rows, records):
    B, C = independent_tilt()
    result = {}
    require(
        len(rows) == 105 and [k for k, _, _ in rows] == [0] * 7 + [1] * 49 + [2] * 49,
        "Different acceptance rule",
    )
    experiments = {
        "vacancy_only": [int(b == 0) for _, b, _ in rows],
        "neutral_shift": [int(b == 0) - int(b == 4) for _, b, _ in rows],
        "calibrated": [B[b] + C[c] for _, b, c in rows],
    }
    weights = [(202 + B[b]) * (202 + C[c]) for _, b, c in rows]
    for j, name in enumerate(PUBLIC):
        classes = defaultdict(list)
        for i, r in enumerate(records):
            classes[r[j]].append(i)
        groups = list(classes.values())
        uncertain = sum(len({rows[i][1] == 0 for i in g}) > 1 for g in groups)
        variances = {
            k: str(price(groups, score, [row[0] == 0 for row in records]))
            for k, score in experiments.items()
        }
        result[name] = dict(
            distinct=len(groups),
            ambiguous_B_vacancy=uncertain,
            variance=variances,
            plus_KL_nats=round(divergence(groups, weights), 13),
        )
    return result


def acquire(w, center, peers, kernel):
    outer = neighbourhood(w, center, peers)
    reader, _, digest = outside_readers([(p, outer[p][0]) for p in peers[1:]])
    require(digest == kernel["digest"], "Unmatched charge pilot")
    seats = set(outer) | {center} | {b for ports in outer.values() for b in ports}
    rows, records, route = [], [], []
    transcripts = {}
    for m, closed in enumerate(peers):
        plan = service_plan(w, center, peers, closed)
        first = next(b for a, b, _, _, d in plan if a == center and d)
        observed = set()
        for b, c in product(range(7), repeat=2):
            # Every peripheral stock has load one. Fill otherwise unspecified
            # homes with upper singles. Compensating colours also have load one.
            stocks = [4] * w["owners"]
            for i, label in zip([center, *peers], [6, 0, b, c], strict=True):
                stocks[i] = label
            distinct = sorted(set(range(w["owners"])) - seats)
            n = -sum(CHARGE[stocks[p]] for p in [center, *peers])
            for i in distinct[:n]:
                stocks[i] = 1
            ports, loads, birth = native(w, plan, stocks, kernel)
            if (center, first) not in birth:
                continue
            require(birth == [(center, first)], "Unexpected background birth")
            key = (closed, tuple(loads))
            if key not in transcripts:
                transcripts[key] = read_journal(ports, loads, center, peers)
            k, paths, history = transcripts[key]
            require(k == m, "Wrong enrolled address")
            observed.add(tuple(map(tuple, paths)))
            currents = tuple(table[z] for table, z in zip(reader, (b, c), strict=True))
            both = tuple(lookup(history, a, 5) for a in peers[1:])
            require(
                both == tuple(v[0] for v in currents),
                "Version five missed or changed load",
            )
            charges = tuple(v[1] for v in currents)
            rows.append((k, b, c))
            records.append(
                (
                    k,
                    *[(k, history[:j]) for j in VERSION],
                    (k, history),
                    (k, both[0] == 0),
                    (k, charges),
                    (k, history[:5], charges),
                    (k, currents),
                )
            )
        (paths,) = observed
        route.append(dict(closed=closed, paths_to_B_C=paths))
    require(len(transcripts) == 21, "Changed projected sector")
    index = {
        key: dict(zip(PUBLIC, r, strict=True))
        for key, r in zip(rows, records, strict=True)
    }
    controls = []
    for u, v in ((0, 4), (1, 4), (1, 2)):
        a, b = index[1, u, 0], index[1, v, 0]
        controls.append(
            dict(
                labels=[u, v],
                distinguished_by=[name for name in PUBLIC if a[name] != b[name]],
            )
        )
    missing = peers[1]
    proof = []
    for z in (0, 4):
        close, payload = index[1, z, 0]["catalog_5"]
        require(close == 1 and lookup(payload, missing, 4) is None, "Premature report")
        proof.append(
            dict(
                stock=z,
                reply_at_5=lookup(payload, missing, 5),
                version_4_sha256=sha256(json.dumps(payload[:4]).encode()).hexdigest(),
                fifth_messages=payload[4],
            )
        )
    return dict(
        center=center,
        priority=peers,
        accepted=len(rows),
        projected_journals=len(transcripts),
        routes=route,
        late_B_witness=proof,
        controls=controls,
    ), costs(rows, records)


def experiment(archive=None):
    source = json.loads((HERE / "measurements.json").read_text())
    kernel = read_kernel()
    require(source["wasm_sha256"] == kernel["digest"], "Different pilot")
    results = []
    prices = []
    for data in source["panels"]:
        center = data["center"]
        w, _ = release(1 if center == 59 else 2, center, archive)
        panel, table = acquire(w, center, data["priority"], kernel)
        results.append(panel)
        prices.append(table)
    require(all(x == prices[0] for x in prices), "Rotations do not transfer")
    return dict(
        release=run.RELEASE,
        manifests=run.MANIFESTS,
        journals=JOURNALS,
        wasm_sha256=kernel["digest"],
        prices=prices[0],
        panels=results,
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--emit", action="store_true")
    options = cli.parse_args()
    dump = json.dumps(experiment(options.archive), indent=2) + "\n"
    if options.emit:
        print(dump, end="")
    else:
        require(
            dump == (HERE / "visibility.json").read_text(), "Changed observer access"
        )
        print(
            "Verified 420 accepted comparisons, 84 distinct enrollment/load runs and their prices."
        )


if __name__ == "__main__":
    main()
