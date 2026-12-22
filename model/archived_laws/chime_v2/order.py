"""Finite record provenance and exact chart tests on the four primary histories."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ..chime import delivery, memory, sphere, ticks

ROOT = Path(__file__).parent
OUT = ROOT / "order_data"

# Exploratory finite certificates. No addresses assigned from a fitted chart.
SOURCES = ((0, 8, 11, 19), (0, 22, 46, 74), (0, 244, 256, 303), (0, 353, 1029, 1173))
CROSS = ((0, 13, 2, 11), (0, 52, 23, 71), (0, 208, 296, 104), (0, 832, 1184, 416))


def require(test):
    if not test:
        raise ValueError("record or certificate mismatch")


def load(level):
    path = ROOT / "records" / str(level)
    with np.load(path / "meter.npz") as meter, np.load(path / "counts.npz") as counts:
        return json.loads((path / "home.json").read_text()), dict(meter), dict(counts)


def events(log, tape):
    """Stream (event, predecessors) in a linear extension of the selected order."""
    links = log["neighbors"]
    m = len(tape["edge"])
    end = m + int(tape["lag"])
    rank = log["ballots"]
    pairs = [(i, j) for i, row in enumerate(links) for j in row if i < j]
    pairs.sort(
        key=lambda p: sorted((rank[p[0]], rank[p[1]]), reverse=True), reverse=True
    )
    previous = {}
    for k in range(1, log["passes"] + 1):
        for i, j in pairs:
            event = ("load", k, i, j)
            yield event, [previous[h] for h in (i, j) if h in previous]
            previous[i] = previous[j] = event

    # Each shared signed pointer has one ID even though two packets cite it.
    edges, area, slots, _ = memory.chart(log)
    source = [[] for _ in area]
    for i, record in previous.items():
        for v in log["faces"][i]:
            if record not in source[v]:
                source[v].append(record)
    for count in range(1, m + 1):
        for half in (0, 1):
            for e in range(len(edges)):
                yield ("edge", count, half, e), []
        for v in range(len(area)):
            yield ("rate", count, v), source[v] if count == 1 else []
    # Completion of the local service and the previous three gateway acknowledgements.
    served = [pkt["served"] for pkt in delivery.packets(log, tape)]
    for count in range(1, end + 1):
        for i, peers in enumerate(links):
            parents = [("ack", count - 1, j) for j in (i, *peers)] if count > 1 else []
            if count <= m:
                parents.extend(
                    ("edge", count, half, int(e)) for half in (0, 1) for e in slots[i]
                )
                parents.extend(("rate", count, v) for v in served[i])
            if count == m + 1:
                parents.extend(("kick", v) for v in served[i])
            yield ("ack", count, i), parents
        if count == m:
            for i, vertices in enumerate(served):
                for v in vertices:
                    yield ("early", v), [("ack", m, i)]
                    yield ("kick", v), [("early", v)]
    for i, vertices in enumerate(served):
        for v in vertices:
            yield ("late", v), [("ack", end, i)]

    for i in range(len(links)):
        parents = [("ack", end, i)]
        if i in previous:
            parents.append(previous[i])
        parents.extend(("late", v) for v in served[i])
        yield ("delivery", 0, i), parents
    for version in range(1, log["flood"]["latest_seal_version"] + 1):
        for i, peers in enumerate(links):
            yield (
                ("delivery", version, i),
                [("delivery", version - 1, j) for j in (i, *peers)],
            )


def arrivals(log):
    """Independent first arrivals by one previous-version read at every gateway."""
    n = len(log["neighbors"])
    table = np.full((n, n), n, dtype=np.int32)
    np.fill_diagonal(table, 0)
    for _ in range(log["flood"]["latest_seal_version"]):
        old = table
        table = old.copy()
        for peer in np.array(log["neighbors"]).T:
            np.minimum(table, old[peer] + 1, out=table)
    require(table.max() == log["flood"]["latest_seal_version"] < n)
    require(np.array_equal(table, table.T))
    return table


def chart(table, origins):
    radius = int(table.max()) // 2
    bits = (table[:, origins] <= radius) @ np.array([1, 2, 4, 8])
    # Integer coordinates in sixths. Each receiver is at its subset's centroid.
    x = 6 * np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])
    events = [(i, 0, v) for i, v in zip(origins, x)]
    receivers = []
    for mask in range(1, 15):
        ix = [j for j in range(4) if mask & (1 << j)]
        home = origins[ix[0]] if len(ix) == 1 else int(np.flatnonzero(bits == mask)[0])
        require(bits[home] == mask)
        centre = x[ix].sum(axis=0) // len(ix)
        events.append((home, radius, centre))
        receivers.append(home)
    related = 0
    for (i, s, u), (j, t, v) in combinations(events, 2):
        dsq36 = int((u - v) @ (u - v))
        if s == t:
            require(i != j and dsq36 > 0)
        elif table[j, i] <= t - s:
            require(dsq36 <= 96)  # 8/3
            related += 1
        else:
            require(dsq36 >= 192)  # 16/3
    require(related == 28)
    return dict(
        origins=origins,
        version=radius,
        receivers_by_mask_1_to_14=receivers,
        arrivals=table[receivers][:, origins].tolist(),
        comparable_pairs=related,
        incomparable_pairs=153 - related,
        proper_masks_one_step=len(
            set(int(x) for x in (table[:, origins] <= 1) @ [1, 2, 4, 8])
            & set(range(1, 15))
        ),
    )


def extension(table, homes):
    D, p, q = map(int, table[homes[0], list(homes[1:])])
    sub = table[list(homes)][:, list(homes)].tolist()
    require(sub == [[0, D, p, q], [D, 0, q, p], [p, q, 0, D], [q, p, D, 0]])
    require(D == p + q and 2 * p <= D - 1 and q <= D - 2)
    require((D - 1) ** 2 > p * p + q * q)
    return dict(
        homes=homes,
        arrivals=sub,
        nonincreasing_half_diagonal_square_sum_lower_strict=(D - 1) ** 2,
        nonincreasing_half_side_square_sum_upper=p * p + q * q,
    )


def replay(level):
    log, tape, counts = load(level)
    sphere.verify(log)
    n = len(log["neighbors"])
    m, lag = len(tape["edge"]), int(tape["lag"])
    clock = ticks.verify(counts, m, lag, n)
    first = delivery.audit(log, tape, 0)[2]
    last = delivery.audit(log, tape, n - 1)[2]
    require(first["payload_sha256"] == last["payload_sha256"])
    table = arrivals(log)
    D = int(table.max())
    proof = chart(table, SOURCES[level])
    control = extension(table, CROSS[level])
    require(m >= 1 + proof["version"])
    # Recheck all certificate columns via actual packet delivery in this trial.
    packets = list(delivery.packets(log, tape))
    homes = sorted(
        set(proof["receivers_by_mask_1_to_14"]) | set(CROSS[level]) | {0, n - 1}
    )
    for home in homes:
        inbox, routes = delivery.receive(log, packets, home)
        require(len(inbox) == n)
        for pkt, (origin, version, via) in zip(inbox, routes, strict=True):
            require(pkt is packets[origin] and table[home, origin] == version)
            if version:
                require(
                    via in log["neighbors"][home] and table[via, origin] == version - 1
                )
    gap = D + 1 - np.maximum(1, table.astype(np.int64))
    comparable = int((gap * (gap + 1) // 2).sum())
    size = (D + 1) * n
    by_type = dict(
        load=log["passes"] * 3 * n // 2,
        ack=n * (m + lag),
        edge=tape["edge"].size,
        rate=tape["rate"].size,
        early=tape["early"].size,
        kick=tape["kick"].size,
        late=tape["late"].size,
        delivery=size,
    )
    if level == 0:
        seen = {}
        nodes = []
        for event, parents in events(log, tape):
            require(event not in seen)
            nodes.append([event, [seen[p] for p in parents]])
            seen[event] = len(nodes) - 1
        require(len(nodes) == sum(by_type.values()))
        save("level0.json", nodes, compact=True)
    path = ROOT / "records" / str(level)
    hashes = {
        name: sha256((path / name).read_bytes()).hexdigest()
        for name in ("home.json", "counts.npz", "meter.npz")
    }
    return dict(
        level=level,
        seed=log["seed"],
        records_sha256=hashes,
        payload_sha256=first["payload_sha256"],
        clock=clock,
        events=by_type,
        total=sum(by_type.values()),
        delivery=dict(
            last_version=D,
            comparable_pairs=comparable,
            incomparable_pairs=size * (size - 1) // 2 - comparable,
            receivers_replayed=homes,
        ),
        ack_witness_counts=[1, 1 + proof["version"]],
        ack_extension_test_fits=m >= 1 + D,
        dimension_witness=proof,
        extension_failure=control,
    )


def save(name, data, compact=False):
    value = json.dumps(data, indent=None if compact else 2) + "\n"
    file = OUT / name
    if not file.exists() or file.read_text() != value:
        file.write_text(value)


if __name__ == "__main__":
    results = [replay(level) for level in range(4)]
    save("results.json", results)
    for result in results:
        print(result["level"], result["total"], result["delivery"]["comparable_pairs"])
