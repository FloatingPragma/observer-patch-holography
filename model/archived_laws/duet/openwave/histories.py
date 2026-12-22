"""What the 20 homes can recover from the Duet pulse. See HISTORIES.md."""

from collections import defaultdict, deque
import gzip
from hashlib import sha256
from itertools import product
import json
from math import exp, pi
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..receipts import same
from .row_04 import pulse

RECEIPT = Path(__file__).with_suffix(".json")
HOMES = range(20)


def digest(data):
    return sha256(json.dumps(data, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def read_archive():
    """Replace archive offsets with per-channel occurrence numbers, counting waits."""
    packet = pulse.ARCHIVE.read_bytes()
    assert sha256(packet).hexdigest() == pulse.ARCHIVE_HASH
    run = json.loads(gzip.decompress(packet))["actual"]
    rows = run.pop("journal")
    assert len(rows) == run["events"] and digest(rows) == run["journal_sha256"] == pulse.JOURNAL_HASH
    assert run["markers"]["return"]["event"] == len(rows) - 1 and run["reflector"] == 19
    counts = [defaultdict(int) for _ in HOMES]
    own = [[] for _ in HOMES]
    keys = []
    for i, row in enumerate(rows):
        channel = row["kind"], row["index"]
        homes = row["homes"]
        assert len(homes) == len(set(homes))
        assert row["parents"] == sorted({own[h][-1] for h in homes if own[h]})
        for h in homes:
            counts[h][channel] += 1
            own[h].append(i)
        number = counts[homes[0]][channel]
        assert all(counts[h][channel] == number for h in homes)
        keys.append((*channel, number))
    # Dense numbers are a dictionary for these keys. They have no temporal meaning.
    permutation = sorted(range(len(rows)), key=keys.__getitem__)
    index = {old: new for new, old in enumerate(permutation)}
    assert len(set(keys)) == len(rows)
    events = [rows[k] for k in permutation]
    for old, row in zip(permutation, events, strict=True):
        row["key"] = keys[old]
        row["parents"] = tuple(sorted(index[p] for p in row["parents"]))
    chains = [[index[k] for k in stream] for stream in own]
    return events, chains, run["delivery_versions"]


def operational(row):
    """The proposal, local records and predecessor keys. Exclude replay probabilities."""
    return [
        row["key"],
        row["choice"],
        row["homes"],
        row["parents"],
        row["before"],
        row["after"],
        row["outcome"],
        row.get("port"),
        row["local_ticks"],
        [(q["answer"], q["store_levels"]) for q in row["quantum"]],
    ]


def match(events, streams):
    """Union all 20 consecutive-event relations independently of packet parent lists."""
    direct = [set() for _ in events]
    for h, stream in enumerate(streams):
        for a, b in zip(stream, stream[1:]):
            assert h in events[b]["homes"]
            direct[b].add(a)
    parents = [row["parents"] for row in events]
    assert all(tuple(sorted(s)) == p for s, p in zip(direct, parents, strict=True))
    return parents


def successors(parents):
    children = [[] for _ in parents]
    for key, ps in enumerate(parents):
        for p in ps:
            children[p].append(key)
    return children


def ordered(parents, received, children=None):
    """Recover one linear extension. Use receipt order only to break free choices."""
    if children is None:
        children = successors(parents)
    pending = bytearray(map(len, parents))
    ready = deque(k for k in received if not pending[k])
    order = []
    while ready:
        k = ready.popleft()
        order.append(k)
        for b in children[k]:
            pending[b] -= 1
            if not pending[b]:
                ready.append(b)
    if len(order) != len(parents):
        raise ValueError("A missing predecessor or a cycle prevents agreement")
    return order


def expect_rejection(fun, *args):
    try:
        fun(*args)
    except ValueError:
        return
    raise AssertionError("A falsified history passed")


def copy_page(own, imports):
    """All three prior versions required. Only matching duplicates can collapse."""
    if len(imports) != 3:
        raise ValueError("Missing delivery branch")
    joined = own.copy()
    for other in imports:
        if np.any((joined != 0) & (other != 0) & (joined != other)):
            raise ValueError("Disagreement on a shared key")
        joined |= other
    return joined


def distances(peers):
    # Independent all-pairs contact distances. Faces do not deliver journals.
    d = [[0 if i == j else 1 if j in peers[i] else 20 for j in HOMES] for i in HOMES]
    for k, i, j in product(HOMES, repeat=3):
        d[i][j] = min(d[i][j], d[i][k] + d[k][j])
    assert all(max(r) == 5 for r in d)
    return d


def deliver(events, streams, peers, versions):
    """Rejoin all packet streams using prior versions, and independently by origin."""
    parents = match(events, streams)
    contents = [bytes.fromhex(digest(operational(row))) for row in events]
    # Nonzero token k+1 refers to the entire immutable packet k in contents.
    # A key cannot silently acquire a second value during a join.
    names = np.arange(1, len(events) + 1, dtype=np.uint32)
    initial = np.zeros((len(HOMES), len(events)), dtype=names.dtype)
    pages = initial
    d = np.asarray(distances(peers), dtype=np.uint8)
    assert versions == 4
    first = np.full_like(initial, 255, dtype=np.uint8)
    for origin, stream in enumerate(streams):
        initial[origin, stream] = names[stream]
        first[:, stream] = np.minimum(first[:, stream], d[:, origin, None])
    sizes = [[] for _ in HOMES]
    duplicates = []
    for r in range(versions + 1):
        if r:
            previous = pages
            pages = np.array([copy_page(previous[h], [previous[j] for j in peers[h]]) for h in HOMES])
            # A packet goes to exactly three peers and is also retained.
            duplicates.append(int(4 * np.count_nonzero(previous) - np.count_nonzero(pages)))
        assert np.array_equal(pages, np.where(first <= r, names, 0))
        for h in HOMES:
            size = int(np.count_nonzero(pages[h]))
            assert (size == len(events)) == (r == versions)
            sizes[h].append(size)
    assert all(
        np.array_equal(copy_page(pages[h], [pages[j] for j in peers[h]]), pages[h]) for h in HOMES
    )
    expect_rejection(copy_page, initial[0], [initial[j] for j in peers[0][:2]])
    bad = initial[6].copy()
    bad[streams[0][0]] = len(events) + 1
    expect_rejection(copy_page, initial[0], [bad, initial[1], initial[4]])
    # A second, asynchronous publication order. Keep old snapshots even
    # when a supplier has since advanced. Compare every slot on every page.
    snapshots = [[page] for page in initial]
    releases = []
    while len(releases) < versions * len(HOMES):
        for h in HOMES:
            r = len(snapshots[h]) - 1
            if r == versions or any(len(snapshots[j]) <= r for j in peers[h]):
                continue
            new = copy_page(snapshots[h][r], [snapshots[j][r] for j in peers[h]])
            assert np.array_equal(new, np.where(first[h] <= r + 1, names, 0))
            snapshots[h].append(new)
            releases.append([h, r + 1])
            break
        else:
            raise ValueError("Publication deadlock")
    assert releases[:20] != [[h, 1] for h in HOMES]
    # Each receiver takes its own copies in shell order. Tie breaks within
    # one receipt version have no authority over causal order.
    children = successors(parents)
    seen_orders = set()
    homes = [row["homes"] for row in events]
    for h in HOMES:
        arrival = np.argsort(first[h], kind="stable")
        received = (snapshots[h][-1][arrival] - 1).tolist()
        order = ordered(parents, received, children)
        rebuilt = [[] for _ in HOMES]
        for key in order:
            for who in homes[key]:
                rebuilt[who].append(key)
        assert rebuilt == streams
        seen_orders.add(tuple(order[:100]))
    assert len(seen_orders) > 1
    assert len(set(int(first[h].max()) for h in HOMES)) == 1
    return (
        parents,
        order,
        dict(
            versions=versions,
            origin_diameter=5,
            home0_antipode=int(d[0].argmax()),
            first_home0_packet_arrival_at_19=int(first[19, streams[0][0]]),
            first_home19_packet_arrival_at_0=int(first[0, streams[19][0]]),
            events_by_home_version=sizes,
            redundant_imports_by_version=duplicates,
            receipt_versions_sha256=sha256(first.tobytes()).hexdigest(),
            ordered_packet_dictionary_sha256=sha256(b"".join(contents)).hexdigest(),
            async_publications=len(releases),
            async_protocol_sha256=digest(releases),
            terminal_rejoins=len(pages),
            unchanged_extra_version=True,
            rejected_missing_import=True,
            rejected_conflicting_copy=True,
        ),
    )


def replay(events, order, law, stop):
    """Recompute the complete upper-doublet record on a frozen legal service order."""
    counters = defaultdict(int)
    previous = [None] * 20
    ticks = [0] * 20
    reserve = [7] + [6] * 19
    payments = []
    answers = {n: exp(-(n / 2 - duet.GAMMA) * duet.BETA) for n in (6, 7)}
    stores = {n: [[n, 0], [n - 2, 0], [n - 2, 0], [n, -1], [n, -1]] for n in (6, 7)}
    for key in order:
        row = events[key]
        kind, index, number = row["key"]
        bit, homes = row["choice"], row["homes"]
        assert homes == list(law.actors(duet.Opportunity(kind, index, bit)))
        assert set(row["parents"]) == {previous[h] for h in homes if previous[h] is not None}
        counters[kind, index] += 1
        assert number == counters[kind, index]
        before = [reserve[h] for h in homes]
        for stage in ("before", "after"):
            data = row[stage]
            assert data["load"] == [1] * len(homes)
            assert data["electric"] == [0] * (5 if kind == "face" else 1)
        assert row["before"]["reserve2"] == before
        both = True
        for h, q in zip(homes, row["quantum"], strict=True):
            assert q["kind"] == "readiness" and q["home"] == h
            assert q["store_levels"] == stores[reserve[h]]
            p = answers[reserve[h]]
            a, b = q["probabilities"]
            assert abs(a - p) < 1e-12 and abs(b - (1 - p)) < 1e-12 and 0 < p < 1
            assert q["answer"] in ("ready", "wait")
            ticks[h] += q["answer"] == "ready"
            both &= q["answer"] == "ready"
            previous[h] = key
        assert row["local_ticks"] == [ticks[h] for h in homes]
        assert bit in range(5 if kind == "face" else 2)
        if not both:
            outcome = "waiting"
        elif kind == "load":
            outcome = "quiet"
            assert row["port"] == law.mesh.port[index] and row["angle"] == (2 * bit - 1) * pi / 6
        elif kind == "face":
            outcome = "stable"
        else:
            assert kind == "reserve"
            source, target = homes[bit], homes[1 - bit]
            outcome = "empty_reserve"
            if reserve[source] == 7:
                reserve[source], reserve[target] = 6, 7
                outcome = "transferred"
                payments.append((key, source, target, ticks[source], ticks[target]))
        assert row["outcome"] == outcome and row["after"]["reserve2"] == [reserve[h] for h in homes]
        if key == stop:
            stop_ticks = ticks.copy()
    assert reserve == [7] + [6] * 19
    return payments, ticks, stop_ticks


def causal(events, parents, order, law):
    # Strict transitive closure by predecessor union. The independent check
    # uses descendant union in reverse. Bit positions are dictionary indices.
    reach = [0] * len(events)
    support = [0] * len(events)
    for k in order:
        support[k] = sum(1 << h for h in events[k]["homes"])
        for p in parents[k]:
            reach[k] |= reach[p] | (1 << p)
            support[k] |= support[p]
    n = len(order)
    comparable = sum(s.bit_count() for s in reach)
    first_at_zero = [k for k in order if 0 in events[k]["homes"]]
    assert support[first_at_zero[0]] == 65
    assert not (support[first_at_zero[0]] & (1 << 19)) and support[first_at_zero[1]] & (1 << 19)
    stop = next(k for k in reversed(order) if events[k]["outcome"] == "transferred")
    cut = reach[stop] | (1 << stop)
    early = [k for k in order if (cut >> k) & 1]
    tail = [k for k in order if not (cut >> k) & 1]
    assert early[-1] == stop and len(tail) == 13
    assert all(stop not in ps for ps in parents)
    payments, ticks, short_ticks = replay(events, early + tail, law, stop)
    late = early[:-1] + tail + [stop]
    assert replay(events, late, law, stop) == (payments, ticks, ticks)
    assert len(payments) == 103
    arrival = next(i for i, t in enumerate(payments) if t[2] == 19)
    assert all(t[2] != 0 for t in payments[arrival:-1])
    marks = [payments[0], payments[arrival], payments[arrival + 1], payments[-1]]
    assert [(a, b) for _, a, b, _, _ in marks] == [(0, 6), (14, 19), (19, 5), (6, 0)]
    assert all(reach[b[0]] & (1 << a[0]) for a, b in zip(payments, payments[1:]))
    assert payments[-1][0] == stop and short_ticks[0] == ticks[0] and short_ticks != ticks
    h = next(h for h in HOMES if ticks[h] != short_ticks[h])
    del reach
    reach = [0] * n
    for k in reversed(order):
        for p in parents[k]:
            reach[p] |= reach[k] | (1 << k)
    assert comparable == sum(s.bit_count() for s in reach)
    # First occurrences of faces 0, 1 and 5, restricted to homes 0, 2, 5.
    # Each pair shares one event. Reverse one local order in this restriction.
    triple = [
        k
        for k in order
        if events[k]["kind"] == "face" and events[k]["index"] in (0, 1, 5) and events[k]["key"][2] == 1
    ]
    assert len(triple) == 3
    local = [[i for i, k in enumerate(triple) if h in events[k]["homes"]] for h in (0, 2, 5)]
    assert sorted(local) == [[0, 1], [0, 2], [1, 2]]
    assert ordered([(), (0,), (0, 1)], [0, 1, 2]) == [0, 1, 2]
    expect_rejection(ordered, [(2,), (0,), (1,)], [0, 1, 2])
    corrupted = list(parents)
    corrupted[marks[0][0]] += (stop,)
    expect_rejection(ordered, corrupted, order)
    return dict(
        events=n,
        direct_links=sum(map(len, parents)),
        strict_pairs=comparable,
        incomparable_pairs=n * (n - 1) // 2 - comparable,
        marks=[
            dict(
                key=list(events[key]["key"]),
                sender=a,
                receiver=b,
                sender_tick=x,
                receiver_tick=y,
            )
            for key, a, b, x, y in marks
        ],
        echo_ticks_at_0=marks[3][4] - marks[0][3],
        turnaround_ticks_at_19=marks[2][3] - marks[1][4],
        first_question_at_0={str(h): bool(support[first_at_zero[0]] & (1 << h)) for h in (0, 6, 19)},
        all_payments_ordered=len(payments),
        first_face_order=[events[k]["index"] for k in triple],
        three_way_cycle_rejected=True,
        reversed_dependency_rejected=True,
        return_cut=dict(
            earliest=len(early),
            latest=n,
            concurrent_events=len(tail),
            example_key=list(events[next(k for k in tail if h in events[k]["homes"])]["key"]),
            other_home=h,
            terminal_ticks_early_late=[short_ticks[h], ticks[h]],
            all_fixed_events_agree=True,
        ),
    )


def controls(graph):
    """Native interventions on the same settled opening, separate from the archive."""

    def start():
        law = duet.ExponentialRepair(np.ones(20, int), *graph)
        law.reserve2[:] = 6
        law.reserve2[0] += 1
        law.energy2 = law.total()
        law.hands[:] = np.eye(5)[3]
        return law

    def offer(law, kind, peer, bit, answers):
        edge = law.mesh.pair.tolist().index([0, peer])
        return law.compare(
            duet.Opportunity(kind, edge, bit),
            recorded_choices=[{"answer": a} for a in answers],
        )

    recipients = []
    for word in [(1, 6), (6, 1)]:
        law = start()
        actions = [offer(law, "reserve", j, 0, ["ready", "ready"])[0]["outcome"] for j in word]
        assert actions == ["transferred", "empty_reserve"]
        recipients.append(int(np.argmax(law.reserve2)))
    assert recipients == [1, 6]

    first = []
    for changed in (None, 19, 0):
        law = start()
        if changed is not None:
            law.hands[changed] = np.eye(5)[0]
        reply = "wait" if changed == 0 else "ready"
        step, reports = offer(law, "load", 6, 1, [reply, "ready"])
        p = reports[0]["probabilities"][0]
        assert (0.90 < p) == (reply == "ready")
        first.append((step, reports))
    assert first[0] == first[1] and first[0][0]["outcome"] == "quiet"
    assert first[2][0]["outcome"] == "waiting"

    # All four Kraus outcomes on the first quiet contact. Test the complete
    # channel on every input matrix unit, retaining a two-level reference.
    law = start()
    turn = duet.pulse(0, pi / 6)
    factors = [law.readiness_amplitudes(law.store_levels(h))[1] for h in (0, 6)]
    kraus = []
    for a, b in product(range(2), repeat=2):
        k = np.diag(np.kron(factors[0][a], factors[1][b]))
        if a == b == 0:
            k = np.kron(turn, turn.conj().T) @ k
        kraus.append(k)
    gram = sum(k.conj().T @ k for k in kraus)
    np.testing.assert_allclose(gram, np.eye(25), atol=1e-12, rtol=0)
    # One branch alone steers this entangled reference. Tracing every answer
    # leaves the remote marginal invariant.
    v = np.zeros((25, 2), complex)
    v[0, 0] = v[24, 1] = 1 / np.sqrt(2)

    def remote(w):
        return (w.T @ w.conj()).real

    np.testing.assert_allclose(sum(remote(k @ v) for k in kraus), remote(v), atol=1e-12, rtol=0)
    selected = remote(kraus[0] @ v)
    bias = selected[0, 0] / selected.trace()
    assert abs(bias - 0.5) > 0.05
    return dict(
        competing_orders_recipients=recipients,
        first_ready_probabilities=[round(float(t[1][0]["probabilities"][0]), 9) for t in first],
        first_outcomes=[t[0]["outcome"] for t in first],
        complete_kraus_branches=len(kraus),
        local_matrix_units=gram.size,
        reference_all_outcomes=0.5,
        reference_both_ready=round(float(bias), 9),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    events, streams, versions = read_archive()
    graph = duet.graph()
    law = duet.ExponentialRepair(np.ones(20, int), *graph)
    peers = [[] for _ in HOMES]
    for a, b in law.mesh.pair.tolist():
        peers[a].append(b)
        peers[b].append(a)
    assert all(len(set(v)) == 3 for v in peers)
    parents, order, delivery = deliver(events, streams, peers, versions)
    return dict(
        archive_sha256=pulse.ARCHIVE_HASH,
        journal_sha256=pulse.JOURNAL_HASH,
        delivery=delivery,
        shared_order=causal(events, parents, order, law),
        controls=controls(graph),
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Duet observer histories changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
