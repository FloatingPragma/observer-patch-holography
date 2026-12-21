"""Match a moving and stopping record at one signed edge without assuming its price."""

from collections import Counter, defaultdict
import gzip
from hashlib import sha256
from itertools import product
import json

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter import flight
from .controls import HERE, PATH, save

TARGET = HERE / "release.json.gz"
GRAPH = flight.apparatus()[0]
EDGES = [tuple(e) for e in GRAPH[0].pair.tolist()]
FACES = [
    tuple(sorted(set(sum((EDGES[i] for i, t in enumerate(c) if t), ()))))
    for c in GRAPH[2].T
]
HOMES = (EDGES, FACES, EDGES)
assert tuple(flight.KINDS) == ("load", "face", "reserve")


def ledger_controls():
    # Check after joint readiness directly in the native ledger, without a new lottery.
    counts = Counter()
    for s, q, r in product((-1, 1), range(6, 10), range(6, 10)):
        if q + r > 15:
            continue
        for strict in (False, True):
            for choice in (0, 1) if strict else (int(s < 0),):
                load = [1] * 20
                load[0], load[1 if strict else 4] = 1 + s, 1 - s
                sim = law.ExponentialRepair(load, *GRAPH)
                sim.reserve2[:] = 6
                sim.reserve2[0] = q
                sim.reserve2[1] = r
                sim.reserve2[6] += 15 - q - r
                sim.energy2 = sim.total()
                ans = sim.apply(law.Opportunity("load", EDGES.index((0, 1)), choice))
                status = ans["outcome"]
                counts[status] += 1
                if not strict and min(q, r) == 6:
                    assert status == "insufficient_reserve"
                    continue
                assert ans["before"]["electric"] == [0]
                assert ans["after"]["electric"] == [-s]
                assert status == ("strict" if strict else "odd")
                change = 1 if strict else -1
                assert ans["after"]["reserve2"] == [r + change, q + change]
    return counts


def read(trial, opposite):
    sign, rows, after = trial
    prices = [6] * 20
    for i in (0, 6, 5 - opposite):
        prices[i] += 1
    homes = (0, opposite)
    pos = list(homes)
    age = [0, 0]
    questions = [0, 0]
    count = [0, 0]
    hops = []
    writes = []
    pending = set(homes)
    stop = None
    for i, (kind, index, setting, mask, status, initial, final, *tags) in enumerate(
        rows + after
    ):
        approved = flight.OUT[status] != "waiting"
        members = HOMES[kind][index]
        assert approved == (mask == (1 << len(members)) - 1)
        assert initial == [prices[h] for h in members]
        for h, p in zip(members, final):
            assert p >= 6
            prices[h] = p
        if i >= len(rows):
            pending.difference_update(members)
            assert not tags
            continue
        for k, j in enumerate(pos):
            if j in members:
                age[k] += mask >> members.index(j) & 1
                questions[k] += 1
        if not tags:
            if flight.OUT[status] != "transferred":
                assert initial == final
            else:
                assert kind == 2 and sum(initial) == sum(final)
            continue
        assert kind == 0 and approved
        a, b = members
        if flight.OUT[status] == "strict":
            assert len(tags) == 4 and i == len(rows) - 1 and members == homes
            assert tuple(pos) == homes and not writes
            stop = dict(
                prices=initial,
                received=final,
                choice=setting,
                phase=tags[-1],
                ticks=age,
                questions=questions,
                trips=count,
            )
            continue
        assert len(tags) == 2 and flight.OUT[status] == "odd"
        (k,) = [u for u in range(2) if pos[u] in members]
        start = pos[k]
        dest = a + b - start
        # A double moves to the lower end with bit 1, vacancy with bit 0.
        inferred = 1 if setting == int(dest == a) else -1
        assert sign == inferred * (1 - 2 * k)
        pos[k] = dest
        if dest != homes[k]:
            assert not writes
            writes.append((start, dest))
            count[k] += 1
            phase = 1
        else:
            assert writes.pop() == (dest, start)
            phase = -1
        hops.append(
            dict(
                source=start,
                destination=dest,
                polarity=inferred,
                write=phase,
                prices=initial,
                received=final,
                tick=age[k],
            )
        )
    assert stop and not pending
    return dict(sign=sign, hops=hops, stop=stop)


def profile(books, opposite):
    tolls = defaultdict(Counter)
    strict = Counter()
    paid = Counter()
    start_prices = Counter()
    exact = {}
    for i, book in enumerate(books):
        stop = book["stop"]
        q, r = stop["prices"]
        a, b = stop["received"]
        strict[(a - r, b - q)] += 1
        start_prices[f"{q},{r}"] += 1
        if stop["trips"][0]:
            paid["from_zero"] += 1
            if (q, r) == (7, 7):
                paid["zero_exact"] += 1
                if stop["choice"] == int(book["sign"] < 0):
                    paid["full_match"] += 1
                    paid[f"full_{book['sign']}"] += 1
                    exact.setdefault(str(book["sign"]), dict(index=i, **book))
        if sum(stop["trips"]):
            paid["travelled"] += 1
            if min(q, r) >= 7:
                paid["price_eligible"] += 1

            if (q, r) == (7, 7):
                paid["exact_price"] += 1
        for h in book["hops"]:
            q, r = h["prices"]
            a, b = h["received"]
            if h["write"] == 1:
                assert (a - r, b - q) == (-1, -1)
                if h["source"] == 0 and h["destination"] == 5 - opposite:
                    key = h["polarity"]
                    tolls[key][f"{q},{r}"] += 1
            else:
                assert (a - r, b - q) == (1, 1)
    assert strict == Counter({(1, 1): len(books)})
    assert set(tolls) == {1, -1}
    return dict(
        arms=len(books),
        stop_half_units_each=1,
        stops=start_prices,
        counts=paid,
        calibrating_excursions=dict(tolls),
        exact_examples=exact,
    )


def components(books, with_trips=False):
    # One unknown per signed age (or signed age and number of trips).
    graph = defaultdict(set)
    counts = Counter()
    for b in books:
        t = b["stop"]
        u, v = [
            (b["sign"] * (1 - 2 * k), t["ticks"][k], t["trips"][k] if with_trips else 0)
            for k in (0, 1)
        ]
        counts[u, v] += 1
        graph[u].add(v)
        graph[v].add(u)
    seen = set()
    sizes = []
    for u in graph:
        if u in seen:
            continue
        atoms = {u}
        frontier = [u]
        while frontier:
            z = frontier.pop()
            for v in graph[z] - atoms:
                atoms.add(v)
                frontier.append(v)
        seen.update(atoms)
        inside = sum(mult for (x, y), mult in counts.items() if x in atoms)
        sizes.append((inside, len(atoms)))
    assert sum(a for a, b in sizes) == len(books)
    return dict(
        trials=len(books),
        max_age=max(x[1] for x in graph),
        trip_counts_included=with_trips,
        vertices=len(graph),
        free_parameters=len(sizes),
        largest=max(sizes),
    )


def unpack(raw):
    text = raw.decode()
    assert text[0] == "[" and text[-1] == "]"
    pos = 1
    decoder = json.JSONDecoder()
    while pos < len(text) - 1:
        item, pos = decoder.raw_decode(text, pos)
        yield item
        if text[pos] == ",":
            pos += 1
        else:
            assert pos == len(text) - 1


def archive(path, opposite):
    raw = gzip.decompress(path.read_bytes())
    books = []
    questions = 0
    for trial in unpack(raw):
        books.append(read(trial, opposite))
        questions += len(trial[1]) + len(trial[2])
    report = profile(books, opposite)
    report.update(
        sha256=sha256(raw).hexdigest(),
        questions=questions,
    )
    if opposite == 1:
        assert len(books) == 6144
        travelled = [b for b in books if b["hops"]]
        report.update(
            age=components(books),
            travelled_age=components(travelled),
            age_trips=components(books, True),
            travelled_age_trips=components(travelled, True),
        )
    return report


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    data = dict(controls=archive(PATH, 4), ledger=ledger_controls())
    save(HERE / "calibration.json", data)
    print(data)
    if TARGET.exists():
        observed = archive(TARGET, 1)
        save(HERE / "measured.json", observed)
        print(observed)
