"""Exhaustive public readings, an adaptive test and fully delivered native trials."""

from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from itertools import product
import json

from .law import (
    RECORDS,
    ON,
    OFF,
    TOTAL,
    Page,
    aligned,
    compare,
    exact_pole,
    network as net,
    opening,
    pole_at,
    reports,
    run,
    service,
    weight,
)


def shells(s, ball):
    # Independent breadth-first distances. Accumulate shells by geometry alone.
    all_dist = []
    for h, row in enumerate(s.across):
        dist = {h: 0}
        frontier = [h]
        for i in frontier:
            for j in s.across[i].tolist():
                if j not in dist:
                    dist[j] = dist[i] + 1
                    frontier.append(j)
        assert len(ball[h]) == 1 + max(dist.values())
        for t, book in enumerate(ball[h]):
            assert set(book) == {i for i in dist if dist[i] <= t}
            assert all(page == ball[i][0][i] for i, page in book.items())
        all_dist.append(dist)
    return all_dist


def calibration():
    # Net, proper turns and exact Lie-closure checks for the supplied actuator.
    from model.candidate_laws.fold import instrument

    response = instrument.check()
    assert response["dimension"] == 12 and response["centre"] == 1
    n = 0
    for level, (s, _, _) in enumerate(net.levels()):
        for h, row in enumerate(s.across.tolist()):
            for b in row:
                for p, w in net.native.actuator.CODES:
                    assert net.native.pulse(*net.link(level, h, b), p, w) == (p, w)
                    n += 1
    response["link_code_tests"] = n
    return response


# (a,b) denotes a + b sqrt(5) in common units. One event uses denominator 40.
Z = (0, 0)
UNIT = (40, 0)
SIGNS = (-1, 1)


def add(*values):
    return tuple(map(sum, zip(*values)))


def times(x, y):
    a, b = x
    c, d = y
    return a * c + 5 * b * d, a * d + b * c


def sampling_edges():
    # Separate geometric normalization. Force both continuations on every
    # first-block interval containing an interior cut.
    refined = 0
    with localcontext() as ctx:
        ctx.prec = 90
        r = Decimal(5).sqrt()
        for q in net.ports:
            cut = Decimal(0)
            a = b = 0
            for u in net.ports[:-1]:
                cut += TOTAL * (r if aligned(q, u) else 1) / (10 + 2 * r)
                i, j = weight(q, u)
                a, b = a + i, b + j
                if not b:
                    assert TOTAL * a % 40 == 0
                    ticket = TOTAL * a // 40
                    assert exact_pole(q, [ticket - 1]) == (u, 1)
                    assert exact_pole(q, [ticket]) == (u + 1, 1)
                else:
                    ticket = int(cut)
                    assert exact_pole(q, [ticket - 1]) == (u, 1)
                    assert exact_pole(q, [ticket + 1]) == (u + 1, 1)
                    assert exact_pole(q, [ticket, 0]) == (u, 2)
                    assert exact_pole(q, [ticket, TOTAL - 1]) == (u + 1, 2)
                    refined += 1
    return refined


def target(p, q, x, y):
    w = x * y
    if aligned(p, q):
        return 10 + (10 if p == q else -10) * w, 0
    return 10, 2 * w * net.side(p, q)


def totals(data):
    values = [data.get(k, Z) for k in product(SIGNS, repeat=2)]
    assert add(*values) == UNIT
    return values


def finite_check():
    tables = {}
    all_rotations = 0
    for q in net.ports:
        start = 0
        for u in net.ports:
            end = start + (ON if aligned(q, u) else OFF)
            assert pole_at(q, start) == pole_at(q, end - 1) == u
            start = end
        assert start == TOTAL
    for p, q in product(net.ports, repeat=2):
        table = defaultdict(lambda: Z)
        finite = Counter()
        for u in net.ports:
            x, y = reports(p, q, u)
            a = service(0, 0, 1, p, q, u)
            assert a == Page(x, q, y, x * y)
            table[x, y] = add(table[x, y], weight(q, u))
            finite[x, y] += ON if aligned(q, u) else OFF
            for g in net.frames.turns:
                assert reports(g[p], g[q], g[u]) == (x, y)
                assert aligned(q, u) == aligned(g[q], g[u])
                all_rotations += 1
        for x, y in product(SIGNS, repeat=2):
            assert table[x, y] == target(p, q, x, y)
            assert finite[x, y] == finite[-x, -y]
        totals(table)
        tables[p, q] = dict(table)
    # A full next question can depend even on the otherwise fair extra sign.
    for p, q in product(net.ports, repeat=2):
        mass = Z
        for x, y in product(SIGNS, repeat=2):
            k = net.frames.R[q][int(x > 0) + 2 * int(y > 0)]
            r = net.pole(q, compare(x, y))
            for a, b in product(SIGNS, repeat=2):
                joint = times(tables[p, q][x, y], tables[r, k][a, b])
                assert joint == times(target(p, q, x, y), target(r, k, a, b))
                mass = add(mass, joint)
        assert mass == (1600, 0)

    def ret(q):
        return add(
            *(
                times(tables[0, q][x, y], tables[net.pole(q, x * y), 0][a, a])
                for x, y, a in product(SIGNS, repeat=3)
            )
        )

    assert ret(0) == (1600, 0) and ret(1) == (960, 0)
    # The old ballot and the unweighted single-pole control.
    base = []
    for start in (0, 1):
        conflicts = 0
        for p in (start, net.opp[start]):
            for u, v in product(net.ports, repeat=2):
                conflicts += net.side(p, u) * net.side(0, u) != net.side(
                    p, v
                ) * net.side(0, v)
        base.append(conflicts)
    assert base == [0, 128]
    unweighted = sum(compare(*reports(1, 0, u)) > 0 for u in net.ports)
    assert unweighted == 8
    return dict(
        port_pairs=len(tables),
        native_probes=12 * len(tables),
        rotations=all_rotations,
        adaptive_histories=16 * len(tables),
        adjacent_over_40=totals(tables[0, 1]),
        return_over_1600=ret(1),
        previous_disputes_in_288=base,
        uniform_plus_in_12=unweighted,
        straddling_cuts=sampling_edges(),
        grid=dict(
            tickets=TOTAL,
            per_axial_pole=ON,
            per_other_pole=OFF,
            adjacent_positive=TOTAL - 4 * OFF,
        ),
    )


def launch_test():
    # Vary ONLY the fresh preparation and first probe, holding all later tapes
    # fixed. Compare all versions of every home, not just the voted outcome.
    initial = opening(20, 321)
    joint = {}
    counts = {}
    rows = []
    shapes = {}
    endpoints = set(net.frames.R[0]) | {0, net.opp[0], net.opp[1]}
    for p in sorted(endpoints):
        tally = defaultdict(lambda: Z)
        for u in net.ports:
            start = ((p, ((0, u), *initial[0][1][1:])), *initial[1:])
            pages, books, _, clock = run(0, start, 2)
            assert clock[19][-1] == 9 and len(books[19][-1]) == 20
            page = books[19][-1][0][0][0]
            x, q, y, w = page
            assert page == pages[0, 1] and q == 0 and w == x * y
            key = x, y
            tally[key] = add(tally[key], weight(q, u))
            # This equality is exact comparison of data, independent of hash.
            assert joint.setdefault(key, (pages, books, clock)) == (pages, books, clock)
            shapes[key] = net.digest(pages, books)
            rows.append((p, u, x, y, w))
        counts[p] = totals(tally)
    assert len(joint) == len(set(shapes.values())) == 4
    assert all(len(x) == 4 for x in counts.values())
    mixtures = []
    for p in (0, 1):
        m = [add(i, j) for i, j in zip(counts[p], counts[net.opp[p]])]
        assert m == [(20, 0)] * 4
        mixtures.append(m)
    # The five neighbours have mean n_0/sqrt(5). The axial mixture has
    # weights (5 +/- sqrt(5))/10. Express both in units of 1/400.
    ring = [
        times((2, 0), add(*(counts[p][j] for p in net.frames.R[0]))) for j in range(4)
    ]
    axis = [
        add(times((5, 1), i), times((5, -1), j))
        for i, j in zip(counts[0], counts[net.opp[0]])
    ]
    assert axis == ring
    # If the common pole U is published too, compare the event
    # U on the requested axis and reports disagree. Units 1/400.
    assert all(
        w == 1 for p, u, x, y, w in rows if p in net.frames.R[0] and aligned(0, u)
    )
    assert all(w == -1 for p, u, x, y, w in rows if p == net.opp[0] and aligned(0, u))
    exposed = times((5, -1), (-10, 10))
    assert exposed == (-100, 60)
    return dict(
        receiver=19,
        version=9,
        home=0,
        peer=1,
        preparations=len(counts),
        cases=len(rows),
        fields="preparation,internal pole,x,y,w (first two are lab labels)",
        controls=rows,
        unique_full_histories=len(joint),
        histories=[(k, shapes[k]) for k in sorted(shapes)],
        balanced_over_80=mixtures,
        ring_over_400=ring,
        axis_over_400=axis,
        pole_visible_disagreement_over_400=[Z, exposed],
    )


def screen(level, seed):
    s = net.levels()[level][0]
    counts = []
    start = opening(s.n_homes, seed, block_counts=counts)
    assert start == opening(s.n_homes, seed, grid=True)
    assert len(counts) == 3 * s.n_homes
    pages, books, order, clock = run(level, start)
    for k in (1, 2):
        p, b, o, c = run(level, start, k)
        assert o != order and (pages, books, clock) == (p, b, c)
    if level == 0:
        for how in (lambda h, k: 0, lambda h, k: 1, lambda h, k: (h + k) % 2):
            p, b, _, c = run(0, start, 2, how)
            assert (pages, books, clock) == (p, b, c)
    shells(s, books)
    assert all(c == list(range(1, len(b) + 4)) for c, b in zip(clock, books))
    assert all(x * y == w for x, q, y, w in pages.values())
    return dict(
        homes=s.n_homes,
        seed=seed,
        schedules=3,
        addresses=s.across.tolist(),
        digest=net.digest(pages, books),
        exchanges=len(pages),
        sampling_blocks=dict(Counter(counts)),
        disagreements=sum(a.w == -1 for a in pages.values()),
        last_version=clock[-1][-1],
        last_receiver=len(clock) - 1,
        versions_of_home_0=list(map(len, books[0])),
        pages=[(h, j, *pages[h, j]) for h, j in sorted(pages)],
    )


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    port = calibration()
    assert port["dimension"] == 12 and port["link_code_tests"] == 7200
    data = dict(
        calibration=port,
        exact=finite_check(),
        launch=launch_test(),
        page_format="home,peer,x,q,y,w",
        runs=[],
    )
    for level, seed in product((0, 1), (321, 881)):
        run_data = screen(level, seed)
        data["runs"].append(run_data)
        print(
            run_data["homes"],
            run_data["seed"],
            run_data["exchanges"],
            run_data["disagreements"],
        )
    print(data["exact"])
    print(
        "Delivered:",
        data["launch"]["cases"],
        "openings,",
        data["launch"]["unique_full_histories"],
        "different journals",
    )
    (RECORDS / "results.json").write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    main()
