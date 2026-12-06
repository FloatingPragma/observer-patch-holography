"""Count distinct native sources and test addition of two disjoint prepared records."""

from collections import deque
from fractions import Fraction as Q
from itertools import combinations, product

from ...row_26.guard_reconstruction import sphere_transfer as st
from ...row_26.four_routes.guards import census, coarse_rule
from ...row_26.guard_reconstruction.work import (
    OUTCOMES,
    KAPPA,
    REFINEMENTS,
    resident_spectrum,
)


def gap(roles, at):
    schedule = st.booking(roles)
    book, opens = census(schedule, [schedule[2], schedule[4]], coarse_rule())
    owners = book["owners"]
    incident = {tuple(sorted((v, u))) for v in owners for u in at(v)}
    bonds = schedule + sorted(incident - {tuple(sorted(e)) for e in schedule})
    assert book["both_birth_weight"] == 132
    values = [Q(0), Q(0)]
    for w, (signs, _) in opens.items():
        if signs[0] != signs[1]:
            continue
        levels = (0, 4) if signs[0] == 0 else (6, 5)
        for f in product(*(REFINEMENTS[x] for x in w)):
            g, h = (f[owners.index(r)] for r in (roles[2], roles[5]))
            if g not in levels or h not in levels:
                continue
            weight = Q(-1 if g == h else 1, 132)
            for j, route in enumerate([(), (schedule[0],)]):
                spectra = resident_spectrum(
                    tuple(range(6)),
                    owners,
                    bonds,
                    schedule=schedule,
                    refinements=tuple((x,) for x in f),
                    exchanges=route,
                )
                values[j] += weight * sum(
                    p * (KAPPA * k + n)
                    for law in spectra
                    for (k, n), p in zip(OUTCOMES, law, strict=True)
                )
    assert values == [0, Q(17, 66)]
    return set(u for e in bonds for u in e), values[1]


def archived_census(row, centre, radii):
    at = st.services(row)
    dist = {centre: 0}
    q = deque([centre])
    while q:
        i = q.popleft()
        if dist[i] >= max(radii):
            continue
        for j in sorted(at(i)):
            if j not in dist:
                dist[j] = dist[i] + 1
                q.append(j)

    def strict(e):
        a, b = e
        records = []
        for i, j in ((a, b), (b, a)):
            peers, rec = row(i)
            records.append(int(rec[4 + peers.index(j)]) >> 4)
        assert records[0] == records[1]
        return records[0] == 1

    actual = []
    for roles in st.find_sources(sorted(dist), at):
        schedule = st.booking(roles)
        actual.append(
            (dist[roles[0]], all(strict(e) for e in (schedule[2], schedule[4])))
        )
    return [
        dict(
            hops=r,
            centres=sum(x <= r for x in dist.values()),
            eligible=sum(d <= r for d, _ in actual),
            both_births=sum(d <= r and b for d, b in actual),
        )
        for r in radii
    ]


def read(archive, modular):
    all_owners, rows = st.small_rows(archive, "level2")
    at = st.services(rows)
    roles = list(st.find_sources(all_owners, at))
    supports = [gap(s, at) for s in roles]
    disjoint = [
        (a, b)
        for a, b in combinations(range(len(roles)), 2)
        if not supports[a][0] & supports[b][0]
    ]
    assert disjoint
    a, b = disjoint[0]
    reference = [
        (i, j, n)
        for i, row in enumerate(modular["reference_counts"])
        for j, n in enumerate(row)
        if n
    ]
    held = modular["positive_counts"]
    # The lifted 49-cell reference retains both reports in one copy.
    # Products and normalization certify the exact coefficient of log(2).
    factor = Q(1)
    denominator = 132**2
    for (i, j, n), (u, v, m) in product(reference, repeat=2):
        change = held[i][j] * held[u][v] - n * m
        factor *= Q(n * m) ** (-change)
    exponent = Q(2, 66)
    assert factor == 2 ** int(denominator * exponent)
    # The duplicated journal has the same joint probability on its diagonal
    # as the original report. There are no off-diagonal outcomes in its support.
    duplicate = Q(1)
    for i, j, n in reference:
        duplicate *= Q(n) ** (n - held[i][j])
    assert duplicate == 2 ** (132 // 66)
    assert sum(supports[k][1] for k in (a, b)) == Q(17, 33)
    # Can all five placements be used simultaneously without sharing a readout?
    groups = [
        group
        for size in range(1, len(roles) + 1)
        for group in combinations(range(len(roles)), size)
        if all((i, j) in disjoint for i, j in combinations(group, 2))
    ]
    largest = max(groups, key=len)
    assert len(largest) == len(roles) == 5
    panels = [
        archived_census(st.mounted_rows(archive, cut), st.TARGET[0], (8, 16, 32))
        for cut in (3000, 7904)
    ]
    assert panels[0] == panels[1]
    return dict(
        native_hop_census=dict(
            centre=st.TARGET[0], cuts=[3000, 7904], panels=panels[0]
        ),
        manifest=st.SMALL["level2"],
        eligible_placements=[list(s) for s in roles],
        independent_incident_panels=list(largest),
        tested_pair=[a, b],
        disjoint_pairs=len(disjoint),
        measured_joined_energy_per_placement=[str(v) for _, v in supports],
        two_independent_charge_in_log2=str(exponent),
        two_independent_energy="17/33",
        same_report_duplicated_charge_in_log2="1/66",
    )
