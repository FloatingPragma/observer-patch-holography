"""Weigh a neutral correlation and independently predict it by ordinary voltage transfer."""

from fractions import Fraction as Q
from itertools import product
from collections import Counter

from sympy import zeros, Matrix

from ....electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ...row_26.guard_reconstruction import sphere_transfer as st


def pulse_on_weighed_source(edges, stocks, flux):
    tour = (47, 44, 48, 51, 49, 46)
    listener_face = (48, 51, 50, 53, 55, 52)
    head = (55, 52)
    panels = []
    for arm, original in enumerate(stocks):
        background = {edge: Q(flux[j, arm]) for j, edge in enumerate(edges)}

        def read(route):
            field = ElectricField(edges, background, faces=(tour, listener_face))
            stock = original.copy()
            for i, j in zip(route, route[1:]):
                t = swap_term(stock[i], stock[j], field.read(i, j))
                stock[i], stock[j] = t.left, t.right
                field.apply_term(i, j, t)
            assert stock == original
            output = []
            for _ in range(7):
                output.append(field.read(*head))
                assert field.read(*head) == -field.read(*reversed(head))
                field.step()
            return output

        sham = read(())
        forward = read(tour + (tour[0],))
        backward = read(tuple(reversed(tour + (tour[0],))))
        assert len(set(sham)) == 1 and all(
            f - s == s - b for f, s, b in zip(forward, sham, backward)
        )
        panels.append([v - s for v, s in zip(forward, sham)])
    assert all(p == panels[0] for p in panels)
    arrival = next(i for i, v in enumerate(panels[0]) if v)
    return dict(
        launch_tour=tour,
        listening_seam=head,
        faces=[tour, listener_face],
        first_distinct_update=arrival,
        sham_subtracted_flux_thirds=list(map(str, panels[0])),
        reversed_tour_reverses_every_mark=True,
        source_branches_compared=len(stocks),
    )


def acquire(archive):
    owners, row = st.small_rows(archive, "level1")
    at = st.services(row)
    edges = sorted((i, j) for i in owners for j in at(i) if i < j)
    a, b, fixed = (0, 66), (1, 64), (47, 40)
    assert not any(i in (*a, *b) and j in (*a, *b) for i, j in edges)
    L = zeros(len(owners))
    for i, j in edges:
        L[i, i] += 1
        L[j, j] += 1
        L[i, j] -= 1
        L[j, i] -= 1

    def stocks(site_a, site_b):
        stock = [4] * len(owners)
        for site in (site_a, site_b, fixed[0]):
            stock[site] = 1
        stock[fixed[1]] = 5
        return stock

    arms = list(product(range(2), repeat=2))
    records = [stocks(a[i], b[j]) for i, j in arms]
    # Two further calibration preparations park the second movable charge at a third station.
    calibration_site = 56
    records.extend(stocks(site, calibration_site) for site in a)
    charges = Matrix([[CHARGE_THIRDS[s] for s in stock] for stock in records]).T
    # Gauge fix the last observer's potential; its Gauss law is still checked.
    reduced = L[:-1, :-1].to_DM().to_field()
    rhs = charges[:-1, :].to_DM().convert_to(reduced.domain)
    potential = (reduced.inv() * rhs).to_Matrix().col_join(zeros(1, len(records)))
    assert L * potential == charges
    flux = Matrix([list(potential.row(i) - potential.row(j)) for i, j in edges])
    for arm, stock in enumerate(records):
        for k, (i, j) in enumerate(edges):
            (t,) = repair_terms(stock[i], stock[j], Q(flux[k, arm]))
            assert (t.left, t.right, t.flux, t.collar) == (
                stock[i],
                stock[j],
                flux[k, arm],
                None,
            )
            exchange = swap_term(stock[i], stock[j], t.flux)
            assert (
                exchange.left == stock[i]
                and exchange.right == stock[j]
                and exchange.flux == t.flux
            ) == (stock[i] == stock[j])
    same, opposite = (0, 3), (1, 2)
    # Every same-edge stock-pair panel ties. Thus its material-parity and load meters tie as well.
    for i, j in edges:

        def joint(group):
            return Counter((records[k][i], records[k][j]) for k in group)

        assert joint(same) == joint(opposite)
    assert flux[:, 0] + flux[:, 3] == flux[:, 1] + flux[:, 2]
    budgets = [col.dot(col) / 18 for col in (flux[:, k] for k in range(4))]

    def mean(pair):
        return sum(budgets[i] for i in pair) / 2

    difference = mean(same) - mean(opposite)
    # Independent input: move only the first positive stock with the second pinned.
    # The change in potential drop at the second pair forecasts the held energy contrast.
    voltages = [potential[b[0], k] - potential[b[1], k] for k in (4, 5)]
    assert difference == (voltages[0] - voltages[1]) / 18 and difference != 0
    return dict(
        manifest_sha256=st.SMALL["level1"],
        owners=len(owners),
        enrolled_edges=len(edges),
        source_sites=[list(a), list(b)],
        fixed_colour_and_lower=list(fixed),
        incremental_pulse=pulse_on_weighed_source(edges, records[:4], flux),
        pairs_checked=len(edges),
        equal_mean_fluxes=flux.rows,
        branch_energy=list(map(str, budgets)),
        mean_energy_same=str(mean(same)),
        mean_energy_opposite=str(mean(opposite)),
        calibration_site=calibration_site,
        voltage_change=str(voltages[0] - voltages[1]),
        energy_difference=str(difference),
        after_ordinary_electric_subtraction="0",
    )
