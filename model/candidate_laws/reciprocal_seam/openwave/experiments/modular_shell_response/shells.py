"""Read a three-station clock slope and independently solve native two-terminal annuli."""

from collections import deque
from fractions import Fraction as Q
from hashlib import sha256
import json

from sympy import zeros

from ...row_26.guard_reconstruction import sphere_transfer as st
from ...row_26.radial_clock_ruler import replay as clock
from model.candidate_laws.interval_echo_published_records.spherical_dust.body import (
    gravitational_mass,
)


def hop_annuli(at, centre):
    distance = {centre: 0}
    queue = deque([centre])
    while queue:
        i = queue.popleft()
        if distance[i] == 8:
            continue
        for j in at(i):
            if j not in distance:
                distance[j] = distance[i] + 1
                queue.append(j)

    def resistance(r, s):
        # Drive unit voltage between the two wired shells. Interior observers read
        # zero net current. Count only the crossing bonds at each terminal.
        nodes = sorted(i for i, d in distance.items() if r < d < s)
        indices = {v: i for i, v in enumerate(nodes)}
        L = zeros(len(nodes))
        rhs = zeros(len(nodes), 1)
        for i, n in indices.items():
            for j in at(i):
                L[n, n] += 1
                if distance[j] == r:
                    rhs[n] += 1
                elif distance[j] != s:
                    L[n, indices[j]] -= 1
        potentials = {i: 1 for i, d in distance.items() if d == r}
        potentials.update({i: 0 for i, d in distance.items() if d == s})
        if nodes:
            solution = L.to_DM().to_field().lu_solve(rhs.to_DM().to_field()).to_Matrix()
            assert L * solution == rhs
            potentials.update(zip(nodes, solution, strict=True))
        current = sum(
            1 - potentials[j]
            for i, d in distance.items()
            if d == r
            for j in at(i)
            if distance[j] == r + 1
        )
        outer = sum(
            potentials[j]
            for i, d in distance.items()
            if d == s
            for j in at(i)
            if distance.get(j) == s - 1
        )
        assert current == outer and current > 0
        return 1 / Q(current)

    readings = {
        pair: resistance(*pair)
        for pair in [(1, 2), (2, 4), (4, 8), (1, 4), (1, 3), (3, 6), (2, 6), (1, 6)]
    }
    scaled = readings[2, 4] / readings[1, 2]
    series = readings[1, 4] - readings[1, 2] - readings[2, 4]
    assert scaled != Q(1, 2)
    return dict(
        centre=centre,
        observed_radii="enrolled hops",
        shell_populations=[sum(v == r for v in distance.values()) for r in range(9)],
        effective_resistances={f"{r}-{s}": str(v) for (r, s), v in readings.items()},
        first_dilation_ratio=str(scaled),
        second_dilation_ratio=str(readings[4, 8] / readings[2, 4]),
        splitting_at_two_difference=str(series),
    )


def dust():
    path = clock.HERE / "receipt.json"
    data = json.loads(path.read_bytes())
    ordinary = Q(data["same_ordinary_count"])
    overlap = Q(data["extra_count"])
    result = []
    for entry, mass in zip(
        data["positive_controls"], (ordinary, ordinary + overlap), strict=True
    ):
        mu = gravitational_mass(mass)
        readings = entry["calibration"] + [entry["held_radar_and_clock"]]
        ys, _ = clock.interval_inputs(readings)
        y4, y7, y12 = ys

        # Normalized squared lapse gives an exact inverse-radius potential in this
        # fixture. No measured mass enters the shape forecast for either held clock.
        def inverse_gap(r, s):
            return Q(1, r) - Q(1, s)

        def shape_at(r):
            return 1 + (y4 - 1) * clock.value(inverse_gap(2, r) / inverse_gap(2, 4))

        forecasts = []
        for r, reading in [(7, y7), (12, y12)]:
            prediction = shape_at(r)
            assert prediction.a <= reading.b and reading.a <= prediction.b
            # Independent absolute normalization supplied before any exposure.
            predicted = clock.value((1 - 2 * mu / r) / (1 - mu))
            assert predicted in reading and predicted in prediction
            # 2D radial spreading (log potential) agrees at both calibration radii.
            wrong = 1 + (y4 - 1) * clock.iv.ln(clock.value(Q(r, 2))) / clock.iv.ln(2)
            assert wrong.a > reading.b
            forecasts.append(
                dict(
                    radius=r,
                    read=clock.display(reading),
                    predicted=clock.display(prediction),
                    two_dimensional_control=clock.display(wrong),
                )
            )
        ratio = (y7 - y4) / (7 - 4) / ((y4 - 1) / (4 - 2))
        assert clock.value(Q(2, 7)) in ratio
        result.append(
            dict(
                arm=entry["arm"],
                source_mass=str(mass),
                G_before_clock=str(mu / mass),
                secant_ratio_4_to_7_over_2_to_4=clock.display(ratio),
                held=forecasts,
            )
        )
    return dict(source_sha256=sha256(path.read_bytes()).hexdigest(), arms=result)


def read(archive):
    checks = []
    for radius in (3000, 7904):
        at = st.services(st.mounted_rows(archive, radius))
        checks.append(hop_annuli(at, st.TARGET[2]))
    assert checks[0] == checks[1]
    return dict(native_hop_shells=checks[0], static_dust_clocks=dust())
