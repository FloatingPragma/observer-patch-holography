"""Exchange locally timed echoes on the archived tagged aperture and grade the geometric controls."""

import argparse
from fractions import Fraction as Q
from itertools import permutations
import json
from pathlib import Path

import numpy as np

from .....electric import CHARGE_THIRDS, ElectricField, swap_term
from ....row_02.energy_exchange.route_field_clocks import clock_decoder
from ..fixed_volume import fixed_volume
from ..rim_optics import ARCHIVE, MANIFEST, RELEASE, RUN, SOURCE, load_faces

HERE = Path(__file__).resolve().parent
# Face index, named observer's outward seam, and starting word in its clock cycle.
STATIONS = {"52": (1, (52, 20), 2), "248": (0, (248, 251), 0), "43": (2, (43, 42), 1)}
WINDOW = 11


def stock_words():
    folder = ARCHIVE / RELEASE / "observations" / RUN
    owners = json.loads((folder / "manifest.json").read_text())["owners"]
    electric = np.memmap(
        folder / "material/electric.i8", dtype="i1", mode="r", shape=(owners, 8)
    )
    rows = np.memmap(
        folder / "material/rows.u8", dtype="u1", mode="r", shape=(owners, 48)
    )
    ends = set(SOURCE).union(*(pair for _, pair, _ in STATIONS.values()))
    stocks = {}
    for u in sorted(ends):
        assert rows[u, 1] == 1
        # On a sharp single stock -3 specifies the charged weak address, 0 its
        # neutral partner. Colour remains unresolved but all three book the same current.
        charge = int(electric[u, 6])
        stock = {-3: 5, 0: 4, 1: 1}[charge]
        assert CHARGE_THIRDS[stock] == charge
        stocks[u] = stock
    assert (stocks[52], stocks[40]) == (4, 5)
    return stocks


class LocalClock:
    """Isolated six-seam calibration copy read at the station's own seam."""

    def __init__(self, faces, station, decoder):
        idx, self.edge, epoch = STATIONS[station]
        face = faces[idx]

        def cycle(word):
            return list(zip(word, word[1:] + word[:1], strict=True))

        if self.edge not in cycle(face):
            face = list(reversed(face))
        assert self.edge in cycle(face)
        self.field = ElectricField(
            cycle(face), dict.fromkeys(cycle(face), 1), faces=[face]
        )
        self.jump = Q(0)
        self.decoder = decoder
        for _ in range(epoch):
            self.advance()

    def advance(self):
        before = self.field.read(*self.edge)
        self.field.step()
        self.jump = 3 * (self.field.read(*self.edge) - before)

    def mark(self):
        return self.decoder[self.field.read(*self.edge), self.jump]


def transfer(faces, initial, stocks, origin, mirror, delay, decoder, shutter=False):
    active = [faces[0], faces[2]] if shutter else faces
    blank, outward, echo = (
        ElectricField(initial, initial, faces=active) for _ in range(3)
    )
    clocks = {k: LocalClock(faces, k, decoder) for k in (origin, mirror)}
    edge_a, edge_b = (STATIONS[k][1] for k in (origin, mirror))
    send_at = clocks[origin].mark() + delay
    result = dict(send=None, reception=None, return_mark=None)

    def book(field, edge):
        u, v = edge
        before = field.read(u, v)
        field.apply_term(u, v, swap_term(stocks[u], stocks[v], before))
        return field.read(u, v) - before

    assert set(edge_a).isdisjoint(edge_b)
    for _ in range(max(WINDOW, delay + 7) + 1):
        local_a, local_b = (clocks[k].mark() for k in (origin, mirror))
        if local_a == send_at:
            result["send"] = local_a
            current = book(outward, edge_a)
            assert book(echo, edge_a) == current and current
            result["launch_current_thirds"] = str(current)
        incoming = outward.read(*edge_b) - blank.read(*edge_b)
        if incoming and result["reception"] is None:
            result["reception"] = local_b
            result["incident_flux_thirds"] = str(incoming)
            result["reply_current_thirds"] = str(book(echo, edge_b))
        returning = echo.read(*edge_a) - outward.read(*edge_a)
        if returning and result["return_mark"] is None:
            result["return_mark"] = local_a
            result["reply_flux_thirds"] = str(returning)
            break
        for field in (blank, outward, echo):
            field.step()
        for clock in clocks.values():
            clock.advance()
    return result


def monotone_ball(radius, records):
    """Bound a fixed-volume sphere using only sampled rate ratios and radial monotonicity."""
    shells = list(zip(records[:-1], records[1:], strict=True))
    lower, upper = Q(0), Q(0)
    rlo = rhi = None
    target = radius**3  # volume divided by 4*pi/3
    for (left, x), (right, y) in shells:
        lo, hi = sorted([x, y])
        width = right**3 - left**3
        # Monotonicity brackets the proper density throughout this shell.
        # Invert the larger cumulative volume first, giving the smaller radius.
        if rlo is None and upper + hi**3 * width >= target:
            rlo = left**3 + (target - upper) / hi**3
        if rhi is None and lower + lo**3 * width >= target:
            rhi = left**3 + (target - lower) / lo**3
        lower += lo**3 * width
        upper += hi**3 * width
    assert rlo is not None and rhi is not None and 0 < rlo <= rhi
    if (
        rlo == rhi
        and (record := next((z for r, z in records if r**3 == rlo), None)) is not None
    ):
        values = [record]
    else:
        values = [
            value
            for (left, x), (right, y) in shells
            if left**3 < rhi and right**3 > rlo
            for value in (x, y)
        ]
    # (A/Aflat)^(3/2) is rational and monotone in r and the lapse. Squaring
    # gives rational enclosures for the cube of the relative area.
    return (
        (rlo * min(values) ** 3 / target) ** 2,
        (rhi * max(values) ** 3 / target) ** 2,
    )


def controls():
    # Radar depth b and reference radius R are independent geometric calibration inputs here.
    b = radius = Q(1, 4)
    alternatives = {}
    for alpha in [Q(-1, 16), Q(0), Q(1, 16)]:
        ratio = 1 + alpha * b**2
        recovered = (ratio - 1) / b**2
        assert recovered == alpha
        alternatives[str(alpha)] = dict(
            remote_over_central_elapsed=str(ratio),
            central_einstein_projection=str(-12 * recovered),
            fixed_volume_area_ratio=fixed_volume(recovered, radius)[
                "area_over_control"
            ],
        )
    # f = r² (1-r²/b²)². f and f' vanish at b; near zero f = r² + O(r⁴).
    # At b=R its fixed-volume area derivative relative to 4*pi*R² depends only on the integral.
    integral = radius**5 * (Q(1, 5) - Q(2, 7) + Q(1, 9))
    hidden_derivative = -6 * integral / radius**3
    assert hidden_derivative == -Q(1, 105)
    grids = []
    alphas = (Q(-1, 16), Q(0), Q(1, 16))
    for count in (2, 4, 8, 16, 32):
        radii = [2 * radius * j / count for j in range(count + 1)]
        bounds = [
            monotone_ball(radius, [(r, 1 + a * r * r) for r in radii]) for a in alphas
        ]
        # An independent reader has only the clock-rate records, with their
        # radii and monotonicity supplied. The previous analytic integral grades it.
        for a, (lo, hi) in zip(alphas, bounds, strict=True):
            exact_lo, exact_hi = map(Q, alternatives[str(a)]["fixed_volume_area_ratio"])
            if a == 0:
                assert lo == hi == 1 and exact_lo <= 1 <= exact_hi
            else:
                assert lo <= exact_lo**3 <= exact_hi**3 <= hi
        disjoint = bounds[0][1] < bounds[1][0] and bounds[1][1] < bounds[2][0]
        grids.append(
            dict(
                shells=count,
                cube_of_relative_area_bounds={
                    str(a): list(map(str, bound))
                    for a, bound in zip(alphas, bounds, strict=True)
                },
                three_disjoint=disjoint,
            )
        )
    assert grids[-1]["three_disjoint"]
    return dict(
        monotone_clock_grids=grids,
        radar_depth=str(b),
        reference_radius=str(radius),
        quadratic_controls=alternatives,
        separation_in_clock_rate=str(b**2 / 16),
        disjoint_symmetric_error_below=str(b**2 / 32),
        rate_hidden_control=dict(
            proper_rate_ratio_at_b="1",
            central_einstein_uu_derivative="-12",
            relative_fixed_volume_area_derivative=str(hidden_derivative),
        ),
    )


def run():
    faces, initial, _, _ = (
        load_faces()
    )  # Authenticates the run manifest before reading rows.
    native_stocks = stock_words()
    exchanged = dict(initial)
    exchanged[tuple(sorted(SOURCE))] = -swap_term(4, 5, 3).flux
    other_stocks = dict(native_stocks)
    other_stocks[52], other_stocks[40] = other_stocks[40], other_stocks[52]
    work_drop = sum((initial[e] ** 2 - exchanged[e] ** 2) * Q(1, 18) for e in initial)
    assert work_drop == Q(1, 2)
    data = {}
    decoder = clock_decoder()
    long_decoder = {}
    electric, magnetic = Q(1), Q(0)
    for mark in range(1040):
        assert (electric, magnetic) not in long_decoder
        long_decoder[electric, magnetic] = mark
        magnetic -= 2 * electric
        electric += magnetic / 3
    assert all(long_decoder[w] == m for w, m in decoder.items())
    for name, flux, words in (
        ("native", initial, native_stocks),
        ("weak_exchange", exchanged, other_stocks),
    ):
        pairs = {}
        for a, b in permutations(STATIONS, 2):
            early, late = (
                transfer(faces, flux, words, a, b, delay, decoder) for delay in [0, 3]
            )
            elapsed = early["return_mark"] - early["send"]
            assert late["return_mark"] - late["send"] == elapsed
            clock_ratio = Q(
                late["reception"] - early["reception"], late["send"] - early["send"]
            )
            assert clock_ratio == 1
            gain = Q(early["incident_flux_thirds"]) / Q(early["launch_current_thirds"])
            assert gain == Q(early["reply_flux_thirds"]) / Q(
                early["reply_current_thirds"]
            )
            assert gain == Q(late["incident_flux_thirds"]) / Q(
                late["launch_current_thirds"]
            )
            pairs[f"{a}->{b}"] = dict(
                first=early,
                delayed=late,
                round_trip_local_marks=elapsed,
                earliest_transfer_gain=str(gain),
                received_per_emitted_mark=str(clock_ratio),
            )
        for a, b in permutations(STATIONS, 2):
            assert (
                pairs[f"{a}->{b}"]["earliest_transfer_gain"]
                == pairs[f"{b}->{a}"]["earliest_transfer_gain"]
            )
        # Shutter closes communication between the two outer faces in both directions.
        shutter = {
            f"{a}->{b}": transfer(faces, flux, words, a, b, 0, decoder, shutter=True)
            for a, b in (("248", "43"), ("43", "248"))
        }
        assert all(
            trace["reception"] is None and trace["return_mark"] is None
            for trace in shutter.values()
        )
        assert [pairs[k]["round_trip_local_marks"] for k in pairs] == [4, 4, 4, 6, 4, 6]
        # Distinct starting phases and a full long-delay replay extend the
        # resolving window of one link. No sample between appointments is interpolated.
        late = transfer(faces, flux, words, "52", "248", 1024, long_decoder)
        early = pairs["52->248"]["first"]
        assert (
            late["send"] - early["send"]
            == late["reception"] - early["reception"]
            == 1024
        )
        assert late["return_mark"] - late["send"] == 4
        data[name] = dict(
            pairs=pairs, middle_face_shutter=shutter, long_delayed_52_to_248=late
        )
    assert data["native"]["pairs"]["52->43"]["first"]["launch_current_thirds"] == "1"
    assert (
        data["weak_exchange"]["pairs"]["52->43"]["first"]["launch_current_thirds"]
        == "4"
    )
    return dict(
        archive_release=RELEASE,
        run=RUN,
        manifest_sha256=MANIFEST,
        selected_source_seam=SOURCE,
        local_field_work_drop=str(work_drop),
        clock_epochs={k: value[2] for k, value in STATIONS.items()},
        arms=data,
        geometric_calibration=controls(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    content = json.dumps(run(), indent=2) + "\n"
    receipt = HERE / "clock-survey.json"
    if args.verify:
        assert receipt.read_text() == content
    else:
        receipt.write_text(content)
    print(
        "Verified reciprocal echo triangles on both source arms and the proper-ball clock controls."
    )
