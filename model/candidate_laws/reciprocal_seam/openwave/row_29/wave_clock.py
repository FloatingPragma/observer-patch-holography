"""Compare a free field's long-wave velocity with a clocked neutral stock on the regular tangent chart."""

import argparse
from collections import Counter, defaultdict, deque
from copy import deepcopy
from fractions import Fraction
from hashlib import sha256
import json
from math import comb
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import VACANT, WEAK_UP
from ...electric import CHARGE_THIRDS, ElectricField, swap_term
from ..receipts import matches
from ..row_02.defect_comparison.particle_catalogue.screen_geometry import screen_coordinates
from ..row_02.energy_exchange.observer_route_clocks import SHOTS, chip_response, elapsed
from ..row_04.local_visibility import aperture
from ..row_04.phase_domain import APERTURE_SHA256, HERE as CAMERA_DIR, require
from .finite_pulse import STEP, charge_reference, edge, prepare, sides
from .spatial_carrier import camera_charts, magnetic_records, prepare_wave, source

OUT = Path(__file__).with_name("wave-clock.json")
SIZE = 9
FLOOR = Fraction(1, 1000)
RAYS = ((1, -1), (1, 1))


def tangent(size):
    """Periodic two-owner cell of the signed honeycomb comparison in finite_pulse."""
    require(size >= 7, "Need separate signed neighbors and a two-step held front")
    def owner(m, n, sub):
        return 2 * (size * (m % size) + n % size) + sub

    faces = {}
    for m in range(size):
        for n in range(size):
            faces[m, n] = (owner(m, n, 0), owner(m, n, 1), owner(m+1, n, 0),
                           owner(m+1, n-1, 1), owner(m+1, n-1, 0), owner(m, n-1, 1))
    edges = sorted({edge(a, b) for f in faces.values() for a, b in sides(f)})
    return owner, faces, edges


def circulation_field(edges, faces, launch):
    return ElectricField(edges, {pair: 3 for pair in sides(launch)}, faces=faces)


def magnetic_step(field, faces, readings):
    """Each receiving face integrates its six signed outward electric readings."""
    for k, f in faces.items():
        readings[k] -= STEP * sum(field.read(a, b) for a, b in sides(f))
    field.step(STEP)
    require(all(readings[k] == field._magnetic[f] for k, f in faces.items()),
            "Signed readings disagree with the native magnetic update")


def commission_hand(owner, window, rate, origin, rng, subcontacts_per_interval=1):
    """Prepare a local count record at every appointment before opening the signal trials."""
    def stamp(mark):
        return rng.binomial(SHOTS, chip_response(origin + rate * mark)).tolist()

    cal = [stamp(mark * subcontacts_per_interval) for mark in (0, 1, 3)]
    gain = elapsed(cal[0], cal[1])
    require(gain > 0 and elapsed(cal[0], cal[2]) == 3 * gain, "Reserved clock comparison differs")
    return {"owner": owner, "calibration_clicks": cal, "pulses_per_reference_interval": gain,
            "stamps": [stamp(t) for t in range(window+1)]}


def read_hand(hand, appointment):
    before, after = hand["stamps"][0], hand["stamps"][appointment]
    return {"owner": hand["owner"], "calibration_clicks": hand["calibration_clicks"], "event_clicks": [before, after],
            "pulses_per_reference_interval": hand["pulses_per_reference_interval"],
            "reference_intervals": str(Fraction(elapsed(before, after), hand["pulses_per_reference_interval"]))}


def marker_trial(field, faces, path, target_face, cadence):
    """A neutral material tag and an electric pulse share the same receiver and clock bookings."""
    require(len(set(path)) == len(path), "Marker route revisits a station")
    require(CHARGE_THIRDS[VACANT] == CHARGE_THIRDS[WEAK_UP] == 0, "Marker would source the field")
    stocks = dict.fromkeys(path, VACANT)
    stocks[path[0]] = WEAK_UP
    words = dict.fromkeys(faces, Fraction(0))
    read = []
    for hop, (a, b) in enumerate(zip(path, path[1:]), 1):
        for slot in range(cadence):
            if slot == cadence - 1:
                term = swap_term(stocks[a], stocks[b], field.read(a, b))
                require(term.amplitude == 1 and term.flux == term.prior_flux, "Marker produced a current")
                field.apply_term(a, b, term)
                stocks[a], stocks[b] = term.left, term.right
            magnetic_step(field, faces, words)
            read.append([str(words[target_face]), stocks[path[-1]]])
        require(stocks[b] == WEAK_UP, "Marker disappeared during the booked exchange")
    require([stock for _, stock in read] == [VACANT] * (len(read)-1) + [WEAK_UP],
            "The terminal station read the marker at a different appointment")
    return read


def material_path(owner, ray):
    if ray == (1, -1):
        cells = ((0, 0, 0), (0, -1, 1), (1, -1, 0))
    elif ray == (1, 1):
        cells = ((0, 0, 0), (0, 0, 1), (1, 0, 0), (1, 0, 1), (1, 1, 0))
    else:
        raise ValueError("Unregistered ray")
    return [owner(*site) for site in cells]


def dispersion(stencil):
    """Recover the small-momentum frequency quadratic form from the measured signed impulse."""
    # For B0=0, E0=3 C e0 the first native magnetic step reads -3 h K e0.
    # lambda(k)=sum_r K_r cos(k.r). Its constant term vanishes by charge closure.
    require(sum(stencil.values()) == 0 and all(stencil.get((-a, -b)) == v for (a, b), v in stencil.items()),
            "A constant or an odd term survives in the impulse")
    quadratic = sp.zeros(2)
    for r, value in stencil.items():
        direction = sp.Matrix(r)
        quadratic += sp.Rational(value) * direction * direction.T / (6 * sp.Rational(STEP))
    require(quadratic.is_positive_definite, "Measured small-momentum form is singular")
    return quadratic


def group_speed_bound(stencil, q):
    """Certify the sharp wavepacket speed bound on the infinite periodic comparison.

    With A the three positive neighbor rows and s=sin(Ak/2), write S=sum(s²)
    and y=s*cos(Ak/2), entrywise. The positive-frequency branch has group
    velocity v=h A.T y / sqrt(S*(1-h²*S)). Its low-frequency metric is Q=A.T A.
    """
    offsets = sorted(r for r, v in stencil.items() if r > (0, 0) and v == 1)
    a = sp.Matrix(offsets)
    require(len(stencil) == 7 and stencil[(0, 0)] == -6 and len(offsets) == 3
            and all(stencil.get((-i, -j)) == 1 for i, j in offsets) and a.T*a == q,
            "Measured face array lacks the three-direction symbol")
    projection = a*q.inv()*a.T
    normal, = a.T.nullspace()
    normal_norm = normal.dot(normal)
    require(sp.eye(3)-projection == normal*normal.T/normal_norm, "Incorrect direction-space projection")
    # The denominator of v.T Q^{-1} v / h² minus its numerator is a sum
    # of squares plus a strictly positive multiple of S² at every nonzero frequency.
    h = sp.Rational(STEP)
    s = sp.symbols("s:3")
    y = sp.Matrix(sp.symbols("y:3"))
    total = sum(v**2 for v in s)
    variance = sum((s[i]**2-s[j]**2)**2 for i in range(3) for j in range(i)) / 3
    margin = sp.Rational(1, 3) - h**2
    residual = total*(1-h**2*total) - y.dot(projection*y)
    decomposition = normal.dot(y)**2/normal_norm + variance + margin*total**2
    fundamental = {value**2: point**2*(1-point**2) for value, point in zip(y, s, strict=True)}
    require(sp.expand(sp.expand(residual-decomposition).subs(fundamental)) == 0 and margin > 0,
            "The field group speed lacks its positive global remainder")
    return {"positive_face_offsets": offsets, "projection_normal": list(map(str, normal)),
            "squared_sine_sum_upper_bound": 3, "minimum_stability_factor": str(1 - 3*h**2),
            "strict_remainder_coefficient": str(margin), "sharp_squared_metric_speed": str(h**2)}


def neutral_word(field, path, readers):
    """Transport one neutral binary mark and identify the station that actually reads it."""
    stocks = dict.fromkeys(readers, WEAK_UP)
    stocks[path[0]] = VACANT
    for a, b in zip(path, path[1:]):
        term = swap_term(stocks[a], stocks[b], field.read(a, b))
        require(term.amplitude == 1 and term.flux == term.prior_flux, "Range marker sourced a field")
        field.apply_term(a, b, term)
        stocks[a], stocks[b] = term.left, term.right
    terminal, = [p for p, stock in stocks.items() if stock == VACANT]
    return terminal


def neutral_range():
    """Measure the displacement kernel without illuminating any wave faces."""
    data = json.loads((CAMERA_DIR / "phase-aperture.json").read_bytes())
    # aperture() authenticates the address list and chart against the release.
    chart = aperture()
    coordinates = {p: tuple(map(int, row[:2])) for p, row in zip(
        chart.sites, screen_coordinates("l202", chart.sites), strict=True)}
    settings = {"archived_enrollment": chart.edges, "all_gateway_rebooking": [g[:2] for g in data["gateways"]]}
    results = {}
    kernel = None
    for setting, edges in settings.items():
        graph = defaultdict(list)
        for a, b in edges:
            graph[a].append(b)
            graph[b].append(a)
        idle = ElectricField(edges)
        # A recorded three-way choice at every contact gives equal weights to the
        # nine words. The return words remain part of the range calibration.
        eligible = set(chart.sites)
        complete = []
        for _ in range(4):
            eligible = {p for p in eligible if len(graph[p]) == 3 and set(graph[p]) <= eligible}
            complete.append(eligible)

        def terminal_counts(start, contacts):
            paths = [[start]]
            for _ in range(contacts):
                paths = [path + [q] for path in paths for q in sorted(graph[path[-1]])]
            counts = Counter()
            measured = []
            readers = {p for path in paths for p in path}
            for path in paths:
                end = neutral_word(idle, path, readers)
                dx = tuple(b-a for a, b in zip(coordinates[start], coordinates[end], strict=True))
                require(all(x % 3 == 0 for x in dx), "Even-contact reader has no integral translation label")
                delta = tuple(x//3 for x in dx)
                counts[delta] += 1
                measured.append([path, end, delta])
            return counts, measured

        require(complete[1] and complete[3], "No complete neutral-mark calibration and held paths")
        for start in sorted(complete[1]):
            observed, routes = terminal_counts(start, 2)
            if kernel is None:
                kernel = observed
            require(observed == kernel and sum(observed.values()) == 9, "Position-dependent two-contact kernel")
            if start == min(complete[1]):
                example = routes
        # A separate four-contact session checks the convolution inferred from two contacts.
        folded = Counter()
        for (u, v), a in kernel.items():
            for (p, q), b in kernel.items():
                folded[u+p, v+q] += a*b
        held_start = min(complete[3])
        held, _ = terminal_counts(held_start, 4)
        require(held == folded and sum(held.values()) == 81, "Two-contact model misses a held four-contact path")
        results[setting] = {"owners_with_nine_bookings": len(complete[1]), "two_contact_words": 9*len(complete[1]),
                            "first_complete_owner_measurements": example,
                            "four_contact_holdout_owner": held_start, "four_contact_holdout_words": 81,
                            "four_contact_eligible_owners": len(complete[3])}
    mean = sum((v*sp.Matrix(key) for key, v in kernel.items()), sp.zeros(2, 1)) / 9
    require(mean == sp.zeros(2, 1), "Mark ensemble drifts in the measured translation chart")
    covariance = sum((v*sp.Matrix(key)*sp.Matrix(key).T for key, v in kernel.items()), sp.zeros(2)) / 9
    require(covariance.is_positive_definite, "Neutral range is singular")
    return kernel, covariance, results


def range_transfer(kernel, covariance, tangent_record):
    """Use only the neutral-mark records to predict the electric pulse and free recurrence."""
    _, faces, edges = tangent(SIZE)
    field = circulation_field(edges, faces.values(), faces[0, 0])
    words = dict.fromkeys(faces, Fraction(0))
    old = dict(words)
    current = dict(words)
    # At h=1/3 and unit charge the measured two-contact counts predict B1=9(P-I)e0.
    for (u, v), count in kernel.items():
        current[u % SIZE, v % SIZE] = count
    current[0, 0] -= 9
    for _ in range(6):
        magnetic_step(field, faces, words)
        require(words == current, "Held signed pulse differs from the independent neutral transport kernel")
        following = {uv: current[uv] - old[uv] + sum(
            Fraction(count, 9) * current[(uv[0]-u) % SIZE, (uv[1]-v) % SIZE] for (u, v), count in kernel.items())
                     for uv in faces}
        old, current = current, following
    q = sp.Matrix(tangent_record["small_momentum_quadratic_form"])
    require(q == sp.Rational(9, 2)*covariance, "Independent neutral calibration disagrees with wave dispersion")
    metric = covariance.inv()
    squared_speeds = []
    for row in tangent_record["directions"]:
        ray = sp.Matrix(row["primitive_displacement"])
        length_squared = ray.dot(metric*ray)
        intervals = sp.Rational(row["trials"][0]["receiver_hand"]["reference_intervals"])
        squared_speeds.append(str(length_squared / intervals**2))
    return {"two_contact_kernel_counts": [[*uv, n] for uv, n in sorted(kernel.items())],
            "two_contact_covariance": [list(map(str, row)) for row in covariance.tolist()],
            "range_tensor_inverse_covariance": [list(map(str, row)) for row in metric.tolist()],
            "held_whole_torus_magnetic_readings": 6*len(faces), "independently_predicted_free_operator": "I+P",
            "sharp_squared_wavepacket_speed_per_interval": str(sp.Rational(9, 2)*sp.Rational(STEP)**2),
            "directed_marker_squared_speeds_per_interval": squared_speeds}


def finite_range_transfer():
    """Read the finite two-contact operator, including missed returns on the actual aperture."""
    camera, charts = camera_charts()
    sites = [p for p, _ in camera["sites"]]
    coords = {p: tuple(map(int, row[:2])) for p, row in zip(sites, screen_coordinates("l202", sites), strict=True)}
    panels = {}
    archived = charts["archived_enrollment"]
    launch, = [uv for uv, face in archived.faces.items() if edge(1557806150, 1557806151) in
               {edge(a, b) for a, b in sides(face)}]
    for name, chart in charts.items():
        graph = defaultdict(list)
        for a, b in chart.edges:
            graph[a].append(b)
            graph[b].append(a)
        blank_link = ElectricField(chart.edges)
        # All six translation-consistent choices of a local material receiver on each face.
        lifts = defaultdict(dict)
        incidence = defaultdict(list)
        for uv, face in chart.faces.items():
            center = tuple(Fraction(sum(coords[p][axis] for p in face), 6) for axis in (0, 1))
            require(all(val.denominator == 1 for val in center), "Face center has no integral corner offsets")
            for p in face:
                delta = tuple(int(a-b) for a, b in zip(coords[p], center, strict=True))
                lifts[delta][uv] = p
            for a, b in sides(face):
                incidence[edge(a, b)].append((uv, 1 if a < b else -1))
        require(len(lifts) == 6 and all(len(rows) == len(chart.faces) for rows in lifts.values()),
                "Some physical faces lack a translated corner")
        # Signed field operator, evaluated independently of the material receiver assignment.
        gram = {uv: Counter() for uv in chart.faces}
        for contacts in incidence.values():
            for a, x in contacts:
                for b, y in contacts:
                    gram[a][b] += x*y
        # Each accepted route is an actual two-swap experiment. The receiver assay
        # includes every owner reachable in two steps, including the departure station.
        arrivals = {}
        for start in sorted({p for rows in lifts.values() for p in rows.values()}):
            paths = [(start, middle, end) for middle in graph[start] for end in graph[middle]]
            receivers = {p for path in paths for p in path}
            actual = Counter()
            for path in paths:
                actual[neutral_word(blank_link, path, receivers)] += 1
            arrivals[start] = actual
        # Freeze the neutral records, then release a charged Fourier-independent test preparation.
        parked, stocks, routes, _ = source(chart)
        weights = {uv: sha256(f"held loop {uv[0]} {uv[1]}".encode()).digest()[0] % 3 - 1 for uv in chart.faces}
        pulse = prepare_wave(chart, parked, stocks, routes, weights)
        observed = [dict(zip(chart.faces, (a-b for a, b in zip(on, off, strict=True)), strict=True))
                    for on, off in zip(magnetic_records(pulse, chart, 6),
                                       magnetic_records(deepcopy(parked), chart, 6), strict=True)]
        front = None
        panel = []
        for corner, placements in sorted(lifts.items()):
            at = {p: uv for uv, p in placements.items()}
            require(len(at) == len(chart.faces), "A material receiver represents two faces")
            rows, deficits = {}, {}
            failed = outside = 0
            for uv, p in placements.items():
                outcomes = arrivals[p]
                rows[uv] = {at[end]: count for end, count in outcomes.items() if end in at}
                failed += 9 - sum(outcomes.values())
                outside += sum(n for end, n in outcomes.items() if end not in at)
                deficit = 3 - outcomes[p]
                deficits[uv] = deficit
                require(deficit >= 0 and all(gram[uv][other] == 9*(uv == other) - count - deficit*(uv == other)
                        for other, count in rows[uv].items())
                        and set(gram[uv]) == set(rows[uv]), "Neutral kernel fails a signed finite matrix entry")
            require(all(rows[v][u] == n for u, row in rows.items() for v, n in row.items()),
                    "Reversing two marker contacts changes their multiplicity")
            # Every corner gives the same accepted remote transitions. Lock the lexicographically
            # first corner for the all-face pulse and a local paired-cadence trial.
            if front is None:
                front = bounded_front(chart, launch, parked, stocks, routes, rows)
                if name == "archived_enrollment":
                    front["local_paired_read"] = native_paired_reader(
                        chart, launch, parked, stocks, routes, graph, placements, rows, incidence)

            def projected(values):
                return {u: sum(n*values[v] for v, n in row.items()) for u, row in rows.items()}

            held_errors = {}
            for label, returns in (("direct", dict.fromkeys(rows, 0)), ("with_missing_returns", deficits)):
                previous = dict.fromkeys(rows, 0)
                sampling = projected(weights)
                current = {u: sampling[u] - (9-returns[u])*weights[u] for u in rows}
                failures = []
                for target in observed:
                    failures.append(sum(current[u] != target[u] for u in rows))
                    sampling = projected(current)
                    previous, current = current, {u: current[u] - previous[u] + Fraction(
                        sampling[u] + returns[u]*current[u], 9) for u in rows}
                held_errors[label] = failures
            require(not any(held_errors["with_missing_returns"]), "Neutral transfer misses a held release reading")
            panel.append({"corner_offset": list(corner), "unavailable_two_contact_words": failed,
                          "valid_words_ending_outside_the_face_receivers": outside,
                          "owners_with_missing_return": sum(d > 0 for d in deficits.values()),
                          "missing_return_words": sum(deficits.values()), "held_disagreements": held_errors})
        panels[name] = {"faces": len(chart.faces), "words_per_corner": 9*len(chart.faces),
                        "held_values_per_corner": 6*len(chart.faces), "corners": panel,
                        "paired_mark_and_wave_front": front}
    return panels


def bounded_front(chart, launch, parked, stocks, routes, rows):
    """Keep mark paths only when every pair ends at a registered face representative."""
    visited = {launch: (0, 1)}
    shell = {launch}
    depth = 0
    while shell:
        following = Counter()
        for u in shell:
            for v, n in rows[u].items():
                if v not in visited:
                    following[v] += visited[u][1]*n
        depth += 1
        visited.update({v: (depth, count) for v, count in following.items()})
        shell = set(following)
    last = max(d for d, _ in visited.values())
    positive = prepare_wave(chart, parked, stocks, routes, {launch: 1})
    blank = deepcopy(parked)
    observed = {}
    for t, (on, off) in enumerate(zip(magnetic_records(positive, chart, last),
                                      magnetic_records(blank, chart, last), strict=True), 1):
        for uv, a, b in zip(chart.faces, on, off, strict=True):
            if a != b:
                observed.setdefault(uv, (t, a-b))
    require(observed.pop(launch) == (1, -6), "Unexpected magnetic reading at the source itself")
    expected = {uv: (d, Fraction(n, 9**(d-1))) for uv, (d, n) in visited.items() if d}
    require(observed == expected, "The distributed mark misses a native remote wave front")
    return {"source_face": launch, "remote_first_changes": len(observed), "last_first_update": last,
            "unreached_faces": len(chart.faces)-len(visited),
            "first_changes_per_field_update": [sum(t == tick for t, _ in observed.values()) for tick in range(1, last+1)]}


def native_paired_reader(chart, launch, parked, stocks, routes, graph, placements, rows, incidence):
    """Date a shortest enrolled marker route at its terminal private seam, including its half intervals."""
    # Choose the first two-round destination with its own local outward magnetic meter.
    path_options = []
    for mid in rows[launch]:
        for target in rows[mid]:
            if target in rows[launch]:
                continue
            for a, b in sides(chart.faces[target]):
                if a == placements[target] and len(incidence[edge(a, b)]) == 1:
                    path_options.append((target, mid, (a, b)))
    target, mid, seam = min(path_options)
    path = [placements[launch]]
    for uv in (mid, target):
        dest = placements[uv]
        middle, = set(graph[path[-1]]) & set(graph[dest])
        path.extend((middle, dest))
    require(all(stocks[p] == WEAK_UP for p in path), "Neutral tag would replace charged stock")
    marked = {**stocks, path[0]: VACANT}
    rng = np.random.default_rng(2026120389)
    stations = [commission_hand(p, 4, j+1, .2+j/7, rng, subcontacts_per_interval=2)
                for j, p in enumerate((path[0], path[-1]))]
    illuminated = prepare_wave(chart, parked, stocks, routes, {launch: 1})
    blank = deepcopy(parked)
    trace = []
    for t, (a, b) in enumerate(zip(path, path[1:]), 1):
        before = illuminated.read(*seam) - blank.read(*seam)
        for field in (illuminated, blank):
            term = swap_term(marked[a], marked[b], field.read(a, b))
            require(term.amplitude == 1 and term.prior_flux == term.flux, "Paired release tag sources a field")
            field.apply_term(a, b, term)
            if t % 2 == 0:
                field.step(STEP)
        marked[a], marked[b] = term.left, term.right
        value = (illuminated.read(*seam) - blank.read(*seam) - before) / STEP
        trace.append([str(value), marked[seam[0]], read_hand(stations[1], t)["reference_intervals"]])
    n = sum(row.get(target, 0) * rows[launch].get(u, 0) for u, row in rows.items())
    require(trace == [["0", WEAK_UP, "1/2"], ["0", WEAK_UP, "1"], ["0", WEAK_UP, "3/2"],
                      [str(Fraction(n, 9)), VACANT, "2"]], "Paired local arrivals disagree")
    return {"registered_faces": [launch, mid, target], "marker_path": path, "receiver_seam": seam,
            "by_subcontact": trace, "distributed_mark_fraction_at_first": str(Fraction(n, 81)),
            "source_and_receiver_clocks": [read_hand(hand, 4) for hand in stations]}


def leading_front(ray, cells):
    """First magnetic contrast of a whole-unit loop from shortest same-sign face paths."""
    require(cells > 0 and ray in RAYS, "Invalid leading-front route")
    hops, paths = (cells, 1) if ray == (1, -1) else (2*cells, comb(2*cells, cells))
    return hops, Fraction(paths, 9**(hops-1))


def paired_front(kernel, covariance):
    """Compare first changes after two booked stock exchanges per field update.

    At a newly reached face only the incoming shortest paths contribute. Each
    has the same sign and weight 9**(1-d) in the field and 9**(-d) in the
    two-contact ensemble. The source itself has initial electric circulation.
    """
    size = 21  # No wrap can connect a receiver through six field updates.
    owner, faces, edges = tangent(size)
    field = circulation_field(edges, faces.values(), faces[0, 0])
    words = dict.fromkeys(faces, Fraction(0))
    counts = {(0, 0): 1}
    visited = {(0, 0)}
    shells = []
    for d in range(1, 7):
        following = Counter()
        for (u, v), ways in counts.items():
            for (p, q), weight in kernel.items():
                following[(u+p) % size, (v+q) % size] += ways*weight
        counts = following
        magnetic_step(field, faces, words)
        reached_by_wave = {uv for uv, value in words.items() if value} - visited
        fresh = set(counts) - visited
        require(reached_by_wave == fresh and len(fresh) == 6*d, "Paired reader fronts disagree")
        for uv in fresh:
            require(words[uv] == 9*Fraction(counts[uv], 9**d), "Sharp wave contrast differs from mark path count")
        shells.append({"field_updates": d, "first_faces": len(fresh), "ensemble_booking_words": 9**d,
                       "range_of_shortest_path_counts": [min(counts[k] for k in fresh), max(counts[k] for k in fresh)]})
        visited.update(fresh)

    metric = covariance.inv()
    rng = np.random.default_rng(2026120388)
    trials = []
    for ray in RAYS:
        # Test each primitive displacement and the first distance for which its
        # magnetic front falls below the floor used by the local sharp reader.
        cutoff = next(n for n in range(1, 10) if leading_front(ray, n)[1] < FLOOR)
        for number in (1, cutoff):
            path = [owner(1, 0, 0)]  # Corner 2 is the A owner with a positive first-coordinate offset.
            for n in range(number):
                def translated(x, y, sub):
                    return owner(x + 1 + n*ray[0], y + n*ray[1], sub)
                path.extend(material_path(translated, ray)[1:])
            target = tuple(number * v % size for v in ray)
            face = faces[target]
            local_seam = (face[2], face[3])
            # The face across this outgoing rim is one dual step farther along both chosen rays.
            away = faces[(target[0]+1) % size, target[1]]
            require(path[-1] == local_seam[0] and local_seam[::-1] in sides(away),
                    "The field meter and stock reader do not share the selected station")
            first, expected = leading_front(ray, number)
            require(len(path)-1 == 2*first, "The material route does not attain the paired front")
            hands = [commission_hand(site, len(path)-1, j+1, .2+j/7, rng, subcontacts_per_interval=2)
                     for j, site in enumerate((path[0], path[-1]))]
            wave = circulation_field(edges, faces.values(), faces[0, 0])
            stocks = dict.fromkeys(path, VACANT)
            stocks[path[0]] = WEAK_UP
            trace = []
            for subcontact, (a, b) in enumerate(zip(path, path[1:]), 1):
                prior = wave.read(*local_seam)
                write = swap_term(stocks[a], stocks[b], wave.read(a, b))
                require(write.amplitude == 1 and write.prior_flux == write.flux, "Paired tag produced current")
                wave.apply_term(a, b, write)
                stocks[a], stocks[b] = write.left, write.right
                if subcontact % 2 == 0:
                    wave.step(STEP)
                value = (wave.read(*local_seam) - prior) / STEP
                if subcontact % 2 == 0:
                    require(value == wave._magnetic[face] - wave._magnetic[away], "Local rim fails the paired read")
                trace.append([str(value), stocks[path[-1]]])
            require(trace == [["0", VACANT]]*(2*first-1) + [[str(expected), WEAK_UP]],
                    "Observed field change and certainty-one stock arrival differ")
            # The penultimate subcontact is a distinct event, stamped half an interval before arrival.
            terminal = [read_hand(hand, len(path)-1) for hand in hands]
            prior_time = read_hand(hands[-1], len(path)-2)["reference_intervals"]
            require(all(h["reference_intervals"] == str(first) for h in terminal)
                    and Fraction(prior_time) == first-Fraction(1, 2), "Paired hand timing disagrees")
            vector = number * sp.Matrix(ray)
            speed_squared = vector.dot(metric*vector) / first**2
            trials.append({"ray": list(ray), "translations": number, "material_path": path,
                           "receiver_seam": local_seam, "by_subcontact": trace, "arrival_clocks": terminal,
                           "penultimate_receiver_time": prior_time, "distributed_mark_fraction_at_first": str(expected/9),
                           "squared_covariance_range_front_speed": str(speed_squared)})
    return {"field_updates_per_reference_interval": 1, "full_exchanges_per_reference_interval": 2,
            "field_update_after_subcontact": 2, "subcontact_window": 12, "first_change_shells": shells,
            "positive_magnetic_floor": str(FLOOR), "equivalent_distributed_mark_floor_at_first": str(FLOOR/9),
            "local_trials": trials}


def receiver_trials(size=SIZE):
    owner, faces, edges = tangent(size)
    origin = faces[0, 0]
    field = circulation_field(edges, faces.values(), origin)
    words = dict.fromkeys(faces, Fraction(0))
    magnetic_step(field, faces, words)
    def signed(k):
        return (k + size//2) % size - size//2

    impulse = {(signed(a), signed(b)): v for (a, b), v in words.items() if v}
    q = dispersion(impulse)
    # Check a second update, held out from the measured spatial operator.
    magnetic_step(field, faces, words)
    for (a, b), measured in words.items():
        r = signed(a), signed(b)
        predicted = 2*impulse.get(r, 0) + STEP / 3 * sum(
            v * impulse.get((signed(a-i), signed(b-j)), 0) for (i, j), v in impulse.items())
        require(measured == predicted, "Recovered curl operator fails the held magnetic reading")

    rng = np.random.default_rng(2026120385)
    results = []
    for k, ray in enumerate(RAYS):
        direction = sp.Matrix(ray)
        # k parallel to Q^{-1}r makes the group velocity parallel to the marked path displacement.
        covector = q.inv() * direction
        cell_rate = sp.Rational(STEP) / sp.sqrt((direction.T * covector)[0])
        path = material_path(owner, ray)
        receiver = tuple(i % size for i in ray)
        clocks = []
        for cadence in (1, 2):
            wave = circulation_field(edges, faces.values(), origin)
            source_clock = commission_hand(path[0], 8, 1, .2+k/7, rng)
            receive_clock = commission_hand(path[-1], 8, 2, .4+k/7, rng)
            native = marker_trial(wave, faces, path, receiver, cadence)
            front, contrast = leading_front(ray, 1)
            require(all(Fraction(e) == 0 for e, _ in native[:front-1]) and Fraction(native[front-1][0]) == contrast,
                    "Sharp front differs at the marked receiver")
            end = len(native)
            emit_hand = read_hand(source_clock, end)
            recv_hand = read_hand(receive_clock, end)
            require(emit_hand["reference_intervals"] == recv_hand["reference_intervals"] == str(end),
                    "Independently decoded local intervals disagree")
            clocks.append({"appointments_between_exchanges": cadence, "signed_magnetic_and_terminal_stock": native,
                           "source_hand": emit_hand, "receiver_hand": recv_hand,
                           "wave_group_to_marker_speed_squared": str(sp.simplify((cell_rate * end)**2))})
        horizon = next(m for m in range(1, 32) if leading_front(ray, m)[1] < FLOOR)
        results.append({"primitive_displacement": list(ray), "source_to_receiver_owner_path": path,
                        "long_wave_group_translation_per_update": str(cell_rate),
                        "relative_phase_covector": list(map(str, covector)), "trials": clocks,
                        "first_subthreshold_leading_front": {"threshold": str(FLOOR), "translations": horizon,
                            "free_update": leading_front(ray, horizon)[0], "contrast": str(leading_front(ray, horizon)[1])}})
    return {"period": size, "launch": list(origin),
            "signed_first_magnetic_impulse": [[*pos, str(v)] for pos, v in sorted(impulse.items())],
            "small_momentum_quadratic_form": q.tolist(), "all_momenta_group_bound": group_speed_bound(impulse, q),
            "directions": results}


def camera_star(kernel=None):
    """Check the same six-neighbor local transfer on all intact released face stars."""
    chart = aperture()
    coordinates = {p: tuple(map(int, row[:2])) for p, row in zip(
        chart.sites, screen_coordinates("l202", chart.sites), strict=True)}
    centers = [tuple(sum(coordinates[p][j] for p in f) for j in (0, 1)) for f in chart.faces]
    adjacent = defaultdict(list)
    for i, face in enumerate(chart.faces):
        for a, b in sides(face):
            adjacent[edge(a, b)].append((i, 1 if a < b else -1))
    arms = []
    faces = dict(enumerate(chart.faces))
    for i, face in faces.items():
        neighbors = {}
        for a, b in sides(face):
            orientation = 1 if a < b else -1
            for j, sign in adjacent[edge(a, b)]:
                if i != j:
                    neighbors[j] = -orientation * sign
        if len(neighbors) != 6:
            continue
        field = circulation_field(chart.edges, chart.faces, face)
        require(not any(field.divergence().values()), "Camera launch carries net charge")
        first = dict.fromkeys(faces, Fraction(0))
        magnetic_step(field, faces, first)
        require(first[i] == -6 and all(first[j] == neighbors.get(j, 0) for j in faces if i != j),
                "A released face star disagrees with the oriented impulse")
        if kernel is not None:
            for j in [i, *neighbors]:
                delta = tuple(Fraction(b-a, 18) for a, b in zip(centers[i], centers[j], strict=True))
                oriented = first[j] * neighbors.get(j, 1)
                require(oriented == kernel[delta] - 9 * (i == j), "The neutral kernel misses a camera reading")
        arms.append({"face_id": i, "source_face": list(face), "signed_neighbors": sorted(neighbors.items())})
    require(arms, "Released aperture contains no full face stars")
    # Repeat the simultaneous neutral-marker and field reading at actual camera stations.
    launch = arms[0]["face_id"]
    face = faces[launch]
    neighbor = arms[0]["signed_neighbors"][0][0]
    common = set(face) & set(faces[neighbor])
    require(len(common) == 2, "Full star lacks a shared receiver seam")
    receiver = min(common)
    k = face.index(receiver)
    path = [face[(k+j) % 6] for j in (-2, -1, 0)]
    rng = np.random.default_rng(2026120386)
    stations = [commission_hand(p, 3, j+1, .3+j/7, rng) for j, p in enumerate((path[0], path[-1]))]
    trace = marker_trial(circulation_field(chart.edges, chart.faces, face), faces, path, neighbor, 1)
    hands = [read_hand(hand, len(trace)) for hand in stations]
    require(all(h["reference_intervals"] == str(len(trace)) for h in hands), "Camera hands disagree")
    return {"aperture_sha256": APERTURE_SHA256,
            "manifest_sha256": json.loads((CAMERA_DIR / "phase-aperture.json").read_bytes())["manifest_sha256"],
            "full_stars": arms, "timed_pair": {"source_face": launch, "receiver_face": neighbor,
            "owner_path": path, "magnetic_and_terminal_stock": trace, "endpoint_clocks": hands}}


def release_race():
    """Compare local wave and stock arrivals on the Level 202 rank-49 release replicas."""
    chart = aperture()
    home, donor = 1557806150, 1557806151
    require(chart.gateways[home, donor] == (49, 24, 18, -3), "Different charged herald")
    ring, = [f for f in chart.faces if (home, donor) in sides(f) or (donor, home) in sides(f)]
    index = ring.index(home)
    circuit = ring[index:] + ring[:index]
    ports = {p: [(None, q) for q in ns] for p, ns in chart.neighbors.items()}
    refs, initial = charge_reference(ports, donor, circuit)
    (launched, stocks), (parked, reference) = [
        prepare(chart.edges, chart.faces, initial, refs, donor, home, route) for route in (circuit, ())]
    require(stocks == reference and launched.divergence() == parked.divergence()
            == {p: CHARGE_THIRDS[v] for p, v in stocks.items()}, "Different charge release")

    # The binary message is a neutral vacancy against the local weak-up background,
    # written on fresh release copies. A transported vacancy and a weak-up both have charge zero.
    # Fix all private readers and shortest neutral routes before the first field update.
    unavailable = set(refs) | {home}
    sender = min(set(circuit) - unavailable)
    paths = {sender: [sender]}
    queue = deque(paths)
    while queue:
        p = queue.popleft()
        if len(paths[p]) == 9:
            continue
        for q in sorted(chart.neighbors[p] - unavailable - paths.keys()):
            paths[q] = paths[p] + [q]
            queue.append(q)
    incidence = Counter(edge(a, b) for f in chart.faces for a, b in sides(f))
    receivers = {}
    for i, face in enumerate(chart.faces):
        if set(face).isdisjoint(circuit):
            eligible = [(edge(a, b), a, b) for a, b in sides(face) if incidence[edge(a, b)] == 1 and a in paths]
            if eligible:
                _, a, b = min(eligible)
                receivers[i] = a, b
    stocks_by_route = {i: {**stocks, sender: VACANT} for i in receivers}
    rng = np.random.default_rng(2026120387)
    station_hands = {a: commission_hand(a, 16, 2, .4+(a % 7)/8, rng)
                     for a in sorted({s[0] for s in receivers.values()})}
    wave, marker = ({i: [] for i in receivers} for _ in range(2))
    for tick in range(1, 17):
        before = {i: launched.read(*s) - parked.read(*s) for i, s in receivers.items()}
        for i, (a, _) in receivers.items():
            path, words = paths[a], stocks_by_route[i]
            if tick < len(path):
                p, q = path[tick-1:tick+1]
                require((words[p], words[q]) == (VACANT, WEAK_UP), "Message takes an occupied route")
                for field in (launched, parked):
                    term = swap_term(words[p], words[q], field.read(p, q))
                    require(term.amplitude == 1 and term.flux == term.prior_flux, "Message produces a source")
                    field.apply_term(p, q, term)
                words[p], words[q] = term.left, term.right
            marker[i].append(words[a])
        # All message routes have the same electric inputs after their current-free bookings.
        for field in (launched, parked):
            field.step(STEP)
        for i, s in receivers.items():
            contrast = (launched.read(*s) - parked.read(*s) - before[i]) / STEP
            require(contrast == launched._magnetic[chart.faces[i]] - parked._magnetic[chart.faces[i]],
                    "The private signed seam differs from the native magnetic contrast")
            wave[i].append(contrast)

    floors = (Fraction(0), FLOOR, Fraction(1, 9), Fraction(1))
    counts = {str(f): Counter() for f in floors}
    records = []
    for i, s in receivers.items():
        path = paths[s[0]]
        tag = marker[i].index(VACANT) + 1
        require(tag == len(path)-1 and marker[i] == [WEAK_UP]*(tag-1) + [VACANT]*(17-tag),
                "Local stock does not date the booked marker arrival")
        arrivals = []
        for f in floors:
            first = next((t for t, v in enumerate(wave[i], 1) if v and abs(v) >= f), None)
            arrivals.append(first)
            order = ("quiet" if first is None else "wave_first" if first < tag
                     else "marker_first" if tag < first else "tied")
            counts[str(f)][order] += 1
        # Read both the wave and marker alarm with an independently prepared local hand.
        alarms = {str(t): read_hand(station_hands[s[0]], t) for t in sorted({tag, *[t for t in arrivals if t]})}
        ages = {t: hand["reference_intervals"] for t, hand in alarms.items()}
        require(all(k == v for k, v in ages.items()), "Local hand disagrees on the signal arrivals")
        records.append({"face": i, "oriented_private_seam": s, "marker_route": path, "marker_arrival": tag,
                        "wave_arrivals": arrivals, "decoded_hand_intervals": ages})
        if i == min(receivers):
            records[-1]["example_alarm_clicks"] = alarms
    return {"birth": [home, donor], "wave_launch_ring": circuit, "sender": sender, "compensators": refs,
            "marker_route_limit": 8, "field_window": 16, "absolute_wave_floors": list(map(str, floors)),
            "order_counts": counts, "receivers": records}


def result():
    kernel, covariance, enrollments = neutral_range()
    tangent_record = receiver_trials()
    transfer = range_transfer(kernel, covariance, tangent_record)
    tangent_record["small_momentum_quadratic_form"] = [
        list(map(int, row)) for row in tangent_record["small_momentum_quadratic_form"]]
    return {"field_step": str(STEP), "hand_shots_per_quadrature": SHOTS,
            "scope": "At release the wave occupies a six-seam loop and the neutral mark is local to one station. "
                     "Each appointment advances the field once with a calibrated local-hand exposure. "
                     "Tangent group velocities concern long-wavelength free modes on the periodic comparison. "
                     "The released camera supplies newly prepared finite trials on its authenticated wiring.",
            "neutral_range": {"owner_bookings": enrollments, **transfer, "finite_camera": finite_range_transfer()},
            "paired_first_changes": paired_front(kernel, covariance),
            "tangent": tangent_record,
            "level_202": camera_star(kernel), "rank_49_race": release_race()}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    record = result()
    if args.verify:
        require(matches(OUT, record), "Different co-timed marker and wave records")
        print("Verified the measured curl, local hand comparisons and directional speed witnesses.")
    else:
        print(json.dumps(record, indent=2))
