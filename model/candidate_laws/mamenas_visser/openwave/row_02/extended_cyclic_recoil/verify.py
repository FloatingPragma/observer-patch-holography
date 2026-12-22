"""Recount two cross-cell cyclic specimens against the held staggered bench."""

from ast import Assign, Name, literal_eval, parse
import gzip
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from itertools import pairwise
import json
from math import pi
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROW = HERE.parent
CELLS = 10
PERIOD_BOOKINGS = 40
BUCKETS = ("Z", "X01", "Y01", "X02", "Y02", "X12", "Y12")
ARMS = {(m, sign) for m in (1, 2) for sign in (-1, 1)}


def read_module(name, path):
    spec = spec_from_file_location(name, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


optical = read_module("cyclic_optical_counts", ROW / "cyclic_optical_recoil/verify.py")
native = read_module("parallel_native_counts", ROW / "parallel_native_band/verify.py")


def sha(raw):
    return sha256(raw).hexdigest()


def extract(path):
    raw = gzip.decompress(path.read_bytes())
    return raw, json.loads(raw)


def addresses(cycle):
    return list(map(tuple, cycle))


def links_between(cycle):
    return list(pairwise((*cycle, cycle[0])))


def native_internal_edges():
    carrier = HERE.parents[4] / "executable_model/carrier.py"
    tree = parse(carrier.read_text())
    for assignment in tree.body:
        if isinstance(assignment, Assign) and any(
            isinstance(target, Name) and target.id == "CELL_SEAMS"
            for target in assignment.targets
        ):
            edges = set(literal_eval(assignment.value))
            assert len(edges) == 30
            return edges
    raise ValueError("No literal internal seam list")


def verify_topology(fixture, current, seams):
    path = addresses(fixture["cycle"])
    assert path == addresses(current["cycle"]) and len(set(path)) == len(path) == 20
    owners = {row["cell"]: row for row in fixture["owners"]}
    assert len(owners) == 6 and set(owners) == {owner for owner, _ in path}
    assert path[:2] == [(fixture["peer_cell"], p) for p in fixture["exit_ports"]]
    for booked in owners.values():
        word = int.from_bytes(
            bytes.fromhex(booked["cell_bytes_hex"]["internal"])[:2], "little"
        )
        assert booked["archived_word"] == [(word >> p) & 1 for p in range(12)]
    before_word = []
    for owner, port in path:
        booked = owners[owner]
        before_word.append(booked["archived_word"][port])
    assert before_word == fixture["archived_word"] and before_word[:2] == [0, 0]
    gateways = 0
    for (a, b), link in zip(links_between(path), fixture["links"], strict=True):
        c, p = a
        d, q = b
        assert addresses(link["ports"]) == [a, b]
        if c == d:
            seam = tuple(sorted((p, q)))
            assert link["kind"] == "internal" and tuple(link["labels"]) == seam
            assert seam in seams
            continue
        gateways += 1
        assert link["kind"] == "gateway"
        assert link["labels"] == ([p, q] if c < d else [q, p])
        for station, other, index in ((a, b, 0), (b, a, 1)):
            here_owner, here_port = station
            there_owner, there_port = other
            here = owners[here_owner]
            slot, back = link["gate_slots"][index], link["gate_slots"][1 - index]
            assert here["peers"][slot] == {
                "port": here_port,
                "peer_cell": there_owner,
                "peer_port": there_port,
                "peer_slot": back,
            }
            value = bytes.fromhex(here["cell_bytes_hex"]["gates"])[slot]
            assert value == link["gate_bytes"][index] == (there_port << 4) | here_port
        for stage in ("external", "external2"):
            sid, tid = link["gate_slots"]
            r = bytes.fromhex(owners[c]["cell_bytes_hex"][stage])[sid]
            s = bytes.fromhex(owners[d]["cell_bytes_hex"][stage])[tid]
            assert r & 15 == s & 15
    assert gateways == 6
    return {"gateway_contacts": gateways, "archived_marked_stops": sum(before_word)}


def quarter_ruler(ruler, old_ruler):
    steps = ruler["steps"]
    assert steps == 4 * optical.LENGTH
    rows = ruler["records"]
    indexed = {(r["direction"], r["elapsed"]): r for r in rows}
    assert len(rows) == len(indexed)
    assert set(indexed) == {
        (direction, elapsed)
        for direction in (-1, 1)
        for elapsed in (1, 2, 4, 28, 76, steps)
    }
    for row in rows:
        origin, elapsed = row["launch"], row["elapsed"]
        assert type(elapsed) is int and 0 < elapsed <= steps
        assert 0 <= origin < steps
        assert (origin + row["direction"] * elapsed) % steps == row["receive"]
        assert row["counts"] == optical.SHOTS
    common = 0
    for row in old_ruler["records"]:
        matched = indexed.get((row["direction"], 4 * row["elapsed"]))
        if matched is None:
            continue
        assert matched["launch"] == 4 * row["launch"]
        assert matched["receive"] == 4 * row["receive"]
        assert matched["counts"] == row["counts"]
        common += 1
    assert common >= 2
    return len(rows), common


def fixture_times(records, path):
    assert set(records) == {"held", "extended"}
    expected_ports = {tuple(path[:2]), tuple(reversed(path[:2]))}
    observed = {}
    for label, elapsed in (("held", 2), ("extended", 1)):
        rows = records[label]
        assert len(rows) == 2
        assert {tuple(addresses(row["ports"])) for row in rows} == expected_ports
        markers = {path[0]: 0, path[1]: elapsed}
        for row in rows:
            assert (
                row["elapsed_microticks"] == elapsed and row["counts"] == optical.SHOTS
            )
            start, end = row["launch_marker"], row["receive_marker"]
            assert [start, end] == [markers[port] for port in addresses(row["ports"])]
            difference = (end - start) % (4 * optical.LENGTH)
            assert difference in (elapsed, 4 * optical.LENGTH - elapsed)
        observed[label] = elapsed
    return observed


def half_rod_phase(rows, path):
    required = {(m, edge) for m in (1, 2) for edge in links_between(path[::2])}
    seen = {}
    max_deviation = 0.0
    for row in rows:
        pair = tuple(addresses(row["edge"]))
        m = row["magnitude"]
        assert (m, pair) in required
        assert (m, pair) not in seen
        observed, error = optical.amplitude(row["quadratures"], optical.SHOTS)
        target = 2 * pi * m / CELLS
        optical.contains(optical.interval(observed, error), target)
        max_deviation = max(max_deviation, abs(observed - target) + error)
        seen[m, pair] = True
    assert set(seen) == required
    return max_deviation


def keyed_links(rows, path):
    if rows and isinstance(rows[0], list):
        rows = [record for bank in rows for record in bank]
    expected = {
        (ports, cut)
        for edge in links_between(path)
        for ports in (edge, tuple(reversed(edge)))
        for cut in (False, True)
    }
    assert len(rows) == len(expected)
    assert {(tuple(addresses(row["ports"])), row["cut"]) for row in rows} == expected
    return sum(native.check_rod(row) for row in rows)


def physical_destination(path, rail, half_steps):
    index = (rail + 2 * (1 - 2 * rail) * half_steps) % (2 * CELLS)
    return path[index]


def completion_rate(steps):
    return (1 - 2.0**-optical.CAP) ** (2 * CELLS * steps)


def charged_pulses(rows, path):
    assert len(rows) == 4
    assert {(r["rail"], r["half_steps"]) for r in rows} == {
        (r, n) for r in (0, 1) for n in (1, 2)
    }
    ports = []
    for row in rows:
        rail, steps = row["rail"], row["half_steps"]
        assert row["elapsed_microticks"] == 2 * steps
        target = physical_destination(path, rail, steps)
        counts = row["counts"]
        assert optical.checked_sum(counts, 21) == optical.SHOTS
        completed = optical.SHOTS - counts[0]
        assert completed > 0 and counts[1 + path.index(target)] == completed
        optical.contains(
            optical.interval(
                completed / optical.SHOTS, optical.coverage(optical.SHOTS)
            ),
            completion_rate(steps),
        )
        ports.append((rail, steps, target))
    return ports


def per_column(rows, history, steps):
    assert len(rows) == len(history)
    for row, event in zip(rows, history, strict=True):
        optical.checked_sum(row, 5)
        if event[-1] == "arrival":
            assert row[0] == 0
        else:
            assert not any(row[1:])
    totals = tuple(map(sum, zip(*rows, strict=True)))
    assert sum(totals) == optical.SHOTS
    present = optical.SHOTS - totals[0]
    complete = present - totals[1]
    assert complete > 0
    if not steps:
        assert totals[1] == 0
    optical.contains(
        optical.interval(complete / present, optical.coverage(present)),
        completion_rate(steps),
    )
    return totals


def orbital_observables(cells):
    observed = {}
    for name in BUCKETS:
        plus, minus, other = cells[name][2:]
        n = plus + minus + other
        if name == "Z":
            for rung, cell in enumerate((plus, minus, other)):
                observed[f"Z{rung}"] = optical.interval(cell / n, optical.coverage(n))
        else:
            observed[name] = optical.interval(
                (plus - minus) / n, optical.coverage(n, 2)
            )
    return observed


def tomography(readouts, history, steps):
    assert set(readouts) == set(BUCKETS)
    cells = {name: per_column(readouts[name], history, steps) for name in BUCKETS}
    conditional = {
        i: orbital_observables({name: readouts[name][i] for name in BUCKETS})
        for i, event in enumerate(history)
        if event[-1] == "arrival"
    }
    return orbital_observables(cells), conditional


def orbital_difference(baseline, current):
    for key, value in baseline.items():
        optical.intersects(current[key], value)
    differences = [
        optical.difference(current[k], value) for k, value in baseline.items()
    ]
    return max(abs(edge) for bounds in differences for edge in bounds)


def check_source(reads, history, cycle):
    assert set(reads) == {"baseline", "left", "right"}
    baseline, baseline_h = tomography(reads["baseline"], history, 0)
    report = {}
    budget = 0
    for rail, direction in enumerate(("left", "right")):
        row = reads[direction]
        steps = row["half_steps"]
        assert type(steps) is int and 1 <= steps < CELLS
        target = physical_destination(cycle, rail, steps)
        assert tuple(row["destination"]) == target and target[0] != cycle[rail][0]
        assert all(
            physical_destination(cycle, rail, n)[0] == cycle[rail][0]
            for n in range(1, steps)
        )
        current, current_h = tomography(row["reads"], history, steps)
        assert set(current_h) == set(baseline_h)
        report[direction] = {
            "port": target,
            "half_steps": steps,
            "max_orbital_receiver_difference": orbital_difference(baseline, current),
            "max_per_history_orbital_difference": max(
                orbital_difference(baseline_h[i], current_h[i]) for i in baseline_h
            ),
        }
        budget += 20 * (1 + len(baseline_h))
    return report, budget


def optical_sum(reading):
    incoming, outgoing, material = reading["windings"]
    assert incoming - outgoing == optical.K * material
    return incoming - outgoing


def spectral_comparison(current, previous):
    assert optical_sum(current) == optical_sum(previous)
    results = {
        name: optical.difference(current[key], previous[key])
        for name, key in (
            ("free_moving_difference", "moving"),
            ("standing_difference", "standing"),
            ("material_gain_difference", "material_energy"),
            ("physical_cyclic_phase_difference", "material_phase"),
        )
    }
    for other in results.values():
        optical.contains(other, 0.0)
    for name, view in (("extended", current), ("held", previous)):
        results[name] = view
    loss = [
        optical.add(view["optical_energy"], (-view["detuning"], view["detuning"]))
        for view in (current, previous)
    ]
    results["optical_loss_difference"] = optical.difference(*loss)
    optical.contains(results["optical_loss_difference"], 0.0)
    optical.intersects(current["finite_rest"], previous["finite_rest"])
    return results


def read_launch(launch, held, prior, path, history):
    new_arms = {(a["magnitude"], a["orientation"]): a for a in launch["extended"]}
    old_arms = {(a["magnitude"], a["orientation"]): a for a in held["fine"]}
    assert (
        len(launch["extended"]) == len(held["fine"]) == 4
        and set(new_arms) == set(old_arms) == ARMS
    )
    full = optical.clock(launch["full_probe"])
    half = optical.clock(launch["half_probe"])
    assert full[0] > 0 and half[0] > 0
    ratio = (half[0] / full[1], half[1] / full[0])
    optical.contains(ratio, 0.5)
    half_standing = optical.clock(launch["half_standing"])
    standing = (2 * half_standing[0], 2 * half_standing[1])
    previous_half = optical.clock(held["half_standing"])
    optical.intersects(half_standing, previous_half)
    results, budget = {}, 32
    for key in sorted(ARMS):
        r, cost = optical.recoil_inference(
            new_arms[key],
            history,
            False,
            subdivisions=2,
            cells=CELLS,
            period_bookings=PERIOD_BOOKINGS,
        )
        s, cost2 = optical.recoil_inference(
            old_arms[key], prior["history"], False, subdivisions=2
        )
        results[key] = spectral_comparison(r, s)
        budget += cost + cost2
    for view in results.values():
        for role in ("held", "extended"):
            optical.intersects(standing, view[role]["standing"])
    m0, _ = optical.material_wavelength(launch["alias"]["held"])
    m1, _ = optical.material_wavelength(launch["alias"]["extended"], CELLS)
    assert (m0, m1) == (-2, 3)
    source, count = check_source(launch["source_reads"], history, path)
    return {
        "ratio": ratio,
        "standing": standing,
        "source": source,
        "results": results,
    }, budget + count


def read_inputs():
    raw, data = extract(HERE / "records.json.gz")
    del raw
    actual = tuple(
        data[key] for key in ("K", "length", "cap", "shots", "clock_shots", "family")
    )
    expected = (
        optical.K,
        optical.LENGTH,
        optical.CAP,
        optical.SHOTS,
        optical.CLOCK_SHOTS,
        optical.FAMILY,
    )
    assert actual == expected
    assert tuple(map(tuple, data["stages"])) == optical.STAGES
    assert data["seeds"] == [226909, 226921]
    assert data["design_sha256"] == sha((HERE / "DESIGN.md").read_bytes())
    routes_raw, fixture = extract(HERE / "routes.json.gz")
    prior_raw, prior = extract(ROW / "cyclic_recoil_refinement/records.json.gz")
    assert data["route_sha256"] == sha(routes_raw) and data["prior_sha256"] == sha(
        prior_raw
    )
    for key in (
        "formation_excerpt_sha256",
        "gateway_sources_sha256",
        "earlier_exit_sha256",
    ):
        assert data[key] == prior[key]
    rows = fixture if isinstance(fixture, list) else fixture["routes"]
    registry = (
        HERE.parents[4] / "experiments/mamenas_visser_formation/manifest.json"
    ).read_bytes()
    files = json.loads(registry)["files"]
    for row in rows:
        assert row["archive_manifest_sha256"] == sha(registry)
        assert row["protocol_sha256"] == files["protocol.json"]["sha256"]
        for key in ("formation_excerpt_sha256", "gateway_sources_sha256"):
            assert row[key] == data[key]
        assert all(
            files[path]["sha256"] == digest
            for path, digest in row["archive_file_sha256"].items()
        )
    routes = {tuple(row["source"]): row for row in rows}
    earlier = {tuple(row["source"]): row for row in prior["donors"]}
    assert len(data["donors"]) == len(routes) == len(earlier) == 2
    assert (
        {tuple(row["source"]) for row in data["donors"]} == set(routes) == set(earlier)
    )
    return data, routes, earlier


def summary(rows):
    keys = (
        "free_moving_difference",
        "standing_difference",
        "material_gain_difference",
        "physical_cyclic_phase_difference",
        "optical_loss_difference",
    )
    out = {key: optical.span(row[key] for row in rows) for key in keys}
    out["max_extended_detuning"] = max(row["extended"]["detuning"] for row in rows)
    out["min_extended_exposed"] = min(
        row["extended"]["minimum_complete"] for row in rows
    )
    out["held_windings"] = sorted({row["held"]["windings"] for row in rows})
    out["extended_windings"] = sorted({row["extended"]["windings"] for row in rows})
    return out


def read():
    data, routes, earlier = read_inputs()
    seams = native_internal_edges()
    budget, donors = 0, []
    for donor in data["donors"]:
        tag = tuple(donor["source"])
        fixture, prior = routes[tag], earlier[tag]
        topology = verify_topology(fixture, donor, seams)
        assert donor["history"] == prior["history"]
        assert donor["cycle"][:2] == [
            [fixture["peer_cell"], n] for n in prior["cycle"][:2]
        ]
        path = addresses(donor["cycle"])
        assert len(donor["stations"]) == len(prior["stations"]) == 2
        stats = []
        stops = None
        distances = None
        keyed = optical_starts = matching_markers = 0
        max_rod_phase = 0.0
        for station, past in zip(donor["stations"], prior["stations"], strict=True):
            optical_starts += optical.ruler(station["ruler"])
            ruler_reads, matched = quarter_ruler(
                station["quarter_ruler"], station["ruler"]
            )
            optical_starts += ruler_reads * optical.SHOTS
            matching_markers += matched
            times = fixture_times(station["fixtures"], path)
            assert distances is None or distances == times
            distances = times
            max_rod_phase = max(
                max_rod_phase, half_rod_phase(station["phase_links"], path)
            )
            keyed += keyed_links(station["keyed"], path)
            pulses = charged_pulses(station["pulses"], path)
            assert stops is None or stops == pulses
            stops = pulses
            budget += len(station["phase_links"]) * 2 + 100
            assert len(station["launches"]) == len(past["launches"]) == 2
            for launch, held in zip(station["launches"], past["launches"], strict=True):
                values, cost = read_launch(launch, held, prior, path, donor["history"])
                stats.append(values)
                budget += cost
        all_rows = [value for row in stats for value in row["results"].values()]
        rest = optical.common(
            [row["standing"] for row in stats]
            + [
                row[bench]["standing"]
                for row in all_rows
                for bench in ("held", "extended")
            ]
        )
        optical_rest = {
            bench: optical.common(row[bench]["finite_rest"] for row in all_rows)
            for bench in ("held", "extended")
        }
        donors.append(
            {
                "source": donor["source"],
                **topology,
                "same_address_fixture_microticks": distances,
                "optical_ruler_starts": optical_starts,
                "ruler_common_marker_comparisons": matching_markers,
                "named_native_seam_keyed_returns": keyed,
                "named_port_pulses": stops,
                "max_adjacent_phase_deviation_upper": max_rod_phase,
                "half_full_probe_ratio": optical.span(row["ratio"] for row in stats),
                "common_standing": rest,
                "optical_finite_rest": optical_rest,
                "joint_rest": optical.common((rest, *optical_rest.values())),
                "source_tomography": {
                    side: {
                        **{
                            k: v
                            for k, v in stats[0]["source"][side].items()
                            if not k.startswith("max_")
                        },
                        "max_orbital_receiver_difference": max(
                            row["source"][side]["max_orbital_receiver_difference"]
                            for row in stats
                        ),
                        "max_per_history_orbital_difference": max(
                            row["source"][side]["max_per_history_orbital_difference"]
                            for row in stats
                        ),
                    }
                    for side in ("left", "right")
                },
                "transfers": {
                    m: summary(
                        [
                            value
                            for row in stats
                            for (n, _), value in row["results"].items()
                            if n == m
                        ]
                    )
                    for m in (1, 2)
                },
                "material_alias": {"held": -2, "extended": 3},
            }
        )
    assert budget <= optical.FAMILY
    return {"donors": donors, "checked_scalar_budget": budget, "family": optical.FAMILY}


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
