"""Deliver an unfiltered Level 202 point birth and compare the two chamber energies."""

from collections import deque
from fractions import Fraction as F
from itertools import pairwise
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.executable_model.carrier import CELL_SEAMS, automorphisms
from model.experiments.joined_seam.replay import KAPPA, VACANT, WEAK_DOWN, WEAK_UP
from ....electric import CHARGE_THIRDS, ElectricField, swap_term
from ...row_09.field_source_threshold import closed_loop, optics
from .orbital_charge_phase import source_records
from .staged_echo import CAMERAS, CLOCK, PARTNER, RECEIVER, SOURCE, form, graph_for
from .tag_phase import chamber


FACE = [SOURCE, RECEIVER, 1597150009, 1597150014, 1597150002, 1597149957]
SHOTS = 1 << 20
SEED = 2026120376


def verify_delivery_face(archive, run, rows, edges=None):
    """Compare each directed camera contact and each endpoint with indexed native rows."""
    directory = Path(archive)
    files = json.loads((directory / run / "manifest.json").read_bytes())["files"]
    verified = json.loads((directory.parent / "verification.json").read_bytes())["files"]
    selected = closed_loop(FACE) if edges is None else edges
    contacts = sorted({link for a, b in selected for link in ((a, b), (b, a))})
    for name, dtype, width in (("keys.u64", "<u8", 1), ("core-mask.u8", "u1", 1),
                               ("ports.u8", "u1", 3), ("neighbors.u32", "<u4", 3),
                               ("reverse.u8", "u1", 3), ("electric.i8", "i1", 8), ("rows.u8", "u1", 48)):
        key = f"{run}/material/{name}"
        receipt = files[key]
        assert verified[key] == {label: receipt[label] for label in ("bytes", "sha256")}
        path = directory / key
        assert path.stat().st_size == receipt["bytes"]
        raw = np.memmap(path, mode="r", dtype=dtype).reshape(-1, width)
        for a, b in contacts:
            row = rows[a]
            native = raw[row[2]]
            slot = row[4].index(b)
            if name == "neighbors.u32":
                assert native[slot] == rows[b][2]
            elif name == "reverse.u8":
                assert native[slot] == row[5][slot] == rows[b][4].index(a)
            elif name == "ports.u8":
                assert native.tolist() == row[3]
            elif name == "electric.i8":
                assert native.tolist() == row[8]
            elif name == "rows.u8":
                assert native[7] & (1 << slot)
                assert native[4 + slot] == row[6][slot]
                depth = int.from_bytes(native[8 + 2*slot:10 + 2*slot].tobytes(), "little")
                assert depth == row[7][slot] > 0
            else:
                assert native[0] == (a if name == "keys.u64" else 1)


def access(port, gateway):
    """Local shortest access path with ties resolved in port order."""
    paths = deque([[port]])
    visited = {port}
    while paths:
        path = paths.popleft()
        if path[-1] == gateway:
            return list(pairwise(path))
        for a, b in CELL_SEAMS:
            if path[-1] not in (a, b):
                continue
            peer = b if path[-1] == a else a
            if peer not in visited:
                visited.add(peer)
                paths.append([*path, peer])
    raise ValueError("Unreachable chamber mouth")


def transfer_word(birth_port, source_gateway, receiver_gateway):
    # Exchange each pair of orbitals by conjugating the physical gateway
    # transposition by a path inside each chamber. Restore both access paths.
    port_map = min(a for a in automorphisms(CELL_SEAMS) if a[birth_port] == receiver_gateway)
    word = []
    for port, destination in enumerate(port_map):
        local = access(port, source_gateway)
        remote = [(a + 12, b + 12) for a, b in access(destination, receiver_gateway)]
        entry = local + remote
        word.extend([*entry, (source_gateway, 12 + receiver_gateway), *reversed(entry)])
    return port_map, word


def verify_orbitals(word, port_map):
    # The same isolated-pair operator acts on any occupied code label.
    # It is identity on unaddressed orbitals and on the external held partner.
    swap_generator = np.array([[KAPPA + .5, -.5], [-.5, KAPPA + .5]])
    isolated_swap = expm(-1j * pi * swap_generator)
    np.testing.assert_allclose(isolated_swap, [[0, 1], [1, 0]], atol=2e-14)
    np.testing.assert_allclose(isolated_swap.conj().T @ swap_generator @ isolated_swap,
                               swap_generator, atol=2e-13)
    transport = np.eye(24, dtype=complex)
    for a, b in word:
        transport[[a, b]] = isolated_swap @ transport[[a, b]]
    expected = np.zeros((24, 24))
    for p, target in enumerate(port_map):
        expected[12 + target, p] = expected[p, 12 + target] = 1
    np.testing.assert_allclose(transport, expected, atol=3e-13)
    np.testing.assert_allclose(transport.conj().T @ transport, np.eye(24), atol=5e-13)
    H = chamber(CELL_SEAMS)
    T = transport[12:, :12]
    np.testing.assert_allclose(T.conj().T @ H @ T, H, atol=2e-11)


def field_panel(circulation, coin, word, port, target, *, audit_all_cuts=False):
    """Follow the sharp tagged orbital through every booked gate and its inverse."""
    edges, initial, born = form(coin)
    loop = closed_loop(FACE)
    edges = sorted({tuple(sorted(e)) for e in [*edges, *loop]})
    initial_field = ElectricField(edges, initial)
    signs = {tuple(sorted((a, b))): (1 if a < b else -1) for a, b in loop}
    seed = {e: initial_field.read(*e) + signs.get(e, 0) * circulation for e in edges}
    field = ElectricField(edges, seed, faces=[FACE])
    position = port
    stops = [port]
    currents = []

    def cuts():
        if audit_all_cuts:
            stocks = {**born, SOURCE: WEAK_DOWN if position < 12 else VACANT,
                      RECEIVER: VACANT if position < 12 else WEAK_DOWN}
            for owner in set(born) | set(FACE):
                assert field.enclosed([owner]) == CHARGE_THIRDS[stocks.get(owner, VACANT)]
            assert stocks[PARTNER] == WEAK_UP
        return (field.enclosed([SOURCE]), field.enclosed([RECEIVER]))

    def take(a, b):
        nonlocal position
        left = WEAK_DOWN if position == a else VACANT
        right = WEAK_DOWN if position == b else VACANT
        if a < 12 <= b:
            prior = field.read(SOURCE, RECEIVER)
            term = swap_term(left, right, prior)
            field.apply_term(SOURCE, RECEIVER, term)
            change = term.flux - prior
            if change:
                currents.append(str(change))
            assert field.read(RECEIVER, SOURCE) == -term.flux
        if position in (a, b):
            position = b if position == a else a
            stops.append(position)
        cuts()

    initial_word = [field.read(*e) for e in edges]
    assert cuts() == (-3, 0)
    energy_before = optics(field, edges, FACE, F(0))
    outward_before = field.read(SOURCE, RECEIVER)
    for a, b in word:
        take(a, b)
    assert position == 12 + target and cuts() == (0, -3)
    assert currents == ["3"]
    energy_after = optics(field, edges, FACE, F(0))
    outward_after = field.read(SOURCE, RECEIVER)
    assert energy_after - energy_before == circulation / 3 + F(1, 2)
    forward_stops = stops[:]
    for a, b in reversed(word):
        take(a, b)
    assert position == port and cuts() == (-3, 0)
    assert [field.read(*e) for e in edges] == initial_word and currents == ["3", "-3"]
    return {"circulation_thirds": str(circulation),
            "outward_link_thirds_before_after": list(map(str, [outward_before, outward_after])),
            "field_energy_before_after": list(map(str, [energy_before, energy_after])),
            "field_change": str(energy_after-energy_before), "formation_coin": coin,
            "charge_current_forward_inverse_thirds": currents,
            "visited_orbitals_forward": forward_stops}


def chamber_meter(rng, point, contacts):
    # The occupied point and the vacancy are read on independently prepared
    # replicas of an aperture. A blank has zero probability on both effects.
    rows = []
    for a, b in contacts:
        incident = point in (a, b)
        contrast = int(rng.binomial(SHOTS, int(incident)))
        odd = int(rng.binomial(SHOTS, .5 if incident else 0))
        rows.append([a, b, contrast, odd])
    energy = sum(KAPPA * contrast + odd for _, _, contrast, odd in rows) / SHOTS
    return {"port": point, "seam_contrast_odd_counts": rows, "estimated_chamber_energy": energy}


def delivery_study(archive=None):
    source = source_records(archive)
    rows, graph = graph_for(CAMERAS, "face")
    assert all(b in graph[a] and a in graph[b] for a, b in closed_loop(FACE))
    if archive is not None:
        matter_edges, _, _ = form(0)
        verify_delivery_face(archive, source["run"], rows, [*matter_edges, *closed_loop(FACE), *closed_loop(CLOCK)])
    srow, rrow = rows[SOURCE], rows[RECEIVER]
    sg, rg = srow[4].index(RECEIVER), rrow[4].index(SOURCE)
    assert (srow[6][sg], rrow[6][rg], srow[7][sg], rrow[7][rg]) == (1, 4, 2, 2)
    source_gateway, receiver_gateway = srow[3][sg], rrow[3][rg]
    birth = source["formation_mouths"][0]
    assert (birth, source_gateway, receiver_gateway) == (10, 1, 2)
    assert (srow[8][6], rrow[8][6]) == (-3, 0)
    port_map, word = transfer_word(birth, source_gateway, receiver_gateway)
    verify_orbitals(word, port_map)
    # The flux dressing must finish identical for every orbital column, or
    # unread field words would distinguish components of the received wave.
    for port, target in enumerate(port_map):
        panel = field_panel(F(-3, 2), 0, word, port, target)
        assert panel["field_change"] == "0"
    panels = [field_panel(F(seed), coin, word, birth, receiver_gateway, audit_all_cuts=True)
              for coin in (0, 1) for seed in (-3, F(-3, 2), 0)]
    rng = np.random.default_rng(SEED)
    matching = tuple((i, i + 1) for i in range(0, 12, 2))
    assert set(matching) <= set(CELL_SEAMS)
    readings = {name: chamber_meter(rng, p, contacts) for name, p, contacts in (
        ("source_occupied", birth, CELL_SEAMS), ("source_vacant", None, CELL_SEAMS),
        ("receiver_vacant", None, CELL_SEAMS), ("receiver_occupied", receiver_gateway, CELL_SEAMS),
        ("matching_vacant", None, matching), ("matching_occupied", receiver_gateway, matching))}
    # Each occupied-minus-vacant comparison uses two sets of 30 independent
    # contrast and parity banks or six pairs of banks. Allow all three excess
    # estimates simultaneously before subtracting the two applicable meters.
    halfwidth = {site: sqrt(n * (KAPPA**2 + 1) * log(6/.01) / SHOTS)
                 for site, n in (("source", 30), ("receiver", 30), ("matching", 6))}
    differences = {site: readings[f"{site}_occupied"]["estimated_chamber_energy"]
                   - readings[f"{site}_vacant"]["estimated_chamber_energy"]
                   for site in ("source", "receiver", "matching")}
    H = chamber(CELL_SEAMS)
    mean = H[birth, birth]
    variance = (H @ H)[birth, birth] - mean**2
    assert (mean, variance) == (42.5, 1.25)
    matching_mean = chamber(matching)[receiver_gateway, receiver_gateway]
    assert matching_mean == 8.5
    assert all(abs(differences[site] - expected) <= halfwidth[site]
               for site, expected in (("source", mean), ("receiver", mean), ("matching", matching_mean)))
    switch = {}
    for receiver, receiver_mean in (("receiver", mean), ("matching", matching_mean)):
        measured = differences["source"] - differences[receiver]
        switch[receiver] = {"receiver_contacts": len(readings[receiver+"_occupied"]["seam_contrast_odd_counts"]),
                            "forward_mean_work_out": mean-receiver_mean,
                            "reverse_mean_work_out": receiver_mean-mean,
                            "forward_out_from_seam_readings": measured,
                            "inferred_halfwidth": halfwidth["source"]+halfwidth[receiver]}
    return {"source": source, "service_source_receiver": [SOURCE, RECEIVER],
            "receiver_is_settled_vacancy": True, "source_exit_receiver_arrival_mouths": [source_gateway, receiver_gateway],
            "circulation_face": FACE, "full_chamber_port_map": list(port_map),
            "orbital_ports_0_to_11_source_12_to_23_receiver": word, "verified_forward_orbital_columns": 24,
            "field_balance": panels, "seed": SEED, "copies_per_seam_effect_given_tag": SHOTS,
            "chamber_meter_records": readings, "chamber_excess_source_receiver": differences,
            "simultaneous_99pc_excess_halfwidth": halfwidth, "point_chamber_mean_variance": [mean, variance],
            "active_matching": matching, "switch_balance": switch,
            "mean_total_work_over_each_isolated_swap_on_off": 0,
            "scope": "Fresh booked, reversible transfer of the original point and its code between matched "
                     "chamber readers. The externally applied guide switches and the squared-field budget "
                     "are evaluated in their respective action units. The balanced panel has zero field "
                     "change. The switches debit and credit the same chamber expectation. The local seam "
                     "meter weighs the stated chamber generator; an always-present common stock energy "
                     "is invisible to this transfer. No independent battery is read."}
