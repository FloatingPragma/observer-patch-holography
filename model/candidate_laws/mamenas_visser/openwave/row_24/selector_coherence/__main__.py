"""Transport the original selector and test its coherence with the original bath."""

import argparse
from collections import defaultdict
from itertools import product
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ...observer_metrology.decay_products.__main__ import completions
from ...row_09.product_intertwiner import __main__ as passive
from ...row_09.recapture import __main__ as recapture
from ...row_11.large_slice.lepton_search.shared_gauge_link import __main__ as link
from ..daughter_reservoir import __main__ as dressed
from ..original_daughter_carrier import __main__ as original

HERE = Path(__file__).parent
OUT = HERE / "records.json.gz"
N = 2**24
SEEDS = (248887, 248917)
EPS = 2e-10
STOPS = (96, 192, 384)
PARENT = recapture.MIDDLE
DAUGHTER = recapture.LOW


def selector_frames():
    """Keep the original physical selector analyzer and its public labels."""
    source = recapture.source
    dial = source.source
    prior = json.loads(source.PRIOR.read_bytes())
    census = json.loads(source.cyclic.CENSUS.read_bytes())
    assert digest(source.cyclic.CENSUS) == prior["census_sha256"]
    book = np.random.default_rng(source.cyclic.SEED)
    for mesh in source.cyclic.MESHES:
        dial.book(np.sqrt(2) / mesh, book)
    charts = dial.sphere_sources(census)
    frames = {}
    for chart in recapture.CHARTS:
        amplitudes, stock = dial.selector(charts[chart]["phase"], book)
        assert (
            stock["minus_aa_bb_ab"]
            == prior["runs"][chart]["selector_stock"]["minus_aa_bb_ab"]
        )
        turn = dial.gate(stock["contrast"])
        axis = Rotation.from_matrix(turn).as_rotvec()
        axis /= np.linalg.norm(axis)
        a, b = dial.mv.port_vectors()[0][list(dial.EDGE)]
        x = (b - a) / np.linalg.norm(b - a)
        circular = (x - 1j * np.cross(axis, x)) / np.sqrt(2)
        physical = np.column_stack((axis, circular, circular.conj()))
        spectrum = physical @ dial.FOURIER
        probe = physical @ np.array([1 / np.sqrt(2), 0.5, 0.5])
        np.testing.assert_allclose(
            spectrum.conj().T @ turn @ probe, amplitudes, atol=EPS
        )
        np.testing.assert_allclose(spectrum.conj().T @ spectrum, np.eye(3), atol=EPS)
        frames[chart] = spectrum
    return frames


def booked_turns():
    lab = dressed.donor.work.lab
    mark, _, carrier, carrier_note = dressed.booked_source()
    capture = json.loads(lab.RECEIPT.read_bytes())["capture"]
    selector_edge = (0, 1)
    selector_seam = lab.law.LABELLING.index(selector_edge)
    tape = [bytes.fromhex(capture[k])[selector_seam] for k in ("sign2", "sign1000")]
    selector = [lab.sim.rotation(*selector_edge, b.bit_count()) for b in tape]
    note = {
        "carrier": carrier_note,
        "selector": {
            "ports": selector_edge,
            "seam": selector_seam,
            "recorded_bytes": [f"{b:02x}" for b in tape],
            "sweeps": [2, 1000],
        },
    }
    return mark, list(zip(selector, carrier, strict=True)), note


def transport(code, blank, turn, retained):
    """Read signed field and compute the logical amplitude at either location."""
    code = np.pad(code, ((0, 3), (0, 0)))
    host = link.tag(blank, False)
    np.testing.assert_allclose(code.conj().T @ host, 0, atol=EPS)
    n = code.shape[1]
    original_maps = np.stack([link.ready(code[:, j], host) for j in range(n)])
    exchange = link.dressed_exchange()
    swapped = np.stack([link.exchange(v, exchange) for v in original_maps])
    options = (
        [(1, (original_maps + swapped) / 2), (-1, (original_maps - swapped) / 2)]
        if retained
        else [(0, original_maps)]
    )
    law = {}
    for sign, maps in options:
        active = np.eye(6) if sign == 1 else turn
        full = np.stack([link.local_turn(v, active) for v in maps])
        old = np.stack(
            [link.ready(active @ code[:, j], active @ host) for j in range(n)]
        )
        new = np.stack(
            [link.ready(active @ host, active @ code[:, j]) for j in range(n)]
        )
        old, new, full = [v.reshape(n, -1).T for v in (old, new, full)]
        expect = (0.5, sign / 2) if retained else (1, 0)
        for f, template in zip(expect, (old, new), strict=True):
            np.testing.assert_allclose(
                template.conj().T @ full, f * np.eye(n), atol=EPS, rtol=0
            )
        np.testing.assert_allclose(
            full, expect[0] * old + expect[1] * new, atol=EPS, rtol=0
        )
        for arrived, amplitude in enumerate(expect):
            if amplitude:
                # The two spatial projector outcomes are disjoint. The
                # clear-to-clear exchange keeps the electric link at zero.
                law[(sign, arrived, 0)] = amplitude**2
    assert abs(sum(law.values()) - 1) < EPS
    return law


def coupled(selector, circular):
    return {
        (*a, *b): p * q
        for (a, p), (b, q) in product(selector.items(), circular.items())
    }


def accepted_source(z, menu, line, service):
    step, losses = passive.two_state_step(
        z, menu[line], recapture.detector.G / np.sqrt(len(menu) - 1)
    )
    energies = recapture.detector.energies(z)
    np.testing.assert_allclose(
        energies[PARENT], energies[DAUGHTER] + menu[line], atol=EPS, rtol=0
    )
    histories = passive.histories(step, losses, stops=STOPS)
    results = {}
    for stop in STOPS:
        amp = np.linalg.matrix_power(step, stop * recapture.detector.MESH)[:, 0]
        recorded = service.outcomes(PARENT, 0, stop)
        np.testing.assert_allclose(histories[stop][0], abs(amp) ** 2, atol=EPS, rtol=0)
        for i, flag in enumerate(("K", "R")):
            for tag, mode, weight in zip(
                (PARENT, DAUGHTER), (0, line), histories[stop][i], strict=True
            ):
                assert abs(recorded[flag, tag, mode] - weight) < EPS
        results[stop] = amp, recorded
    return results


def heat_words(source, ways, service, stop):
    """Measure the local tag and the original neutral instrument after arrival."""
    words = defaultdict(float)
    for (flag, tag, mode), mass in source.items():
        if mass <= EPS:
            continue
        if flag == "R":
            words[flag, tag, mode, *([0] * 6), 0, "-", 0, "-", 0, mode] += mass
            continue
        calorimeter = dressed.neutral_law(service, mode, stop)
        for a, v in ways.items():
            for b, w in calorimeter.items():
                words[flag, tag, mode, *a, tag if a[1] else 0, *b] += mass * v * w
    assert abs(sum(words.values()) - 1) < 20 * EPS
    return words


def phase_words(amp, source, ways, quadrature, copy_address):
    """Compare coherent arrival and a separately copied original address."""
    gram = np.outer(amp, amp.conj())
    labelled = [(0, gram)]
    if copy_address:
        labelled = [
            (tag, np.diag(gram.diagonal() * np.eye(2)[j]))
            for j, tag in enumerate((PARENT, DAUGHTER))
        ]
    np.testing.assert_allclose(
        sum(a.diagonal() for _, a in labelled), gram.diagonal(), atol=EPS, rtol=0
    )
    words = defaultdict(float)
    for (flag, tag, mode), p in source.items():
        if flag == "R" and p > EPS:
            words[flag, tag, mode, *([0] * 6), "unread"] += p
    for word, chance in ways.items():
        for recorded, accepted in labelled:
            weight = float(accepted.trace().real)
            if not word[1] or not word[4]:
                words["K", recorded, -1, *word, "unread"] += weight * chance
                continue
            cross = accepted[1, 0]
            signed = 2 * float(cross.real if quadrature == "X" else cross.imag)
            for sign, letter in ((1, "+"), (-1, "-")):
                words["K", recorded, -1, *word, letter] += (
                    chance * (weight + sign * signed) / 2
                )
    assert abs(sum(words.values()) - 1) < 20 * EPS
    return words


def product_controls(amp, energy):
    """Extend the tested coherent effects to each known aggregate completion."""
    effect_Y = np.array([[0, -1j], [1j, 0]])
    effect_X = np.array([[0, 1], [1, 0]])
    out = {}
    for name, products in completions(energy).items():
        labels = np.array(products)
        n = len(labels)
        modes = 2**n
        v = np.eye(2 * modes)[:, [0, 2 * modes - 1]]
        expanded = v @ amp
        readings = {}
        for key, e in (("X", effect_X), ("Y", effect_Y)):
            large = v @ e @ v.T
            np.testing.assert_allclose(v.T @ large @ v, e, atol=EPS)
            oracle = float(np.vdot(amp, e @ amp).real)
            found = float(np.vdot(expanded, large @ expanded).real)
            assert abs(oracle - found) < EPS
            readings[key] = found
        out[name] = {
            "common_coherent_quadratures": readings,
            "supplied_individual_occupancy": n,
            "supplied_individual_squared_charge": float(np.sum(labels[:, 3] ** 2)),
        }
    return out


def sample(law, label, events):
    keys = sorted(law)
    p = np.array([law[k] for k in keys])
    p /= p.sum()
    banks = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, *label])
        values = counts(rng, p, N)
        np.testing.assert_allclose(values / N, p, atol=radius(N), rtol=0)
        decoded = {}
        for name, signal in events.items():
            observe = np.array([signal(k) for k in keys])
            total = int(values @ observe)
            expected = float(p @ observe)
            assert abs(total / N - expected) <= radius(
                N, width=float(observe.max() - observe.min())
            )
            decoded[name] = [total, expected]
        banks.append({"seed": seed, "counts": values.tolist(), "readings": decoded})
    return {
        "word_order": keys,
        "probabilities": [round(float(x), 12) for x in p],
        "banks": banks,
    }


def acquire():
    source_path = recapture.source.PRIOR
    parent_bytes = json.loads(source_path.read_bytes())
    zwords = recapture.source.source_words(parent_bytes)
    circular, axial, _ = original.same_carrier(zwords)
    frames = selector_frames()
    mark, turns, note = booked_turns()
    heat_prior = recapture.HERE / "results.json"
    old_heat = json.loads(heat_prior.read_bytes())
    panels = {}
    for chart in recapture.CHARTS:
        chart_id = int(chart[1:])
        menu, _ = recapture.detector.mode_menu(
            zwords[chart], recapture.source.source.OMEGA, True
        )
        service = recapture.Service(zwords[chart], menu)
        ((cold, line),) = service.edges[PARENT, 0]
        assert cold == DAUGHTER
        frame = frames[chart]
        prepared_sources = accepted_source(zwords[chart], menu, line, service)
        banks, controls = {}, {}
        for i, (su, cu) in enumerate(turns):
            selector = [
                transport(frame[:, [PARENT, DAUGHTER]], frame[:, 0], su, r)
                for r in (False, True)
            ]
            carrier = [
                transport(circular[:, None], axial, cu, r) for r in (False, True)
            ]
            standard = original.material_aperture(mark, axial, cu, 1, True, 1, mark)
            reverse_standard = original.material_aperture(
                mark, axial, cu, -1, True, 1, mark
            )
            standard_banks = []
            for direction, law in enumerate((standard, reverse_standard)):
                expected = 1 if direction == 0 else -1
                signed = sample(
                    law,
                    [chart_id, i, 99, direction],
                    {"archived_X_signed_charge": lambda w: int(w[-1] == expected)},
                )
                assert np.isclose(
                    signed["banks"][0]["readings"]["archived_X_signed_charge"][1], 0.5
                )
                standard_banks.append(signed)
            for stop in STOPS:
                amp, prepared = prepared_sources[stop]
                prefix = [chart_id, i, stop]
                held = {}
                for label, (s, c) in zip(
                    ("ordinary", "carrier_only", "selector_only", "both"),
                    product((0, 1), repeat=2),
                    strict=True,
                ):
                    law = heat_words(
                        prepared, coupled(selector[s], carrier[c]), service, stop
                    )
                    assert not any(k[5] or k[8] for k in law)

                    def same_event(word):
                        return int(
                            word[2] == line
                            and word[4]
                            and word[7]
                            and word[9] == DAUGHTER
                            and (word[10:12] == ("K", 2) or word[12:14] == ("K", 2))
                        )

                    records = sample(
                        law,
                        [*prefix, 2 * s + c],
                        {"arrived_daughter_and_neutral_heat": same_event},
                    )
                    p = old_heat["panels"][f"{chart}/{chart}/{chart}/{stop}/retained"][
                        "events"
                    ]["first_or_second_up"]["p"]
                    exact = records["banks"][0]["readings"][
                        "arrived_daughter_and_neutral_heat"
                    ][1]
                    np.testing.assert_allclose(
                        exact, p / 4 if s and c else 0, atol=EPS, rtol=0
                    )
                    held[label] = records
                roads = coupled(selector[1], carrier[1])
                for j, q in enumerate(("X", "Y")):
                    for c in (False, True):
                        phases = phase_words(amp, prepared, roads, q, c)
                        assert not any(k[5] or k[8] for k in phases)
                        labels = {
                            "signed_echo": lambda w: {"+": 1, "-": -1, "unread": 0}[
                                w[-1]
                            ],
                            "accepted_echo": lambda w: int(w[-1] != "unread"),
                        }
                        records = sample(phases, [*prefix, 4 + 2 * j + c], labels)
                        observed = records["banks"][0]["readings"]
                        cross = np.conj(amp[0]) * amp[1]
                        target = (
                            0 if c else float(cross.real if j == 0 else cross.imag) / 2
                        )
                        np.testing.assert_allclose(
                            observed["signed_echo"][1], target, atol=EPS, rtol=0
                        )
                        np.testing.assert_allclose(
                            observed["accepted_echo"][1],
                            np.vdot(amp, amp).real / 4,
                            atol=EPS,
                            rtol=0,
                        )
                        held[f"{'copied' if c else 'coherent'}_{q}"] = records
                banks[f"{stop}/{i}"] = held
                controls[stop] = product_controls(amp, menu[line])
            banks[f"X_standard/{i}"] = standard_banks
        panels[chart] = {"line": line, "settings": banks, "product_controls": controls}
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "source_sha256": digest(source_path),
        "calorimetry_sha256": digest(heat_prior),
        "seam_booking": note,
        "starts_per_bank": N,
        "transport_word": [
            "selector_sign",
            "selector_arrived",
            "selector_flux",
            "carrier_sign",
            "carrier_arrived",
            "carrier_flux",
        ],
        "charts": panels,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = (
        json.dumps(acquire(), separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        OUT.write_bytes(gzip.compress(receipt, mtime=0))
    else:
        assert gzip.decompress(OUT.read_bytes()) == receipt
    print("Verified direct selector transport, coherent heat and product controls.")


if __name__ == "__main__":
    main()
