"""Read separate neutral apertures before summing the original outlet's heat."""

import argparse
from collections import defaultdict
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ...observer_metrology.decay_products.__main__ import completions
from ...row_09.recapture import __main__ as recapture
from ..daughter_reservoir import __main__ as dressed
from ..original_daughter_carrier import __main__ as original
from ..selector_coherence import __main__ as selector

HERE = Path(__file__).parent
OUT = HERE / "records.json.gz"
N = 2**24
SEEDS = (249993, 250007)
ROUTES = ((5, 4), (5, 11, 2, 3))
EPS = 2e-10
STOP = (96, 192, 384)


def booked_guides():
    """Calibrate the unchanged archived turns with matched clear guide stocks."""
    lab = dressed.donor.work.lab
    capture = json.loads(lab.RECEIPT.read_bytes())["capture"]
    notes, offers = [], []
    for key in ("sign2", "sign1000"):
        raw = bytes.fromhex(capture[key])
        station, guides = [], []
        for path in ROUTES:
            hops = []
            for p, q in zip(path[:-1], path[1:], strict=True):
                e = tuple(sorted((p, q)))
                j = lab.law.LABELLING.index(e)
                byte = raw[j]
                turn = lab.sim.rotation(*e, byte.bit_count())
                station.append({"from_to": [p, q], "seam": j, "word": byte})
                hops.append(turn)
            guides.append(hops)
        offers.append(guides)
        notes.append(station)
    return offers, notes, digest(lab.RECEIPT)


def wait_law(guide, circular, axis, *, close_final=False):
    """Resolve arrival times independently of the source energy and tag."""
    law = {(): 1.0}
    for k, turn in enumerate(guide):
        enabled = not (close_final and k == len(guide) - 1)
        acquired = selector.transport(circular[:, None], axis, turn, enabled)
        p_move = sum(p for (_, moved, _), p in acquired.items() if moved)
        assert abs(p_move - (0.5 if enabled else 0)) < EPS
        following = defaultdict(float)
        for earlier, p in law.items():
            if earlier and earlier[-1] == 0:
                following[earlier] += p
                continue
            for waited, weight in (
                (1, p_move),
                (2, (1 - p_move) * p_move),
                (0, (1 - p_move) ** 2),
            ):
                if weight:
                    following[(*earlier, waited)] += p * weight
        law = following
    assert abs(sum(law.values()) - 1) < EPS
    return law


def clock_receipt(rng, path):
    times = sorted(path)
    expected = [path[t] for t in times]
    raw = counts(rng, expected, N)
    np.testing.assert_allclose(raw / N, expected, atol=radius(N), rtol=0)
    return {"offer_counts_by_leg": times, "first_arrival_counts": raw.tolist()}


def meter_calibration(rng, energy):
    """Calibrate signed field and energy dials separately at a local tap."""
    result = {}
    exposure = 24
    for label, e in (("cold", 0), ("half", energy / 2), ("full", energy)):
        angle = exposure * e
        assert 0 <= angle < np.pi / 2
        laws = [(1 + v) / 2 for v in (np.cos(angle), np.sin(angle))]
        raw = [counts(rng, [p, 1 - p], N) for p in laws]
        x, y = [float((bank[0] - bank[1]) / N) for bank in raw]
        mean = float(np.arctan2(y, x) / exposure)
        err = 4 * radius(N) / exposure
        assert abs(mean - e) <= err
        result[label] = {
            "frequency_counts": [x.tolist() for x in raw],
            "energy": [mean - err, mean + err],
        }
    assert result["cold"]["energy"][1] < result["half"]["energy"][0]
    assert result["half"]["energy"][1] < result["full"]["energy"][0]
    signed = {}
    for q in (-1, 0, 1):
        angle = np.pi * q / 3
        p = (1 + np.sin(angle)) / 2
        d = counts(rng, [p, 1 - p], N)
        mean = float((d[0] - d[1]) / N)
        err = radius(N, width=2)
        assert abs(mean - np.sin(angle)) < err
        signed[q] = {
            "independent_field_quadrature": d.tolist(),
            "signed_reading": [mean - err, mean + err],
        }
    assert signed[-1]["signed_reading"][1] < signed[0]["signed_reading"][0]
    assert signed[0]["signed_reading"][1] < signed[1]["signed_reading"][0]
    return {"energy": result, "signed_field": signed}


def split_heater(energy):
    """Commission the resonant conversion of one counted input into two heat pulses."""
    occupations = list(product((0, 1), repeat=3))
    initial = occupations.index((1, 0, 0))
    converted = occupations.index((0, 1, 1))
    permutation = np.arange(len(occupations))
    permutation[[initial, converted]] = permutation[[converted, initial]]
    gate = np.eye(len(occupations))[permutation]
    units = np.diag(np.array(occupations) @ [energy, energy / 2, energy / 2])
    np.testing.assert_allclose(gate.T @ gate, np.eye(len(gate)), atol=EPS)
    np.testing.assert_allclose(gate @ units, units @ gate, atol=EPS)
    assert occupations[int(np.argmax(gate[:, initial]))] == (0, 1, 1)
    return ((1, 0), (1, 0))


def aperture_law(rails, entries, *, emit_count, single=False):
    """Count particles at entry, then propagate energy using two disjoint guides."""
    if single:
        # The matched splitter distributes one admitted occupation between
        # the two guides. It preserves norm and the total-energy identity.
        unitary = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
        np.testing.assert_allclose(unitary.T @ unitary, np.eye(2), atol=EPS)
        (load,) = entries
        plan = [
            ((load, None), float(abs(unitary[0, 0]) ** 2)),
            ((None, load), float(abs(unitary[1, 0]) ** 2)),
        ]
    else:
        plan = [(entries, 1.0)]
    bank = defaultdict(float)
    for cargos, weight in plan:
        timings = [
            r if cargo else {(): 1.0} for cargo, r in zip(cargos, rails, strict=True)
        ]
        for (a, p), (b, q) in product(*[t.items() for t in timings]):
            caught = [
                cargo if time and time[-1] else None
                for cargo, time in zip(cargos, (a, b), strict=True)
            ]
            eL, cL = caught[0] or (0, 0)
            eR, cR = caught[1] or (0, 0)
            residue = [
                cargo
                for cargo, arrival in zip(cargos, caught, strict=True)
                if cargo and arrival is None
            ]
            er = sum(e for e, _ in residue)
            cr = sum(q for _, q in residue)
            assert eL + eR + er == 2 and cL + cR + cr == 0
            # Energies are exact integer multiples of the calibrated half-gap.
            bank[emit_count, a, b, eL, cL, eR, cR, er, cr] += weight * p * q
    assert abs(sum(bank.values()) - 1) < EPS
    return bank


def source_law(service, selector_law, carrier_law, line, stop):
    original_flags = service.outcomes(recapture.MIDDLE, 0, stop)
    ways = selector.coupled(selector_law, carrier_law)
    law = {}
    for (flag, tag, mode), p in original_flags.items():
        if p <= EPS:
            continue
        if flag == "R":
            law[flag, tag, mode, 0, 0, 0, 0, 0, 0] = p
        else:
            for outcome, q in ways.items():
                assert outcome[2] == outcome[5] == 0
                law[flag, tag, mode, *outcome] = p * q
    events = sorted(law)
    eligible = [
        int(w[0] == "K" and w[1:3] == (recapture.LOW, line) and w[4] and w[7])
        for w in events
    ]
    assert abs(sum(law.values()) - 1) < EPS
    return events, np.array([law[k] for k in events]), np.array(eligible)


def compare(rng, source, exit_law):
    words, expected, signal = source
    incoming = counts(rng, expected / expected.sum(), N)
    np.testing.assert_allclose(incoming / N, expected, atol=radius(N), rtol=0)
    n = int(incoming @ signal)
    assert n > 0
    modes = sorted(exit_law)
    p = [exit_law[k] for k in modes]
    outgoing = counts(rng, np.array(p) / sum(p), n)
    np.testing.assert_allclose(outgoing / n, p, atol=radius(n), rtol=0)
    decoded = {}
    for name, criterion in {
        "dual_heat": lambda w: w[3] > 0 and w[5] > 0,
        "two_at_input": lambda w: w[0] == 2,
        "any_resolved_charge": lambda w: bool(w[4] or w[6]),
        "opposite_resolved_charges": lambda w: w[4] * w[6] < 0,
    }.items():
        selector_mask = np.array([criterion(w) for w in modes])
        got = int(outgoing[selector_mask].sum())
        exact = float(np.array(p)[selector_mask].sum() * (expected @ signal))
        assert abs(got / N - exact) <= 2 * radius(N)
        decoded[name] = [got, exact]
    return {
        "source_words": words,
        "source_counts": incoming.tolist(),
        "outlet_words": modes,
        "outlet_counts": outgoing.tolist(),
        "admitted_original_daughter_and_mode": n,
        "events": decoded,
    }


def acquire():
    archive = recapture.source.PRIOR
    values = recapture.source.source_words(json.loads(archive.read_bytes()))
    frames = selector.selector_frames()
    circle, axis, _ = original.same_carrier(values)
    mark, source_turns, source_note = selector.booked_turns()
    guides, tape, fingerprint = booked_guides()
    output = {}
    for chart, z in values.items():
        if chart not in recapture.CHARTS:
            continue
        menu, _ = recapture.detector.mode_menu(z, recapture.source.source.OMEGA, True)
        service = recapture.Service(z, menu)
        ((low, line),) = service.edges[recapture.MIDDLE, 0]
        assert low == recapture.LOW
        e = menu[line]
        arms = {
            "original": (((2, 0),), 1, True, False),
            "splitter": (split_heater(e), 1, False, False),
            "closed_far": (((1, 0), (1, 0)), 2, False, True),
            "charge_reversed": (((1, -1), (1, 1)), 2, False, False),
        }
        for key, created in completions(e).items():
            stocks = tuple((int(round(2 * p[0] / e)), int(p[3])) for p in created)
            assert sum(p[0] for p in stocks) == 2 and sum(p[1] for p in stocks) == 0
            arms[key] = (stocks, len(stocks), len(stocks) == 1, False)
        panels = {}
        for slot, ((su, cu), stage) in enumerate(
            zip(source_turns, guides, strict=True)
        ):
            f = frames[chart]
            s = selector.transport(
                f[:, [recapture.MIDDLE, recapture.LOW]], f[:, 0], su, True
            )
            c = selector.transport(circle[:, None], axis, cu, True)
            rails = [wait_law(h, circle, axis) for h in stage]
            parked = [rails[0], wait_law(stage[1], circle, axis, close_final=True)]
            signed_standard = [
                original.material_aperture(mark, axis, cu, orientation, True, 1, mark)
                for orientation in (1, -1)
            ]
            standard_laws = [
                {
                    "signed_charge": [-1, 0, 1],
                    "frequency": [
                        sum(p for w, p in law.items() if w[-1] == q) for q in (-1, 0, 1)
                    ],
                }
                for law in signed_standard
            ]
            np.testing.assert_allclose(
                standard_laws[0]["frequency"], [0, 0.5, 0.5], atol=EPS
            )
            np.testing.assert_allclose(
                standard_laws[1]["frequency"], [0.5, 0.5, 0], atol=EPS
            )
            clock_banks = []
            for seed in SEEDS:
                rng = np.random.default_rng([seed, int(chart[1:]), slot, 170])
                clock_banks.append(
                    {
                        "range": [clock_receipt(rng, r) for r in rails],
                        "archived_X_signed_unit_counts": [
                            counts(rng, item["frequency"], N).tolist()
                            for item in standard_laws
                        ],
                        "tap_calibration": [meter_calibration(rng, e) for _ in rails],
                    }
                )
            laws = {
                a: aperture_law(parked if h else rails, t, emit_count=n, single=b)
                for a, (t, n, b, h) in arms.items()
            }
            equivalent = {k[1:]: p for k, p in laws["splitter"].items()}
            assert equivalent == {
                k[1:]: p for k, p in laws["two_massless_neutrals"].items()
            }
            assert not any(w[3] and w[5] for w in laws["original"])
            assert not any(w[5] for w in laws["closed_far"])
            for stop in STOP:
                before = source_law(service, s, c, line, stop)
                result = {}
                for i, (name, after) in enumerate(laws.items()):
                    banks = [
                        compare(
                            np.random.default_rng(
                                [seed, int(chart[1:]), slot, stop, i]
                            ),
                            before,
                            after,
                        )
                        for seed in SEEDS
                    ]
                    if name == "original":
                        assert all(b["events"]["dual_heat"] == [0, 0] for b in banks)
                    if name in ("splitter", "two_massless_neutrals"):
                        assert all(b["events"]["dual_heat"][0] > 0 for b in banks)
                    result[name] = banks
                panels[f"{stop}/{slot}"] = result
            panels[f"meters/{slot}"] = clock_banks
        output[chart] = {"line": line, "panels": panels}
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "original_parent_sha256": digest(archive),
        "source_carrier_booking": source_note,
        "neutral_guide_booking": tape,
        "neutral_guide_capture_sha256": fingerprint,
        "route_ports": ROUTES,
        "starts": N,
        "outlet_word_order": [
            "entry_count",
            "near_offers",
            "far_offers",
            "near_heat",
            "near_charge",
            "far_heat",
            "far_charge",
            "residual_heat",
            "residual_charge",
        ],
        "charts": output,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    payload = (
        json.dumps(acquire(), separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if options.write:
        OUT.write_bytes(gzip.compress(payload, mtime=0))
    else:
        assert gzip.decompress(OUT.read_bytes()) == payload
    print("Verified original outlet, independent capture and product-count controls.")


if __name__ == "__main__":
    main()
