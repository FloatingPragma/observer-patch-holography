"""Compare the metered marked returns against source-matched neutral phases."""

import argparse
from collections import defaultdict
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest
from ..bridge_material_holonomy import __main__ as paid

HERE = Path(__file__).resolve().parent
OUT = HERE / "records.json.gz"
LINK, ECHO, RANGE, HOLD = paid.LINK, paid.ECHO, paid.RANGE, paid.HOLD
BRIDGE, READY = paid.bridge, paid.READY
HISTORIES = tuple(product((0, 1), repeat=3))
CAL_STARTS = 2**40
SEEDS = (222401, 222403)


def histories(origin, turns):
    for exchanges in HISTORIES:
        lines = [np.eye(6)[:, n] for n in origin]
        address = 0
        for move, (j, k), rotation in zip(
            exchanges, BRIDGE.APERTURE, turns, strict=True
        ):
            if move:
                lines[j], lines[k] = lines[k], lines[j]
                if address in (j, k):
                    address = j + k - address
            for port in (j, k):
                lines[port] = rotation @ lines[port]
        yield exchanges, address, lines


def work_out(origin, out, tag):
    work = [
        b + r - n
        for b, r, n in zip(READY, paid.totals(origin), paid.totals(out), strict=True)
    ]
    assert 0 <= work[0] <= 4 and 0 <= work[1] <= 8
    return (*map(int, out), *map(int, work), tag)


def calibrate(rng, path_refs):
    records = []
    for path, marker, neutral in path_refs:
        keep = abs(marker) ** 2
        gain = counts(rng, [1 - keep, keep], CAL_STARTS)
        quadratures = []
        for q in (1, -1j):
            bright = abs(1 + q * neutral) ** 2 / 4
            dark = abs(1 - q * neutral) ** 2 / 4
            quadratures.append(
                counts(rng, [1 - bright - dark, bright, dark], CAL_STARTS)
            )
        records.append(
            {
                "path": path,
                "gain": gain.tolist(),
                "neutral": [x.tolist() for x in quadratures],
            }
        )
    return records


def panel(settings, turns, chart):
    native, matched, standards, targets = [], [], [], []
    for code in ECHO.INPUTS:
        origin = (3 + int(code[0]), *settings)
        target = (*origin, *READY, 0)
        targets.append(target)
        paths = []
        strength = []
        for moves, address, lines in histories(origin, turns):
            alternatives = []
            if address == 0:
                marker = lines[0][origin[0]]
                neutral = lines[1][origin[1]] * lines[2][origin[2]]
                strength.append((moves, marker, neutral))
                parked = np.eye(6)[:, origin[0]]
                gain = abs(marker)
                alternatives = [
                    (0, [gain * parked, *lines[1:]]),
                    (1, [np.sqrt(1 - gain**2) * parked, *lines[1:]]),
                ]
            else:
                alternatives = [(2, lines)]
            spectra = {}
            for tag, product_lines in alternatives:
                wave = np.einsum("a,b,c->abc", *product_lines)
                indices = zip(*np.nonzero(abs(wave) > 1e-15), strict=True)
                spectra.update(
                    {work_out(origin, out, tag): wave[out] for out in indices}
                )
            paths.append((moves, spectra))
        standards.append(strength)
        active_words, comparator_words = [], []
        for word in BRIDGE.WORDS:
            active = {target[:-1]: 1 + 0j}
            for contact, sign, rotation in zip(
                BRIDGE.APERTURE, word, turns, strict=True
            ):
                active = paid.work_action(active, contact, sign, rotation)
            paid.audit(chart, turns, origin, word, active)
            active_words.append({(*k, 0): v for k, v in active.items()})
            reference = defaultdict(complex)
            for moves, spectrum in paths:
                parity = np.prod([s for x, s in zip(moves, word, strict=True) if x])
                for k, v in spectrum.items():
                    reference[k] += parity * v / 8
            comparator_words.append(reference)
        native.append(active_words)
        matched.append(comparator_words)
    support = sorted(
        set(targets)
        | {
            k
            for arms in (native, matched)
            for group in arms
            for word in group
            for k, val in word.items()
            if abs(val) > 1e-15
        }
    )
    anchors = [support.index(t) for t in targets]
    active, neutral = [
        np.array([[[d.get(k, 0) for k in support] for d in group] for group in arm])
        / np.sqrt(2)
        for arm in (native, matched)
    ]
    parked = np.zeros_like(neutral)
    for limb, k in enumerate(anchors):
        parked[limb, :, k] = 1 / 4
    for limb, k in enumerate(anchors):
        expected = sum(abs(m) * n for _, m, n in standards[limb]) / (8 * np.sqrt(2))
        np.testing.assert_allclose(expected, neutral[limb, 0, k], atol=ECHO.TOL)
    root = BRIDGE.prior.composition_phase(1)
    sets = {
        "marked_work": (abs(active) ** 2)[None],
        "matched_work": (abs(neutral) ** 2)[None],
        "neutral_reference": ECHO.lamps(neutral, parked, ECHO.ANALYZERS),
        "residual": ECHO.lamps(active, neutral, ECHO.ANALYZERS),
        "planted_root": ECHO.lamps(root * neutral, neutral, ECHO.ANALYZERS),
    }
    return sets, standards, support, anchors


def run():
    fixed = json.loads(gzip.decompress(paid.OUT.read_bytes()))
    stale, settings, frames, _, _ = LINK.route.booking_records()
    dial, mark_gap, _, _, _ = LINK.clock_and_bookings(stale, settings)
    _, home, near, far, start, slot = RANGE.enrolled_graph(stale)
    RANGE.certify_move((near[1], far[1]))
    archive = LINK.route.archive.RECEIPT
    assert digest(archive) == fixed["archive_sha256"]
    owners = {
        int(row["owner"]): row
        for row in json.loads(gzip.decompress(archive.read_bytes()))["excerpts"]
    }
    edge = LINK.route.archive.law.LABELLING[slot]
    assert set(edge) == {near[1], far[1]}
    assert bytes.fromhex(owners[near[0]]["banks_hex"])[33 * (start - 1) + slot] == 0
    gate = LINK.face.sim.rotation(*edge, 0)
    chart, clear_gap = paid.setup(dial)
    axial, probes = BRIDGE.prior.calibration()
    deliveries = {
        o: BRIDGE.prior.transported(x, law, gate) for o, (x, law) in probes.items()
    }
    deliveries[0] = BRIDGE.axial_delivery(axial, gate)
    lines = {1: 2, -1: 0, 0: 1}
    for orient, pulse in ((1, probes[1][0]), (-1, probes[-1][0]), (0, axial)):
        np.testing.assert_allclose(
            abs(chart.conj().T @ pulse) ** 2, np.eye(6)[lines[orient]], atol=ECHO.TOL
        )
    stop = BRIDGE.prior.contact.WAIT
    home_word = ECHO.all_words(owners[home[0]], home[1], dial, start)[stop]
    placements = {}
    for i, (owner, site) in enumerate((near, far)):
        fixed_panel = fixed["placements"][str(i + 2)]
        triangle, stages = BRIDGE.triangle(owners[owner], site, start)
        assert triangle == fixed_panel["triangle"]
        assert json.loads(json.dumps([r for r, _ in stages])) == fixed_panel["bookings"]
        turns = [chart.conj().T @ u @ chart for _, u in stages]
        moved = ECHO.all_words(owners[owner], site, dial, start)[stop]
        held = BRIDGE.prior.contact.thermal_hold((moved[0], home_word[0]))
        enroll = HOLD.prefix(
            stale, settings, frames, dial, 1 if i == 0 else 1 - 0.5**RANGE.CAP
        )
        tests = {}
        for j, (name, (role, orient, second)) in enumerate(paid.CONTROLS.items()):
            if not role:
                continue
            x, y = deliveries[orient], deliveries[second]
            delivery = np.outer(x[0], y[0])
            good = [a * delivery.shape[1] + b for a in x[2] for b in y[2]]
            assert good == fixed_panel["test"][name]["accepted_pair_bins"]
            trials, standards, support, anchors = panel(
                (lines[orient], lines[second]), turns, chart
            )
            stations = []
            for seed in SEEDS:
                rng = np.random.default_rng([seed, i, j])
                stations.append(
                    {
                        "clocks": [
                            LINK.reset.clock(rng, g) for g in (mark_gap, clear_gap)
                        ],
                        "path_calibration": [
                            calibrate(rng, limb) for limb in standards
                        ],
                        "arms": {
                            arm: paid.draw(rng, enroll, held, delivery, good, law)
                            for arm, law in trials.items()
                        },
                    }
                )
            old = fixed_panel["test"][name]
            tests[name] = {
                "inputs": old["inputs"],
                "source_labels": old["source_labels"],
                "accepted_pair_bins": good,
                "states": support,
                "return_indices": anchors,
                "stations": stations,
            }
        placements[str(i + 2)] = {
            "triangle": triangle,
            "bookings": fixed_panel["bookings"],
            "tests": tests,
        }
    return {
        **{
            k: fixed[k]
            for k in (
                "archive_sha256",
                "starts_per_fill",
                "held_input_words",
                "held_terminal_words",
                "signed_words",
                "bridge_ready_levels",
                "clock_calibration_radians",
            )
        },
        "protocol_sha256": digest(HERE / "DESIGN.md"),
        "matched_source_sha256": digest(paid.OUT),
        "seeds": SEEDS,
        "calibration_starts": CAL_STARTS,
        "placements": placements,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = (json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        OUT.write_bytes(gzip.compress(data, compresslevel=9, mtime=0))
    elif gzip.decompress(OUT.read_bytes()) != data:
        raise SystemExit("Matched bridge phase records differ from replay")
    print("Verified source-matched neutral calibration and metered residual replay.")


if __name__ == "__main__":
    main()
