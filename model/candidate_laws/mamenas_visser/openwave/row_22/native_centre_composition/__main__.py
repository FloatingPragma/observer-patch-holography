"""Test reordered native words and commutators with complete sharp work records."""

import argparse
from dataclasses import dataclass
from decimal import Decimal
from functools import cache, reduce
import gzip
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import digest
from ..exact_centre_echo import __main__ as registered
from ..exact_centre_echo import bounds as iv

HERE = Path(__file__).resolve().parent
OUT = HERE / "records.json.gz"
ECHO, LINK, HOLD, RANGE = (
    registered.echo,
    registered.LINK,
    registered.HOLD,
    registered.RANGE,
)
SEEDS = (228011, 228013)
ROOT = registered.OMEGA
ORDERS = {
    "half_order_swap": ("B", "A"),
    "return_commutator": ("A", "B", "A†", "B†"),
}


@dataclass(frozen=True)
class Word:
    centre: tuple
    radius: Decimal

    def then(self, other):
        gate = iv.with_error(other.centre, other.radius)
        return Word(*iv.advance(gate, self.centre, self.radius))

    def adjoint(self):
        return Word(tuple(zip(*self.centre, strict=True)), self.radius)

    def diagonal(self, axis):
        return [
            j.to_grid()
            for j in iv.diagonal(iv.with_error(self.centre, self.radius), axis)
        ]


PARKED = Word(iv.IDENTITY, Decimal(0))


def rigorous_prefixes(row, endpoint, dial, start, frames):
    _, events = HOLD.endpoint_turns(row, endpoint, dial, start)
    addresses = LINK.route.archive.law.LABELLING

    @cache
    def gate(a, b, count):
        matrix = iv.rotation(frames[1][a], frames[1][b], count)
        ordinary = LINK.face.sim.rotation(a, b, count)[3:, 3:]
        np.testing.assert_allclose(
            [[float(x.lower) for x in line] for line in matrix], ordinary, atol=ECHO.TOL
        )
        return matrix

    result = [PARKED]
    word = PARKED
    for i, (sweep, bank, mask) in enumerate(events):
        pair = addresses[bank] if bank < 30 else row["gateways"][bank - 30][1]
        count = mask.bit_count()
        if count:
            word = Word(*iv.advance(gate(*pair, count), word.centre, word.radius))
        if i + 1 == len(events) or events[i + 1][0] != sweep:
            result.append(word)
    assert len(result) == 513
    return result


def rigorous_blocks(prefix, whole):
    suffix = prefix.adjoint().then(whole)
    return {
        "A": prefix,
        "B": suffix,
        "A†": prefix.adjoint(),
        "B†": suffix.adjoint(),
    }


def compose_numeric(prefix, full, order):
    suffix = full @ prefix.conj().T
    blocks = {"A": prefix, "B": suffix, "A†": prefix.conj().T, "B†": suffix.conj().T}
    split = len(order) // 2
    a, b = (
        reduce(lambda current, later: later @ current, (blocks[k] for k in half))
        for half in (order[:split], order[split:])
    )
    return b @ a, (a, b)


def families(rigorous, numeric, axis):
    result = {}
    bank = {}
    for key, order in ORDERS.items():
        intervals = []
        records = []
        norm = Decimal(0)
        for t, whole in enumerate(rigorous):
            factors = rigorous_blocks(rigorous[t // 2], whole)
            word = reduce(Word.then, (factors[k] for k in order))
            norm = max(norm, word.radius)
            diagonal = word.diagonal(axis)
            intervals.append(diagonal)
            marked, split = compose_numeric(numeric[t // 2][0], numeric[t][0], order)
            clear, _ = compose_numeric(numeric[t // 2][1], numeric[t][1], order)
            re, im, axis_component = [sum(x) / (2 * iv.GRID) for x in diagonal]
            np.testing.assert_allclose(
                [re + 1j * im, axis_component], marked.diagonal()[:2], atol=2e-11
            )
            records.append((marked, clear, split, [numeric[t // 2][2], numeric[t][2]]))
        result[key] = {
            "diagonal_intervals": intervals,
            "operator_error_bound": str(norm),
        }
        bank[key] = records
    return result, bank


def choices(moved, home):
    def diag(archive):
        return np.array([z[0][0, 0] * z[0][1, 1] for z in archive])

    paired = np.outer(diag(moved), diag(home))
    ready = abs(paired) ** 2
    phase = np.ones_like(paired)
    np.divide(paired, paired.conjugate(), out=phase, where=ready >= 0.04)
    plus, minus = abs(phase - ROOT), abs(phase - ROOT.conjugate())
    best = np.minimum(plus, minus)
    picks = []
    for minimum_gap in (0, 3e-5):
        eligible = (ready >= 0.04) & (best >= minimum_gap)
        assert eligible.any()
        u, v = np.unravel_index(np.where(eligible, best, np.inf).argmin(), best.shape)
        picks.append(
            {
                "moved": int(u),
                "home": int(v),
                "root": 1 if plus[u, v] < minus[u, v] else -1,
                "common_phase": float(np.angle(phase[u, v])),
                "root_chord": float(best[u, v]),
                "all_zero_weight": float(ready[u, v]),
            }
        )
    return picks


def cyclic_address_phase(root):
    # A supplied cyclic address register, independent of material sector.
    chi = (ROOT ** (-root * np.arange(3))) / np.sqrt(3)
    moved = np.roll(chi, 1)
    np.testing.assert_allclose(moved, ROOT**root * chi, atol=ECHO.TOL)
    np.testing.assert_allclose(np.roll(chi, 3), chi, atol=ECHO.TOL)
    return np.vdot(chi, moved)


def generate_panel(moved, home, selection, enroll, route, family):
    u = moved[selection["moved"]]
    v = home[selection["home"]]
    pair = (u[0], v[0])
    first, second = tuple(zip(u[2], v[2], strict=True))
    forward, inverse = ECHO.finished(pair), ECHO.finished(ECHO.adjoints(pair))
    clear_pair = u[1], v[1]
    clear, clear_inverse = (
        ECHO.finished(clear_pair),
        ECHO.finished(ECHO.adjoints(clear_pair)),
    )
    rail = cyclic_address_phase(selection["root"])
    lamps = {
        "forward": ECHO.lamps(forward, inverse, ECHO.ANALYZERS),
        "protected": ECHO.lamps(forward.copy(), inverse, ECHO.ANALYZERS),
        "same_drive": ECHO.lamps(forward, forward.copy(), ECHO.ANALYZERS),
        "clear": ECHO.lamps(clear, clear_inverse, ECHO.ANALYZERS),
        "cyclic_marked_reference": ECHO.lamps(rail * inverse, inverse, ECHO.ANALYZERS),
        "cyclic_clear_reference": ECHO.lamps(
            rail * clear_inverse, clear_inverse, ECHO.ANALYZERS
        ),
        "park_marked_reference": ECHO.lamps(inverse, inverse, ECHO.ANALYZERS),
        "park_clear_reference": ECHO.lamps(
            clear_inverse, clear_inverse, ECHO.ANALYZERS
        ),
    }
    for source in ("marked", "clear"):
        np.testing.assert_allclose(
            lamps[f"cyclic_{source}_reference"].sum(axis=1),
            lamps[f"park_{source}_reference"].sum(axis=1),
            atol=ECHO.TOL,
        )
    active = ECHO.middle(first, second)
    reversed_ = ECHO.middle(ECHO.adjoints(second), ECHO.adjoints(first))
    np.testing.assert_allclose(active.sum(axis=1), forward, atol=ECHO.TOL)
    np.testing.assert_allclose(reversed_.sum(axis=1), inverse, atol=ECHO.TOL)
    for a, b, t in zip(first, second, pair, strict=True):
        np.testing.assert_allclose(
            ECHO.WORK.lift(b) @ ECHO.WORK.lift(a), ECHO.WORK.lift(t), atol=ECHO.TOL
        )
    ready = np.array(
        [np.flatnonzero(np.all(ECHO.RUNGS == x, axis=1))[0] for x in ECHO.INPUTS]
    )
    f, g = active[np.arange(2), :, ready], reversed_[np.arange(2), :, ready]
    np.testing.assert_allclose(f, g.conjugate(), atol=ECHO.TOL)
    expected_copy = complex(np.sum(f * f) / np.sum(abs(f) ** 2))
    copied = ECHO.lamps(active, reversed_, (1, -1j))
    states = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, route, family])
        states.append(
            {
                "final": {
                    k: registered.sample(rng, table, enroll)
                    for k, table in lamps.items()
                },
                "midpoint_copied": registered.sample(rng, copied, enroll),
            }
        )
    return {
        "ready_rung_indices": ready.tolist(),
        "copied_forecast": [expected_copy.real, expected_copy.imag],
        "preceding_word_hashes": [u[3], v[3]],
        "stations": states,
    }


def run():
    setting, settings, frames, _, _ = LINK.route.booking_records()
    dial, _, garage, meter, prep = LINK.clock_and_bookings(setting, settings)
    _, _, admission = LINK.enrolled_link(prep)
    base = LINK.booking(
        np.outer(LINK.I3[0], LINK.I3[1]), (0, 1), -1, prep[-1]
    ) / np.sqrt(admission)
    ECHO.WORK.transport.verify_herald(base[..., None], garage, meter)
    _, home, near, far, start, booking = RANGE.enrolled_graph(setting)
    RANGE.certify_move((near[1], far[1]))
    archive = LINK.route.archive.RECEIPT
    owners = {
        int(x["owner"]): x
        for x in json.loads(gzip.decompress(archive.read_bytes()))["excerpts"]
    }
    geometry = registered.geometry()
    axis = registered.calibration(geometry, settings, dial)
    ledger, analysed = {}, {}
    for name, (owner, endpoint) in (("home", home), ("2", near), ("3", far)):
        row = owners[owner]
        ledger[name], analysed[name] = families(
            rigorous_prefixes(row, endpoint, dial, start, geometry),
            ECHO.all_words(row, endpoint, dial, start),
            axis,
        )
    comparisons = {}
    for route, site in enumerate(("2", "3")):
        booking_law = HOLD.prefix(
            setting, settings, frames, dial, 1 if route == 0 else 1 - 0.5**RANGE.CAP
        )
        reports = {}
        for f, name in enumerate(ORDERS):
            chosen, sampled = choices(analysed[site][name], analysed["home"][name])
            certificate = registered.exclude(
                ledger[site][name]["diagonal_intervals"],
                ledger["home"][name]["diagonal_intervals"],
            )
            reports[name] = {
                "closest": chosen,
                "sampled": sampled,
                "lowest_signed_residual": certificate,
                **generate_panel(
                    analysed[site][name],
                    analysed["home"][name],
                    sampled,
                    booking_law,
                    route,
                    f,
                ),
            }
        comparisons[site] = reports
    return {
        "protocol_sha256": digest(HERE / "DESIGN.md"),
        "preceding_prefix_receipt_sha256": digest(registered.OUT),
        "archive_sha256": digest(archive),
        "starts_per_fill": registered.STARTS,
        "start_sweep": start,
        "booking": booking,
        "grid": iv.GRID,
        "input_rungs": ECHO.INPUTS.tolist(),
        "rung_words": ECHO.RUNGS.tolist(),
        "orders": ORDERS,
        "word_bounds": ledger,
        "comparisons": comparisons,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    payload = (
        json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        OUT.write_bytes(gzip.compress(payload, compresslevel=9, mtime=0))
    elif gzip.decompress(OUT.read_bytes()) != payload:
        raise SystemExit("Reordered and commutator work receipts differ")
    print("Verified the two exact composition exclusions and work-count controls.")


if __name__ == "__main__":
    main()
