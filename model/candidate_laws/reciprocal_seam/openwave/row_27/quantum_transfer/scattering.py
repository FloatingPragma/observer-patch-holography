"""Read a remote complex transfer across a coherently exchanged middle stock."""

import argparse
from dataclasses import dataclass
from hashlib import sha256
import json
from math import asin, ceil, floor, log, sqrt
from pathlib import Path

import numpy as np

from ....electric import swap_term
from ....observer_tests.photon.charge_loop_quantum import measure as sender


HERE = Path(__file__).resolve().parent
CONTACT = (1557806904, 1557806884)
# This is a binomial simulation of repeated replicas. One aggregate draw
# records a bank. The exposure resolves a ten-part-per-million fringe change.
LAUNCHES = 2**51
WAITS = (13, 19)
PREPARATIONS = ("vacuum", "odd")
SOURCES = ("parked", "which_word", "coherent")
MARKS = ("idle", "forward", "backward")
REPEATS = (1, 3)
# Total sign, two word-resolved signs, two conditional signs and home fraction.
FAMILY = 2 * len(WAITS) * len(PREPARATIONS) * len(SOURCES) * len(MARKS) * len(REPEATS) * 6
SCALE = 10**9
PROBABILITY_GRID = 2**32


@dataclass
class PathTerm:
    word: int
    pointer: int
    field: np.ndarray
    amplitude: complex


def shift(field, increment):
    """D(v)|a> including the central phase on an interfering path."""
    return field + increment, np.exp(1j * np.vdot(field, increment).imag)


def inner(left, right):
    return np.exp(-0.5 * np.linalg.norm(left - right)**2 + 1j * np.vdot(left, right).imag)


class Bench:
    def __init__(self):
        room, _, (forward, backward, probe), _ = sender.setup()
        self.room = room
        chart = sender.load_chart()
        branch = next(b for b in sender.prepare(chart, False) if b.stocks[sender.METER] == 5)
        a, b = CONTACT
        assert (branch.stocks[a], branch.stocks[b]) == (1, 0)
        assert not {a, b}.intersection(chart.faces[0])
        self.edge = np.zeros(len(chart.edges))
        term = swap_term(branch.stocks[a], branch.stocks[b])
        assert (term.left, term.right, term.amplitude) == (0, 1, 1)
        self.edge[chart.edges.index(tuple(sorted(CONTACT)))] = term.flux * (1 if a < b else -1)
        transverse = np.linalg.solve(room.K, room.C.T)
        gradient = np.eye(len(chart.edges)) - room.C @ transverse
        self.kick = room.coords(transverse @ self.edge, np.zeros(3))
        long_jump = gradient @ self.edge
        blank_flux = np.array([float(branch.field.read(*e)) for e in chart.edges])
        g = gradient @ blank_flux
        self.detuning = sender.H / (2 * sender.KAPPA) * (2 * g @ long_jump + long_jump @ long_jump)
        loops = [sender.spaced(p, 7) for p in (forward, backward, probe)]
        self.launch = {key: room.history(v) for key, v in zip(("forward", "backward"), loops)}
        self.launch["idle"] = np.zeros(3, dtype=complex)
        self.mark_time = len(loops[0])
        self.odd = (self.launch["forward"] - self.launch["backward"]) / 2
        # The c5 ground precedes the birth. Propagate its actual birth
        # displacement over the parked or coherently wound preparation.
        birth = room.coords(transverse @ blank_flux, np.zeros(3))
        shared = room.phase**self.mark_time * birth
        self.background = {"vacuum": shared, "odd": shared + (self.launch["forward"] + self.launch["backward"]) / 2}
        gap = [np.zeros(len(chart.edges))] * 4
        self.probe = {}
        for repeats in (1, 3):
            route = loops[2] if repeats == 1 else loops[2] + gap + loops[2] + gap + loops[2]
            beta = room.history(route) * room.phase.conjugate()**len(route)
            # The fixed analyser subtracts the winding's self phase and
            # its phase on the original longitudinal charge distribution.
            cumulative = np.cumsum(route, axis=0)
            long_phase = -sender.H / sender.KAPPA * (cumulative @ long_jump).sum()
            np.testing.assert_allclose(gradient @ cumulative[-1], 0, atol=1e-14)
            self.probe[repeats] = beta, long_phase

    def prepared(self, preparation, mark):
        if preparation == "odd":
            s = np.vdot(self.odd, self.odd).real
            amplitude = 1 / sqrt(-2 * np.expm1(-2 * s))
            pairs = [(self.odd, amplitude), (-self.odd, -amplitude)]
        elif preparation == "vacuum":
            pairs = [(np.zeros(3), 1.)]
        else:
            raise ValueError(preparation)
        terms = []
        for field, weight in pairs:
            prepared, reference = shift(field, self.background[preparation])
            displaced, phase = shift(self.room.phase**self.mark_time * prepared, self.launch[mark])
            terms.append(PathTerm(0, 0, displaced, weight * reference * phase))
        return terms

    def pulse(self, terms, marked=False):
        out = []
        for p in terms:
            out.append(PathTerm(p.word, p.word if marked else p.pointer,
                                p.field, p.amplitude / sqrt(2)))
            field, phase = shift(p.field, (1 - 2 * p.word) * self.kick)
            out.append(PathTerm(1 - p.word, 1 - p.word if marked else p.pointer,
                                field, 1j * phase * p.amplitude / sqrt(2)))
        return out

    def experiment(self, prep, mark, wait, source, repeats=3, *, keep_copy=False):
        """Return material-word probabilities and unconditioned Ramsey moments by word."""
        if source not in SOURCES:
            raise ValueError(source)
        terms = self.prepared(prep, mark)
        if source != "parked":
            terms = self.pulse(terms, marked=source == "which_word")
        for p in terms:
            p.field = self.room.phase**wait * p.field
            p.amplitude *= np.exp(-1j * p.word * wait * self.detuning)
        if source != "parked":
            terms = self.pulse(terms)
        beta, phase1 = self.probe[repeats]
        prob = np.zeros((2, 2), dtype=complex)
        fringe = np.zeros((2, 2), dtype=complex)
        for r in terms:
            moved, weyl = shift(r.field, beta)
            for l in terms:
                if r.word == l.word and r.pointer == l.pointer:
                    weight = l.amplitude.conjugate() * r.amplitude
                    prob[r.pointer, r.word] += weight * inner(l.field, r.field)
                    fringe[r.pointer, r.word] += weight * inner(l.field, moved) * weyl * np.exp(1j * phase1 * r.word)
        np.testing.assert_allclose(prob.imag, 0, atol=3e-14)
        np.testing.assert_allclose(prob.sum(), 1, atol=8e-14)
        assert (np.abs(fringe) <= prob.real + 1e-13).all()
        return (prob.real, fringe) if keep_copy else (prob.real.sum(axis=0), fringe.sum(axis=0))


def acquire_bank(prep, herald, probabilities_by_copy, fringe_by_copy, label, copied):
    seed = int.from_bytes(sha256(label.encode("ascii")).digest()[:16], "big")
    rng = np.random.default_rng(seed)

    def binomial(n, rate):
        assert -2e-13 < rate < 1 + 2e-13
        # A fixed probability grid for the virtual electronics and sampler.
        # Its error is included in every confidence interval.
        chance = round(float(np.clip(rate, 0, 1)) * PROBABILITY_GRID) / PROBABILITY_GRID
        return int(rng.binomial(n, chance))

    probabilities = probabilities_by_copy.sum(axis=0)
    result = []
    for sign_by_copy in (fringe_by_copy.real, fringe_by_copy.imag):
        quadrature = sign_by_copy.sum(axis=0)
        accepted = binomial(LAUNCHES, herald) if prep == "odd" else LAUNCHES
        home = binomial(accepted, probabilities[0])
        word_counts = [home, accepted - home]
        positive = [
            binomial(n, (1 + signal / p) / 2) if n else 0
            for n, p, signal in zip(word_counts, probabilities, quadrature, strict=True)
        ]
        bank = {"heralded": accepted, "by_word": word_counts, "positive_by_word": positive}
        if copied:
            # Resolve the original midpoint pointer inside each recorded
            # (final word, sign) category. Its complement gives the away copy.
            copy_home = []
            copy_positive = []
            for m, (total, plus) in enumerate(zip(word_counts, positive, strict=True)):
                pos = (probabilities_by_copy[0, m] + sign_by_copy[0, m]) / (probabilities[m] + quadrature[m])
                neg = (probabilities_by_copy[0, m] - sign_by_copy[0, m]) / (probabilities[m] - quadrature[m])
                plus_home = binomial(plus, pos)
                copy_positive.append(plus_home)
                copy_home.append(plus_home + binomial(total - plus, neg))
            bank["copy_home_by_word"] = copy_home
            bank["copy_home_positive_by_word"] = copy_positive
        result.append(bank)
    return result


def observed(banks, word=None, *, joint=False):
    """Complex sign estimate and a simultaneous confidence-disk radius."""
    coords = []
    errors = []
    for bank in banks:
        counts = bank["by_word"]
        positive = bank["positive_by_word"]
        signed = 2 * sum(positive) - sum(counts) if word is None else 2 * positive[word] - counts[word]
        n = bank["heralded"] if word is None or joint else counts[word]
        if not n:
            return None
        coords.append(signed / n)
        errors.append(sqrt(2 * log(2 * FAMILY / 0.01) / n) + 4 / PROBABILITY_GRID)
    return complex(*coords), np.hypot(*errors)


def transfer(zero, mark):
    if zero is None or mark is None:
        return None
    z0, r0 = zero
    z1, r1 = mark
    if abs(z0) <= r0 or abs(z1) <= r1:
        return None
    phase = np.angle(z1 / z0)
    delta = asin(r0 / abs(z0)) + asin(r1 / abs(z1))
    return {
        "modulus_billionths": [
            floor(SCALE * (abs(z1) - r1) / (abs(z0) + r0)),
            ceil(SCALE * (abs(z1) + r1) / (abs(z0) - r0)),
        ],
        # An interval on the circle. The endpoints may cross the chosen cut.
        "phase_nanoradians": [floor(SCALE * (phase - delta)), ceil(SCALE * (phase + delta))],
    }


def panel_key(prep, n, repeats, source, mark):
    return f"{prep}/{n}/{repeats}/{source}/{mark}"


def backward_forecasts(bench, records):
    results = {}
    for prep in PREPARATIONS:
        for n in WAITS:
            rotate = bench.room.phase**n
            separation = (rotate - 1) * bench.kick
            angles = {m: 2 * np.vdot(rotate * bench.launch[m], separation).imag
                      for m in ("forward", "backward")}
            f, b = angles["forward"], angles["backward"]
            assert abs(np.sin(f)) > 1e-3
            relative = np.sin(b) / np.sin(f)
            idle = np.cos(b) - relative * np.cos(f)
            for repeats in REPEATS:
                beta = bench.probe[repeats][0]
                phases = {m: np.exp(2j * np.vdot(rotate * bench.launch[m], beta).imag) for m in MARKS}
                settings = [
                    ("which_word", "idle", 1 - idle - relative),
                    ("coherent", "idle", idle),
                    ("coherent", "forward", relative / phases["forward"]),
                ]
                key = panel_key(prep, n, repeats, "coherent", "backward")
                results[key] = {}
                for label, word in (("total", None), ("home", 0), ("away", 1)):
                    forecast = 0j
                    radius = 0.
                    for source, mark, weight in settings:
                        learn = records[panel_key(prep, n, repeats, source, mark)]
                        z, r = observed(learn, word, joint=True)
                        forecast += weight * z
                        radius += abs(weight) * r
                    forecast *= phases["backward"]
                    radius += 1e-10
                    held, held_r = observed(records[key], word, joint=True)
                    assert abs(held - forecast) <= radius + held_r
                    results[key][label] = {
                        "forecast_complex_billionths": [round(SCALE * forecast.real), round(SCALE * forecast.imag)],
                        "forecast_radius_billionths": ceil(SCALE * radius) + 1,
                        "held_complex_billionths": [round(SCALE * held.real), round(SCALE * held.imag)],
                        "held_radius_billionths": ceil(SCALE * held_r) + 1,
                    }
    return results


def run():
    bench = Bench()
    herald = -np.expm1(-2 * np.vdot(bench.odd, bench.odd).real) / 2
    records = {}
    born = {}
    summary = {}
    for prep in PREPARATIONS:
        for n in WAITS:
            for repeats in REPEATS:
                for source in SOURCES:
                    laws = {}
                    for mark in MARKS:
                        key = panel_key(prep, n, repeats, source, mark)
                        p, z = bench.experiment(prep, mark, n, source, repeats, keep_copy=True)
                        # Marginalize the intermediate copy, retaining both final words.
                        # The complementary signs follow from each word's probability.
                        words, signs = p.sum(axis=0), z.sum(axis=0)
                        born[key] = [round(SCALE * value) for value in (
                            words[0], *((words + signs.real) / 2), *((words + signs.imag) / 2)
                        )]
                        records[key] = acquire_bank(prep, herald, p, z, key, source == "which_word")
                        laws[mark] = z.sum()
                        if mark == "idle":
                            continue
                        idle = records[panel_key(prep, n, repeats, source, "idle")]
                        summary[key] = {
                            k: transfer(observed(idle, w), observed(records[key], w))
                            for k, w in (("all", None), ("home", 0), ("away", 1))
                        }
                        band = summary[key]["all"]["modulus_billionths"]
                        assert band[0] <= SCALE * abs(laws[mark] / laws["idle"]) <= band[1]
                        if source != "coherent":
                            beta = bench.probe[repeats][0]
                            cross = np.vdot(bench.room.phase**n * bench.launch[mark], beta)
                            np.testing.assert_allclose(laws[mark] / laws["idle"], np.exp(2j * cross.imag),
                                                       atol=2e-13, rtol=0)
    manifest = HERE.parents[2] / "runs" / "level202-r7904" / "manifest.json"
    manifest_hash = sha256(manifest.read_bytes()).hexdigest()
    assert manifest_hash == json.loads(sender.WIRING.read_bytes())["manifestSHA256"]
    return {
        "manifest_sha256": manifest_hash,
        "wiring_sha256": sha256(sender.WIRING.read_bytes()).hexdigest(),
        "launches_per_quadrature": LAUNCHES, "simultaneous_99_percent_scalar_budget": FAMILY,
        "probability_grid_denominator": PROBABILITY_GRID,
        "contact_colour_then_vacancy": list(CONTACT), "receiver": sender.METER, "sender": sender.SOURCE,
        "receiver_quadrature_order": ["real", "imaginary"],
        "computed_probability_columns": ["home", "home_and_X_plus", "away_and_X_plus",
                                         "home_and_Y_plus", "away_and_Y_plus"],
        "computed_joint_probabilities_billionths": born,
        "banks": records, "marked_over_idle": summary,
        "held_backward": backward_forecasts(bench, records),
    }


def verify_replay(acquired, deposited):
    """Check the complete observer banks and all quantities derived from them."""
    # Two seeded acquisitions differ in one positive sign in each of two banks.
    # Identify the complete tables so a missing or altered count cannot pass.
    def canonical(value):
        return json.dumps(value, sort_keys=True, separators=(",", ":")).encode()

    known = {
        "9b6be732f9d4e677827f2ffa7760a5494cd4e4fde39080bbe7839d9c51be3324",  # deposited
        "d9f0c770431b6901e16c4d6bbada6d900aedba78f268fe72c0f693507a24724e",  # macOS arm64
    }
    tables = {sha256(canonical(record["banks"])).hexdigest() for record in (acquired, deposited)}
    inferences = [canonical({k: v for k, v in record.items() if k != "banks"})
                  for record in (acquired, deposited)]
    if (len(tables) != 1 and tables != known) or inferences[0] != inferences[1]:
        raise ValueError("Material-scattering replay differs from the archived count banks or inference")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "scattering.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    else:
        verify_replay(result, json.loads(path.read_bytes()))
