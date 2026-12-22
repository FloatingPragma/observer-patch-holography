"""Compute tandem charged-absorber records on a retained decay reservoir."""

from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate
from model.experiments.mamenas_visser_family_measurements.family_hypotheses.charged_leptons import (
    __main__ as source,
    detector,
)
from ...clock_readout import run_cli

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
CHARTS = ("L12", "L13")
LOW, MIDDLE = 1, 2
SEEDS = (904271, 904272)
SHOTS = 524288
DESIGN_SHA = "0a7be6e8f50fd234ae4c8cd58fae1eedbccd37ad33ded75e2a119136da319d8a"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


class Service:
    """One original passive vertex, or its explicitly broadened receiver control."""

    def __init__(self, returns, menu, tolerance=0.0):
        self.returns = returns
        self.menu = menu
        energies = detector.energies(returns)
        edges = defaultdict(set)
        for high, low in product(range(3), repeat=2):
            gap = energies[high] - energies[low]
            if gap <= 0:
                continue
            for mode in np.flatnonzero(abs(menu[1:] - gap) <= tolerance) + 1:
                a, b = (high, 0), (low, int(mode))
                edges[a].add(b)
                edges[b].add(a)
        self.edges = edges

    @lru_cache(maxsize=512)
    def outcomes(self, tag, mode, exposure):
        """Accepted/refused tag and bath marginals, including every loss tick."""
        start = (tag, mode)
        reached, todo = {start}, [start]
        while todo:
            for other in self.edges[todo.pop()]:
                if other not in reached:
                    reached.add(other)
                    todo.append(other)
        channels = sorted(reached)
        # Measuring the charged tag leaves a single bath mode in every accepted
        # branch used here. A multi-mode branch would require coherent propagation.
        if len({q for q, _ in channels}) != len(channels):
            raise ValueError("unresolved coherent bath output for one charged tag")
        n = len(channels)
        coupling = detector.G / np.sqrt(len(self.menu) - 1)
        h = np.array([[coupling if b in self.edges[a] else 0.0 for b in channels]
                      for a in channels])
        free = np.array([self.returns[q] * np.exp(-1j * self.menu[b] / detector.MESH)
                         for q, b in channels])
        step = expm(-1j * h / detector.MESH) * free
        # vec(T rho T*) = (conj(T) tensor T) vec(rho), column-major.
        # The lower block accumulates the first refusal, retaining its local tag.
        lift = np.zeros((n*n+n, n*n+n), dtype=complex)
        lift[:n*n, :n*n] = np.kron(step.conj(), step)
        diagonal = np.arange(n) * (n + 1)
        lift[n*n + np.arange(n), diagonal] = np.maximum(0.0, 1 - abs(free)**2)
        lift[n*n:, n*n:] = np.eye(n)
        initial = channels.index(start)
        column = np.linalg.matrix_power(lift, exposure * detector.MESH)[:, diagonal[initial]]
        weights = np.r_[column[diagonal], column[n*n:]]
        if np.max(abs(weights.imag)) > 1e-10 or np.min(weights.real) < -2e-10:
            raise ArithmeticError("invalid probability in the positive instrument")
        if abs(weights.real.sum() - 1) > 2e-9:
            raise ArithmeticError("local refusal accounting lost probability")
        return {(flag, q, b): max(0.0, float(p.real))
                for (flag, (q, b)), p in zip(product(("K", "R"), channels), weights, strict=True)}


def transcripts(donor, receivers, line, exposure, arm):
    """The tag is read at each visit. The bath stays on its socket until the final read."""
    starts = LOW if arm == "cold" else MIDDLE
    partial = {((), 0, True): 1.0}
    for stage, (service, initial_tag) in enumerate(zip((donor, *receivers),
                                                       (starts, LOW, LOW), strict=True)):
        following = defaultdict(float)
        for (tape, incoming, live), mass in partial.items():
            if not live:
                following[tape + ("-",), incoming, False] += mass
                continue
            if stage == 1 and arm == "erase":
                incoming = 0
            if stage == 2 and arm == "reload":
                incoming = line
            for (flag, q, outgoing), probability in service.outcomes(initial_tag, incoming, exposure).items():
                if probability > 0.0:
                    following[tape + (flag + str(q),), outgoing, flag == "K"] += mass * probability
        partial = following
    return {" ".join((*tape, str(mode))): p for (tape, mode, _), p in sorted(partial.items())}


EVENTS = {
    "source_accepted_low_tag": lambda t: t[0] == "K1",
    "first_up": lambda t: t[1] == "K2",
    "second_up": lambda t: t[2] == "K2",
    "both_up": lambda t: t[1:3] == ["K2", "K2"],
    "first_or_second_up": lambda t: "K2" in t[1:3],
    "up_with_reservoir_left": lambda t: "K2" in t[1:3] and t[3] != "0",
    "refused_any_stage": lambda t: any(x.startswith("R") for x in t[:3]),
}


def interval(hits):
    tail = 0.01 / (2 * 1024)
    lower = float(beta.ppf(tail, hits, SHOTS-hits+1)) if hits else 0.0
    upper = float(beta.isf(tail, hits+1, SHOTS-hits)) if hits < SHOTS else 1.0
    return [lower, upper]


def summarize(distribution, rngs):
    keys = sorted(distribution)
    probs = np.array([distribution[k] for k in keys])
    if abs(probs.sum() - 1) > 5e-9:
        raise ArithmeticError("total transcript probability")
    probs /= probs.sum()  # trace-roundoff correction bounded above
    # Quantization of the cumulative probabilities makes draws stable across BLAS.
    cdf = np.r_[0.0, np.round(np.cumsum(probs), 12)]
    cdf[-1] = 1.0
    counts = [rng.multinomial(SHOTS, np.diff(cdf)) for rng in rngs]
    events = {}
    for name, condition in EVENTS.items():
        where = [i for i, key in enumerate(keys) if condition(key.split())]
        probability = float(sum(probs[i] for i in where))
        hits = [int(bank[where].sum()) for bank in counts]
        bounds = [interval(k) for k in hits]
        if not all(lo-1e-12 <= probability <= hi+1e-12 for lo, hi in bounds):
            raise ArithmeticError(f"sampler check failed on {name}")
        events[name] = {"p": probability, "draws": hits, "interval_99": bounds}
    return {"transcripts": keys, "probabilities": probs.tolist(),
            "draws_A_B": [c.tolist() for c in counts], "events": events}


def calibrations(archive, lines):
    all_charts = archive["readings"]
    comparisons = {}
    for chart in CHARTS:
        other = next(k for k in CHARTS if k != chart)
        stations = all_charts[chart]["stations"]
        results = []
        for i, lab in enumerate(stations):
            peers = {key: all_charts[key]["stations"][i] for key in CHARTS}
            if any(s["order"] != [1, 2, 0] for s in peers.values()):
                raise ValueError("charged clock levels unresolved")
            if peers[chart]["accepted_clock_opportunities"] != peers[other]["accepted_clock_opportunities"]:
                raise ValueError("charts do not share their lab's accepted reference tape")
            def standing_gap(s):
                high, low = [s["standing"][q]["interval"] for q in (MIDDLE, LOW)]
                return [high[0]-low[1], high[1]-low[0]]
            gaps = {k: standing_gap(s) for k, s in peers.items()}
            def mode_interval(s, mode):
                return s["long_neutral_pilot"]["short_and_long_neutral_intervals"][mode-1]
            # The grid has two middle lines. Use mode 129 (zero-based grid entry 128).
            shared = [mode_interval(s, 129) for s in peers.values()]
            common = [max(v[0] for v in shared), min(v[1] for v in shared)]
            nominal = all_charts[chart]["neutral_menu_including_vacuum"][129]
            if not common[0] <= nominal <= common[1]:
                raise ValueError("overlap clocks lost their common reference")
            energy = mode_interval(lab, lines[chart])
            matched = [max(energy[0], gaps[chart][0]), min(energy[1], gaps[chart][1])]
            if matched[0] > matched[1]:
                raise ValueError("donor spectral line misses its own charged clock")
            detuning_lower = max(matched[0]-gaps[other][1], gaps[other][0]-matched[1])
            min_deposit_margin = 2*min(v[0] for v in gaps.values())-matched[1]
            if min(detuning_lower, min_deposit_margin) <= 0:
                raise ValueError("clock intervals do not certify separation and the two-probe exclusion")
            results.append({"shared_reference_interval": common,
                            "charged_gaps": gaps, "line_interval": energy,
                            "conserving_donor_interval": matched,
                            "crossed_gap_minimum_separation": detuning_lower,
                            "two_up_excess_over_donor_lower": min_deposit_margin})
        comparisons[chart] = results
    return comparisons


def run():
    """Replay original source words and compute every registered tandem transcript."""
    if digest(HERE / "DESIGN.md") != DESIGN_SHA:
        raise ValueError("design differs from the frozen protocol")
    archive_path = source.HERE / "results.json"
    archive = json.loads(archive_path.read_bytes())
    if digest(source.PRIOR) != archive["cyclic_sha256"]:
        raise ValueError("source archive does not cite this charged return")
    returns = source.source_words(json.loads(source.PRIOR.read_bytes()))
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    panels, lines = {}, {}
    for chart in CHARTS:
        other = next(k for k in CHARTS if k != chart)
        menu, _ = detector.mode_menu(returns[chart], source.source.OMEGA, True)
        services = {k: Service(returns[k], menu) for k in CHARTS}
        donor = services[chart]
        products = donor.edges[MIDDLE, 0]
        if len(products) != 1 or next(iter(products))[0] != LOW:
            raise ValueError("the cold middle donor has a different connected product")
        line = next(iter(products))[1]
        lines[chart] = line
        broadened = Service(returns[other], menu, 1/8192)
        arrangements = [(a, b, 192, "retained") for a, b in product(CHARTS, repeat=2)]
        arrangements += [(chart, chart, t, "retained") for t in (96, 384)]
        arrangements += [(chart, chart, 192, arm) for arm in ("cold", "erase", "reload")]
        arrangements += [(other, other, 192, "broadened")]
        for a, b, t, arm in arrangements:
            receivers = (broadened, broadened) if arm == "broadened" else (services[a], services[b])
            joint = summarize(transcripts(donor, receivers, line, t, arm), rngs)
            panels[f"{chart}/{a}/{b}/{t}/{arm}"] = joint
            p = {e: value["p"] for e, value in joint["events"].items()}
            if arm == "retained" and (p["both_up"] or p["up_with_reservoir_left"]):
                raise ArithmeticError("two paid deposits or unresolved leftover")
            if t == 192 and arm == "retained":
                for receiver, event in ((a, "first_up"), (b, "second_up")):
                    if (receiver == chart and p[event] <= 0.01) or (receiver != chart and p[event]):
                        raise ArithmeticError("receiver selectivity changed")
            if arm in {"cold", "erase"} and p["first_or_second_up"]:
                raise ArithmeticError("vacuum raised a receiver")
            if arm == "reload" and p["both_up"] <= 0.001:
                raise ArithmeticError("double-deposit sensitivity failed")
            if arm == "broadened" and min(p["first_up"], p["second_up"]) <= 0.01:
                raise ArithmeticError("the changed receiver rule did not recover crossed absorption")
    inputs = [HERE / "DESIGN.md", HERE / "__main__.py", Path(candidate.__file__),
              Path(source.__file__), Path(detector.__file__), archive_path, source.PRIOR,
              Path(source.cyclic.__file__), Path(source.source.__file__), source.cyclic.CENSUS]
    return {"schema": "oph.mv.same_reservoir_calorimetry.v1",
            "source_and_code_sha256": {str(p.relative_to(ROOT)): digest(p) for p in inputs},
            "execution": "Finite channel computation and seeded multinomial draws, with inherited simulated calibration records.",
            "shots_per_bank": SHOTS, "pcg64_seeds": SEEDS, "line_by_chart": lines,
            "calibration": calibrations(archive, lines),
            "summary": {k: {e: v["p"] for e, v in panel["events"].items()} for k, panel in panels.items()},
            "panels": panels}


if __name__ == "__main__":
    run_cli(__file__, run)
