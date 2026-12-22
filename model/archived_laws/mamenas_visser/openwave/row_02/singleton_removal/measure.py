"""Read both material registers and two cold stores on native sphere singletons."""

import argparse
import gzip
import hashlib
import json
import math
from functools import cache
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_04.sphere_coincidence import measure as sphere


HERE = Path(__file__).resolve().parent
ARCHIVE = sphere.HERE / "formation.json.gz"
SEEDS = (437201, 437207)
STARTS = 2**20
COUNTS_SHA256 = "c02a4f7dc38e6fff8baee02a4989966b79ecceca9594c9f703f65ae91e369742"
# First comparison sign, address exchange, clear-stock rung, first tap sign and
# store rung, second tap sign and store rung, final marked rung.
SHAPE = (2, 2, 3, 2, 3, 2, 3, 3)
ARMS = (
    ("native", "raw"), ("native", "cold"), ("native", "upper"),
    ("no_commutator", "cold"),
)


@cache
def instrument(edge, member):
    s = law.CONTRAST_RANGE[1]
    gamma, delta = law.cell_seam_terms(edge)
    h = -law.THETA * (1j * s * gamma + s**2 * delta)
    rails = []
    for sector in (0, 1):
        sl = slice(3 * sector, 3 * sector + 3)
        values, basis = np.linalg.eigh(h[sl, sl])
        if not np.allclose(np.diff(values), np.diff(values)[0], atol=1e-13, rtol=0):
            raise ValueError("unequal frequency spacing")
        rails.append((basis, float(values[1] - values[0])))
    turns = [
        law.seam_unitary((gamma, delta), contrast, commutator=member == "native")
        for contrast in law.CONTRAST_RANGE
    ]
    return rails, turns


def sources(archive):
    for level, region in archive["levels"].items():
        for cell in region["cells"]:
            bits = sphere.clock.rest.sphere.first_word(cell)
            if sum(bits) != 1:
                continue
            port = bits.index(1)
            other = min(q for edge in law.LABELLING if port in edge for q in edge if q != port)
            assert bits[other] == 0
            edge = tuple(sorted((port, other)))
            tape = sphere.clock.rest.sphere.steps(cell)
            def recovered(at, sector):
                return sphere.clock.rest.material(tape, at, sector, law.CONTRAST_RANGE[1])[0][:, 0]
            yield f"{level}/{cell['cell']}/{port}", edge, recovered(port, 1), recovered(other, 0)


def store_branches(mark, cold, basis, turns):
    """Return unnormalized residual marked amplitudes, indexed by sign and store read."""
    pair = np.outer(mark, cold)
    for sign, u in enumerate(turns):
        projected = (pair + (1 - 2 * sign) * pair.T) / 2
        t = u[3:, 3:]
        out = t @ projected @ t.T @ basis.conj()
        for rung in range(3):
            yield sign, rung, out[:, rung]


def outcome_law(edge, mark, clear, member, preparation, marked_offset=0.0):
    rails, turns = instrument(edge, member)
    if marked_offset:
        phase = law.SECTORS[0] + np.exp(-1j * marked_offset) * law.SECTORS[1]
        turns = [phase @ u for u in turns]
    blank_frame, marked_frame = (rail[0] for rail in rails)
    cold = marked_frame[:, 0]
    source = {"raw": mark, "cold": cold, "upper": marked_frame[:, 2]}[preparation]
    # Axes of this first pair follow the source and neighbor regardless of port order.
    pair = np.outer(np.r_[np.zeros(3), source], np.r_[clear, np.zeros(3)])
    prob = np.zeros(SHAPE)
    for sign, u in enumerate(turns):
        after = u @ ((pair + (1 - 2 * sign) * pair.T) / 2) @ u.T
        for moved in (0, 1):
            # Conditional columns are the actual marked amplitudes after reading the clear register.
            selected = after[:3, 3:].T if moved else after[3:, :3]
            by_clear = selected @ blank_frame.conj()
            for j in range(3):
                for a, n, first in store_branches(by_clear[:, j], cold, marked_frame, turns):
                    for b, m, last in store_branches(first, cold, marked_frame, turns):
                        prob[sign, moved, j, a, n, b, m] = abs(marked_frame.conj().T @ last) ** 2
    if abs(prob.sum() - 1) > 2e-12:
        raise ValueError("incomplete instrument")
    return prob / prob.sum()


def check_draws(counts, probabilities):
    # Each marginal is binomial. Bernstein and a union bound cover both
    # replayed datasets, both stations, every arm, source and full joint bin.
    p = probabilities.ravel()
    if counts.shape != p.shape or counts.sum() != STARTS or np.any(counts < 0):
        raise ValueError("invalid joint denominator")
    log_budget = math.log(2 * 2**20 / .01)
    variance = STARTS * p * np.maximum(0, 1-p)
    tolerance = np.sqrt(2 * variance * log_budget) + 2*log_budget/3
    if np.any(abs(counts - STARTS*p) > tolerance):
        raise ValueError("joint counts incompatible with instrument")


def acquire(reference=None):
    raw = ARCHIVE.read_bytes()
    archive = json.loads(gzip.decompress(raw))
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    data = {"source_sha256": hashlib.sha256(raw).hexdigest(), "starts": STARTS,
            "seeds": list(SEEDS), "shape": list(SHAPE), "sources": {}}
    for key, edge, mark, clear in sources(archive):
        rails, _ = instrument(edge, "native")
        row = {"edge": list(edge), "gaps": [round(rail[1], 13) for rail in rails], "banks": {}}
        for member, source in ARMS:
            p = outcome_law(edge, mark, clear, member, source)
            banks = []
            for lab, rng in enumerate(rngs):
                counts = rng.multinomial(STARTS, p.ravel())
                check_draws(counts, p)
                if reference is not None:
                    original = reference["sources"][key]["banks"][f"{member}/{source}"][lab]
                    check_draws(count_vector(original, STARTS), p)
                banks.append({str(i): int(counts[i]) for i in np.flatnonzero(counts)})
            row["banks"][f"{member}/{source}"] = banks
        data["sources"][key] = row
    return data


def count_vector(bank, starts):
    counts = np.zeros(math.prod(SHAPE), dtype=np.int64)
    for i, n in bank.items():
        if not 0 <= int(i) < len(counts) or n < 0 or type(n) is not int:
            raise ValueError("invalid count")
        counts[int(i)] = n
    if counts.sum() != starts:
        raise ValueError("incomplete bank")
    return counts


def read_bank(bank, starts):
    moved = count_vector(bank, starts).reshape(SHAPE)[:, 1]
    # Sum the sign readings and the clear-stock rung after checking the full denominator.
    blank_levels = moved.sum(axis=(0, 2, 3, 4, 5, 6))
    levels = moved.sum(axis=(0, 1, 2, 4))
    n, m, j = np.indices(levels.shape)
    k = int(levels.sum())
    total = n + m + j
    return {
        "departures": k, "retained": starts-k,
        "blank_rung": float(np.arange(3) @ blank_levels / k),
        "stores": float(np.sum((n+m)*levels)/k), "residual": float(np.sum(j*levels)/k),
        "sum": float(np.sum(total*levels)/k),
        "positive": int(levels[total > 0].sum()), "above_two": int(levels[total > 2].sum()),
        "two": int(levels[total == 2].sum()),
    }


def decode(data):
    if (data["shape"] != list(SHAPE) or len(data["sources"]) != 18
            or data["starts"] != STARTS or data["seeds"] != list(SEEDS)):
        raise ValueError("bad instrument or source enrollment")
    native = []
    cold_alternative = []
    departures = []
    width_max = 0.0
    net_loss = []
    for stock in data["sources"].values():
        if set(stock["banks"]) != {f"{member}/{prep}" for member, prep in ARMS}:
            raise ValueError("missing comparison arm")
        for name, banks in stock["banks"].items():
            if len(banks) != 2:
                raise ValueError("missing observer")
            for bank in banks:
                result = read_bank(bank, data["starts"])
                departures.append(result["departures"])
                if name == "native/raw":
                    native.append(result)
                    gap_clear, gap_marked = stock["gaps"]
                    net_loss.append(gap_marked*result["sum"] - gap_clear*result["blank_rung"])
                    width_max = max(width_max, 2*(gap_clear + gap_marked))
                if name == "native/cold" and result["positive"] != 0:
                    raise ValueError("cold control gained energy")
                if name == "native/upper" and result["two"] != result["departures"]:
                    raise ValueError("upper standard lost energy")
                if name == "no_commutator/cold":
                    cold_alternative.append(result["positive"]/result["departures"])
    def span(values):
        values = list(values)
        return [round(min(values), 8), round(max(values), 8)]
    # Conditional on the departure count per fixed bank. The source theorem
    # restricts each native energy sum to 0..2. A union bound covers all
    # primary rung/contrast means on each raw cohort. The 1024 allocation
    # also covers the reported address and changed-law binary proportions.
    radius = 2 * math.sqrt(math.log(2*1024/.01)/(2*min(departures)))
    return {
        "singleton_count": len(data["sources"]), "raw_departures": sum(r["departures"] for r in native),
        "raw_original_starts": len(native)*data["starts"], "raw_collected_mean": span(r["stores"] for r in native),
        "raw_residual_mean": span(r["residual"] for r in native), "raw_total_mean": span(r["sum"] for r in native),
        "displaced_clear_rung_mean": span(r["blank_rung"] for r in native),
        "origin_loss_equal_ground_centers": span(net_loss),
        "origin_loss_one_unit_higher_marked_ground": span(1+loss for loss in net_loss),
        "simultaneous_99_origin_loss_radius_upper": math.ceil(width_max*radius/2*1e6)/1e6,
        "native_above_two": sum(r["above_two"] for r in native),
        "changed_law_cold_positive_fraction": span(cold_alternative),
        "simultaneous_99_native_mean_radius_upper": math.ceil(radius*1e6)/1e6,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true", help="reacquire every source and verify both samplers")
    args = parser.parse_args()
    raw = gzip.decompress((HERE / "counts.json.gz").read_bytes())
    if hashlib.sha256(raw).hexdigest() != COUNTS_SHA256:
        raise ValueError("archived count bank changed")
    bank = json.loads(raw)
    summary = decode(bank)
    if bank["source_sha256"] != hashlib.sha256(ARCHIVE.read_bytes()).hexdigest():
        raise ValueError("formation archive changed")
    if summary != json.loads((HERE / "results.json").read_text()):
        raise ValueError("archived headline changed")
    if args.replay:
        fresh = acquire(reference=bank)
        decode(fresh)
        for key, original in bank["sources"].items():
            observed = fresh["sources"][key]
            if original["edge"] != observed["edge"] or original["gaps"] != observed["gaps"]:
                raise ValueError("source, seam or calibration changed")
        print("Both samplers pass every joint-bin check against the native and control laws.")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
