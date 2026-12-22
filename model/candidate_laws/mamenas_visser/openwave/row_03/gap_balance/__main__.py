"""Two-clock conversion, helper inventories and compensated work on the original source."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.stock_transport.__main__ import bases
from ..weighed_return.instrument import MESH, loaded_source, mass, rest, source

HERE = Path(__file__).resolve().parent
SEEDS = (342701, 342719)
SHOTS = 2**26
CLOCKS = (0, 0)
HELPERS = (0, 1, 0, 2)  # target A, helper A, target B, helper B
SWAP = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
SIGNS = ((np.eye(9) + SWAP) / 2, (np.eye(9) - SWAP) / 2)
TAIL = 0.01 / (2 * 1024)


def vector(size, idx):
    v = np.zeros(size, complex)
    v[idx] = 1
    return v


def signed_interval(hits, total):
    if total == 0:
        return None
    lo = 0 if hits == 0 else beta.ppf(TAIL, hits, total - hits + 1)
    hi = 1 if hits == total else beta.isf(TAIL, hits + 1, total - hits)
    return [float(lo), float(hi)]


def bank(rng, initial_prob, selected, response):
    # All rejected input tuples remain in Cartesian lexicographic order.
    weight = initial_prob.copy()
    for _ in range(len(selected)-1):
        weight = np.kron(weight, initial_prob)
    idx = np.ravel_multi_index(selected, (3,) * len(selected))
    initial = rng.multinomial(SHOTS, weight / weight.sum())
    n = int(initial[idx])
    shape = response.shape
    flat = np.real(np.asarray(response).reshape(-1))
    if np.min(flat) < -1e-11 or abs(sum(flat) - 1) > 1e-10:
        raise ArithmeticError("the outcome law does not sum to one")
    flat = np.round(np.maximum(flat, 0), 14)
    flat /= flat.sum()
    # Three single-trial indices are included in, and recorded beside, the totals.
    trials = rng.choice(len(flat), min(3, n), p=flat)
    vals = rng.multinomial(n-len(trials), flat) + np.bincount(trials, minlength=len(flat))
    return {"input_tuple_counts": initial.tolist(), "accepted": n,
            "conditional_probabilities": np.round(flat.reshape(shape), 13).tolist(),
            "terminal_counts": vals.reshape(shape).tolist(), "first_terminal_trials": trials.tolist()}


def helper_probabilities():
    # Four independent registers; in this order each actual SWAP acts on adjacent factors.
    input_a = np.kron(vector(3, 0), vector(3, 1))
    input_b = np.kron(vector(3, 0), vector(3, 2))
    return np.array([[abs(np.kron(p @ input_a, q @ input_b)).reshape(3, 3, 3, 3)**2
                      for q in SIGNS] for p in SIGNS])


def driven(frame, sector, edge):
    # Orthogonal independent calibration stocks self-pass and cross +/- equally.
    events = []
    for s in (0.0, math.sqrt(2)):
        turn = law.seam_kraus(edge, s)[sector]
        local = turn[3*sector:3*sector+3, 3*sector:3*sector+3]
        output = frame.conj().T @ local @ frame[:, 0]
        one = abs(output)**2
        events.append(np.outer(one, one)/2)
    return np.array(events)


def singlet_setup(frame, gap, shift, lifted):
    # The spectral phase convention is inherited from the measured word.
    product = np.kron(frame, frame)
    singlet = product.conj().T @ (np.eye(3).ravel() / math.sqrt(3))
    support = np.zeros(9, bool)
    support[[0, 5, 7]] = True
    if np.linalg.norm(singlet[~support]) > 1e-10:
        raise ValueError("the source does not resolve conjugate circular levels")
    singlet[~support] = 0
    singlet /= np.linalg.norm(singlet)
    phi = np.outer(singlet, singlet.conj())
    if lifted:
        project = np.zeros((27, 27), complex)
        for b in (0, 1):
            ket = np.zeros((9, 3), complex)
            ket[0, b] = singlet[0]
            ket[[5, 7], b+1] = singlet[[5, 7]]
            project += np.outer(ket.ravel(), ket.ravel().conj())
    else:
        project = np.kron(phi, np.eye(3))
    levels = np.array([gap, 2*gap, 0]) + (shift * np.array([1, 1, 0]) if lifted else 0)
    total = (levels[:, None, None] + levels[None, :, None] + shift*np.arange(3)[None, None, :]).ravel()
    commutator = np.max(abs((total[:, None] - total[None, :]) * project))
    if commutator > 1e-8 or np.max(abs(project @ project - project)) > 1e-12:
        raise ValueError("pointer is not a total-energy-preserving projector")
    launch = vector(27, 1)  # axial/axial; pointer starts at rung one
    states = [op @ launch for op in (project, np.eye(27) - project)]
    levels_out = np.array([abs(v.reshape(3, 3, 3))**2 for v in states])
    # Joint readout in the existing four local MUBs and their complex conjugates.
    mubs = []
    for basis in bases():
        axes = np.kron(basis, basis.conj())
        effects = axes.conj().T @ product
        mubs.append(np.array([(abs(effects @ state.reshape(9, 3))**2).sum(axis=1).reshape(3, 3)
                              for state in states]))
    return levels_out, mubs


def counts(record):
    return np.asarray(record["terminal_counts"])


def flight(rng, ex, optical, standards, port, period, shift):
    word, raw, frame, _, _ = source(ex, port, optical["contrast"])
    sector = rest.sphere.first_word(ex)[port]
    population = abs(frame.conj().T @ raw)**2
    gap = float(-MESH * np.angle(np.vdot(frame[:, 1], word @ frame[:, 1])))
    p = {"source_sector": int(sector), "raw_axial_upper_cold": population.tolist(),
         "principal_gap": gap, "upper_optical_interval": standards[str(port)]}
    for k in range(period+1):
        # Additional warm-label phase in the transported word frame, at every booked stop.
        if abs(np.exp(-1j*k*shift/(period*MESH)) - 1) > 5e-12:
            raise ArithmeticError("the specified lift changes a recorded appointment")
    axial = vector(9, 0)
    no_drive = np.array([abs(s @ axial).reshape(3, 3)**2 for s in SIGNS])
    p["identical_axial"] = bank(rng, population, CLOCKS, no_drive)
    c = counts(p["identical_axial"])
    p["self_booked_opposite_99"] = signed_interval(int(c[:, 1, 2].sum()+c[:, 2, 1].sum()), int(c.sum()))
    helper = bank(rng, population, HELPERS, helper_probabilities())
    quad = counts(helper)
    converted = int(quad[:, :, 1, 0, 2, 0].sum())
    clean = int(quad[0, 0, 1, 0, 2, 0])
    if not (signed_interval(converted, int(quad.sum()))[0] < 1/4 <
            signed_interval(converted, int(quad.sum()))[1]):
        raise ValueError("four-clock exchange probability outside its measured interval")
    p["helpers"] = {"bank": helper, "conversion": converted, "conversion_both_positive": clean,
                    "conversion_fraction_99": signed_interval(converted, int(quad.sum())),
                    "both_positive_fraction_99": signed_interval(clean, int(quad.sum()))}
    p["supplied_bookings"] = {}
    uu = cc = n = positive_edges = 0
    oriented = [e for a, b in law.LABELLING if port in (a, b) for e in ((a, b), (b, a))]
    for e in oriented:
        test = bank(rng, population, CLOCKS, driven(frame, sector, e))
        p["supplied_bookings"][f"{e[0]}-{e[1]}"] = test
        a = counts(test)
        double_upper = int(a[:, 1, 1].sum())
        test["double_upper_fraction_99"] = signed_interval(double_upper, int(a.sum()))
        positive_edges += int(test["double_upper_fraction_99"][0] > 0)
        uu += double_upper
        cc += int(a[:, 1, 2].sum() + a[:, 2, 1].sum())
        n += int(a.sum())
    if positive_edges == 0 or cc == 0:
        raise ValueError("no positive-work witness at this source")
    p["driven_counts_upper_upper_opposites_trials"] = [uu, cc, n]
    p["positive_double_upper_edges"] = positive_edges
    p["singlet_readers"] = {}
    for name, lifted in (("principal", False), ("lifted", True)):
        levels_out, mubs = singlet_setup(frame, gap, shift, lifted)
        read = bank(rng, population, CLOCKS, levels_out)
        hist = counts(read)
        converted_at = hist[:, 1, 2, :].sum(axis=0) + hist[:, 2, 1, :].sum(axis=0)
        active = int(converted_at[2])
        four = [bank(rng, population, CLOCKS, cube) for cube in mubs]
        transfer = signed_interval(int(converted_at.sum()), int(hist.sum()))
        if not transfer[0] < 4/9 < transfer[1]:
            raise ValueError("spin-zero comparator misses its predicted level transfer")
        match = []
        for rec in four:
            plus = counts(rec)[0]
            match.append(signed_interval(int(np.trace(plus)), int(plus.sum())))
        fidelity = [(sum(b[j] for b in match)-1)/3 for j in (0, 1)]
        expected = 5/9 if lifted else 1
        if not fidelity[0] <= expected <= fidelity[1] + 1e-12:
            raise ValueError("four-basis singlet fidelity disagrees with calibrated completion")
        p["singlet_readers"][name] = {"bank": read, "local_basis_banks": four,
             "opposite_by_pointer": converted_at.tolist(), "opposite_fraction_99": transfer,
             "pointer_rose_given_opposites_99": signed_interval(active, int(converted_at.sum())),
             "conditional_positive_sign_fidelity_99": fidelity}
    return p


def make():
    ex, optics, _, _ = loaded_source()
    previous = HERE.parent / "weighed_return/passive_reference/time-balance.json"
    provenance = json.loads(previous.read_bytes())
    period = len(rest.sphere.steps(ex))
    if period != 84 or MESH != 64:
        raise ValueError("registered optical and appointment charts changed")
    shift = math.tau * period * MESH
    labs = []
    for i, seed in enumerate(SEEDS):
        rng = np.random.default_rng(seed)
        standards = provenance["labs"][i]["optically_calibrated_standards"]
        labs.append({"seed": seed, "ports": {str(p): flight(rng, ex, optics, standards, p, period, shift)
                                              for p in mass.PORTS}})
    return {"schema": "mv.ow03.two_clock_balance.v1", "shots": SHOTS, "bookings_per_word": period,
            "words_per_optical_time": MESH, "pointer_rung_chart_units": shift,
            "source_excerpt_sha256": optics["cell_excerpt_sha256"],
            "optical_reference_sha256": hashlib.sha256(previous.read_bytes()).hexdigest(),
            "design_freeze_sha256": hashlib.sha256((HERE / "PREREG.json").read_bytes()).hexdigest(), "labs": labs}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    opts = parser.add_mutually_exclusive_group(required=True)
    opts.add_argument("--check", action="store_true")
    opts.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for path, digest in json.loads((HERE / "PREREG.json").read_bytes())["sha256"].items():
        if hashlib.sha256((HERE / path).read_bytes()).hexdigest() != digest:
            raise ValueError("source freeze changed: " + path)
    target = HERE / "records.json"
    payload = json.dumps(make(), ensure_ascii=False, sort_keys=True, separators=(",", ":")) + "\n"
    if args.write:
        target.write_text(payload)
    elif payload != target.read_text():
        raise SystemExit("clock balance tape differs on replay")
    print("Four-clock inventory, driven double-upper work and both finite pointer completions verified in eight panels.")


if __name__ == "__main__":
    main()
