"""Charge survival and coherent order reversal on the heralded lower single."""

import argparse
import gzip
from hashlib import sha256
from itertools import permutations
import json
from math import floor, isfinite, log, log1p, sqrt
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.current_epoch import PAULI, oriented_cell_frames
from .... import RELEASE
from ....coupled.electric_audit import operator_state_tables
from ....coupled.joint_detector import checked
from ....coupled.spin_test.native import NUMERIC_OFFSET, PROBABILITIES, SPIN_SHAPE
from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ...row_30.cap_reading.measure import MANIFESTS
from .release import compression

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
COUPLED = LAW / "coupled"
SAVED = HERE / "identity.json"


def preparation():
    """Read the recorded birth. The three balancing charges belong to the supplied replica."""
    work = json.loads((HERE.parent / "closed_field_work/readings.json").read_bytes())
    source = work["release_and_charge"]
    birth = source["birth"]
    path = LAW / "runs/level1-seed2026120113.npz"
    if (source["release"] != RELEASE or source["manifest_sha256"] != MANIFESTS[1]
            or sha256(path.read_bytes()).hexdigest() != source["archive_sha256"]
            or birth != dict(owners=[10, 11], slot=1, outward_thirds=0, charged_receiver=10)
            or work["reference_colour_owners"] != [75, 76, 77]
            or work["local_owners"] != [10, 13] or source["other"] != 11 or source["receiver"] != 13):
        raise ValueError("Different preparation or journal")
    with np.load(path, allow_pickle=False) as journal:
        rows, meter = journal["primary_rows"], journal["electric"]
        for a, b in ((10, 11), (11, 10)):
            if (journal["neighbors"][a, 1] != b or journal["reverse"][a, 1] != 1
                    or rows[a, 5] >> 4 != 1 or meter[a, 1] != 0):
                raise ValueError("Inconsistent reciprocal birth readings")
        np.testing.assert_array_equal(rows[[10, 11], :2], [[2, 1], [0, 1]])
        np.testing.assert_array_equal(meter[[10, 11], 5:7], [[-3, -3], [0, 0]])
        np.testing.assert_array_equal([journal["neighbors"][10, 0], rows[13, 1]], [13, 0])
        if rows[10, 4] >> 4 == 3:
            raise ValueError("The adjacent vacancy is outside the enrolled graph")
    q = [CHARGE_THIRDS[j] for j in (5, 4, 1, 2, 3)]
    np.testing.assert_array_equal(q, [-3, 0, 1, 1, 1])
    terms = repair_terms(6, 0)
    for x, y in ((5, 4), (4, 5)):
        if sum(t.amplitude**2 for t in terms if (t.left, t.right) == (x, y)) * 2 != 1:
            raise ValueError("Incorrect strict-write weights")
    shifts = [int(swap_term(j, 0).flux) for j in (5, 4)]
    if shifts != source["measured_shifts_in_thirds"] or shifts != [3, 0]:
        raise ValueError("Incorrect transfer calibration")
    return dict(source=source, supplied_holders=[10, 11, 75, 76, 77], charge_thirds=q)


def residue_masks(w, words, menu, opposite):
    """A nonzero upper amplitude modulo 661 certifies nonzero leakage over C."""
    p, z = 661, 600  # z is the image of exp(2 pi i / 60)
    if pow(z, 60, p) != 1 or any(pow(z, d, p) == 1 for d in (30, 20, 12)):
        raise ValueError("Wrong order of root of unity")
    i = pow(z, 15, p)
    root5 = (1 + 2 * (pow(z, 12, p) + pow(z, -12, p))) % p
    norm = (pow(z, 9, p) + pow(z, -9, p)) % p  # twice cos(54 degrees)
    eye = np.eye(2, dtype=np.int64)

    def reduce(x):
        a, b = sp.fraction(x.xreplace({sp.sqrt(5): sp.Integer(root5)}))
        if not (a.is_Integer and b.is_Integer):
            raise ValueError("Expected a rational after substituting the root")
        return int(a) * pow(int(b), -1, p) % p

    projectors = []
    for a in range(12):
        x, y, h = map(reduce, w[:, a])
        axis = np.array([[h, x - i*y], [x + i*y, -h]], dtype=np.int64)
        projectors.append((eye + axis * pow(norm, -1, p)) * pow(2, -1, p) % p)

    def pulse(a, step):
        return (eye + (pow(z, -step, p) - 1) * projectors[a]) % p

    vertex = [pulse(b, -12) @ pulse(a, 12) % p for a, b in enumerate(opposite)]
    charts = []
    for word in words:
        u = eye
        for a in word:
            u = vertex[a] @ u % p
        inv = np.array([[u[1, 1], -u[0, 1]], [-u[1, 0], u[0, 0]]]) % p
        np.testing.assert_array_equal(u @ inv % p, eye)
        charts.extend((u, inv))
    trials = []
    for trial in menu:
        u = eye
        for a, sign in trial:
            u = pulse(a, 5 * sign) @ u % p
        trials.append(u)
    charts = np.array(charts)
    raw = np.array(trials)[None, :] @ charts[:, None] % p
    corrected = charts[np.arange(len(charts)) ^ 1, None] @ raw % p
    return np.stack((raw, corrected), axis=2)[..., 0, 1] == 0


def exact_masks(entries, menu):
    """Prove zeros directly and exclude every other entry by finite reduction."""
    w = oriented_cell_frames()[1]
    opposite = [next(b for b in range(12) if w[:, b] == -w[:, a]) for a in range(12)]
    words = [min(e["vertex_generator_words"], key=lambda u: (len(u), u)) for e in entries]
    root5 = sp.sqrt(5)
    turns = []
    for a in range(12):
        axis = sum((x*m for x, m in zip(w[:, a], PAULI, strict=True)), sp.zeros(2))
        if (w[0, a] == w[1, a] == 0
                or sp.expand(w[:, a].dot(w[:, a]) - (5-root5)/2) != 0):
            raise ValueError("Different electric axis or normalization")
        turns.append(((root5-1)*sp.eye(2) - sp.I*(1+root5)*axis) / 4)
    for j, target in [(0, sp.eye(2)), (16, -sp.I*PAULI[0]),
                      (43, sp.I*PAULI[1]), (56, sp.I*PAULI[2])]:
        u = sp.eye(2)
        for a in words[j]:
            u = (turns[a] * u).applyfunc(sp.expand)
        if u != target:
            raise ValueError("Incorrect half-turn or identity word")
    # Opposite positive pulses have complementary projectors, hence a scalar product.
    scalar = [[]] + [[[a, 1], [b, 1]] for a, b in enumerate(opposite)]
    trial = np.array([cmd in scalar for cmd in menu])
    chart = np.isin(np.arange(120), [0, 1, 112, 113])
    zeros = np.stack((chart[:, None] & trial, np.broadcast_to(trial, (120, 157))), axis=2)
    np.testing.assert_array_equal(residue_masks(w, words, menu, opposite), zeros)
    return zeros


def menu_check(charts, trials):
    contract = json.loads((COUPLED / "table-contract.json").read_bytes())
    table = checked("tables.bin", gzip.decompress((COUPLED / "tables.bin.gz").read_bytes()))
    cert = checked("atomic-rechart.json", (COUPLED / "gauge/atomic-rechart.json").read_bytes())
    if (sha256(table).hexdigest() != contract["tables_sha256"]
            or sha256(cert).hexdigest() != contract["receipt_source_sha256"]
            or table[:8] != b"RSCPv2\0\0"):
        raise ValueError("Different detector calibration")
    entries = json.loads(cert)["port_maps_and_native_word_witnesses"]
    menu = [[]] + [[[a, s]] for a in range(12) for s in (1, -1)]
    menu += [[[a, 1], [b, 1]] for a, b in permutations(range(12), 2)]
    if menu != contract["trials"]:
        raise ValueError("Unexpected trial order")
    zeros = exact_masks(entries, menu)
    # The table stores -Tr(Z U Z U†)/2. For a lower input this is 2*leak - 1.
    zz = np.frombuffer(table, "<f8", offset=NUMERIC_OFFSET + 8*PROBABILITIES)
    leaks = (1 + zz.reshape(SPIN_SHAPE)[:, :, 2, 2, :]) / 2
    raw = trials[None, :] @ charts[:, None]
    corrected = charts[:, None].conj().swapaxes(-2, -1) @ raw
    direct = abs(np.stack((raw, corrected), axis=2)[..., 0, 1])**2
    np.testing.assert_allclose(direct, leaks, atol=1e-12, rtol=0)
    np.testing.assert_array_equal(zeros, abs(leaks) < 1e-12)
    minima = [float(leaks[:, :, j][~zeros[:, :, j]].min()) for j in (0, 1)]
    return dict(table_sha256=contract["tables_sha256"], certificate_sha256=contract["receipt_source_sha256"],
                settings_per_arm=int(zeros[..., 0].size),
                preserving_raw=int(zeros[..., 0].sum()), preserving_corrected=int(zeros[..., 1].sum()),
                raw_chart_slots=np.flatnonzero(zeros[..., 0].any(axis=1)).tolist(),
                scalar_trials=np.flatnonzero(zeros[0, :, 1]).tolist(),
                minimum_nonzero_leak_approx=[round(m, 12) for m in minima])


def order_reader(a, b, charged=(1,)):
    """Input is level 1. Count all four charge and path outcomes."""
    for u in (a, b):
        np.testing.assert_allclose(u.conj().T @ u, np.eye(len(u)), atol=1e-12, rtol=0)
    keep = np.isin(np.arange(len(a)), charged)
    ab, ba = (a @ b)[:, 1], (b @ a)[:, 1]
    out = {}
    for port, v in (("plus", (ab + ba)/2), ("minus", (ab - ba)/2)):
        out[port + "_neutral"] = sum(abs(v[~keep])**2)
        out[port + "_charged"] = sum(abs(v[keep])**2)
    np.testing.assert_allclose(sum(out.values()), 1, atol=1e-12, rtol=0)
    x, y = (sum(abs(u[~keep, 1])**2) for u in (a, b))
    out.update(leak_a=x, leak_b=y)
    if charged == (1,):
        plus = out["plus_charged"] + out["plus_neutral"]
        if out["minus_charged"] > x*y + 1e-12 or plus + 1e-12 < max(0., 1-x-y)**2:
            raise ValueError("Single-line bound violated")
    return {k: round(float(v), 12) for k, v in out.items()}


def sign_limits(weight_lower, *, efficiency=1.0, risk=0.01):
    """Zero-plus test for ground-preserving operations on fresh heralded inputs."""
    w, r, alpha = map(float, (weight_lower, efficiency, risk))
    if not (0 < w <= 1 and 0 < r <= 1 and 0 < alpha < 1 and w*r > 0):
        raise ValueError("Need positive weight, efficiency and a risk strictly between zero and one")
    p = w*r
    n = 1 if p == 1 else 1 + floor(log(alpha)/log1p(-p))
    return dict(ground_weight_lower=w, plus_probability_lower=w,
                detected_plus_probability_lower=p, efficiency_lower=r,
                zero_plus_risk=alpha, heralds_for_zero_plus_test=n)


def energy_minus_ceiling(weight_lower, gap_lower, excess_a_upper, excess_b_upper):
    """Upper bound on a minus outcome with imperfect inputs and uncertain energies."""
    w, g, ea, eb = map(float, (weight_lower, gap_lower, excess_a_upper, excess_b_upper))
    if not (0 <= w <= 1 and isfinite(g) and g > 0 and min(ea, eb) >= 0
            and isfinite(ea) and isfinite(eb)):
        raise ValueError("Need a weight in [0,1], positive gap and nonnegative excess bounds")

    def transfer(p):
        # Increase the event angle by at most arccos(sqrt(w)).
        if p >= w:
            return 1.
        return min(1., (sqrt(p*w) + sqrt((1-p)*(1-w)))**2)

    s = min(1., transfer(ea/g) + transfer(eb/g))
    return transfer(s*(2-s))


def loop_control(signed):
    """Interfere an ordered cycle of ground projections with an idle reference."""
    product = np.eye(2)
    for theta in (np.arange(8) + .5)*np.pi/4:
        t = abs(np.sin(theta))
        potential = 1 + np.cos(theta)*np.array([-1., 1.])
        h, lost = compression(potential, np.array([3.]), [(0, 1, np.zeros(1))],
                              gain=2*t, order=0)
        np.testing.assert_array_equal(lost.toarray(), np.zeros((2, 2)))
        h = h.toarray()
        if signed:
            h[0, 1] = h[1, 0] = -np.sin(theta)
        # Both laws have eigenvalues t and t+2. The vacuum block is exact.
        projector = ((2+t)*np.eye(2)-h)/2
        product = projector @ product
    c = float(np.trace(product))
    return dict(contrast=round(c, 12), plus=round((1+c)**2/4, 12),
                minus=round((1-c)**2/4, 12), rejected=round((1-c*c)/2, 12))


def run():
    charts, trials = operator_state_tables()
    charts, trials = np.asarray(charts)[:, 3:, 3:], trials[:, 3:, 3:]
    menu = menu_check(charts, trials)
    # Positive one-port settings for ports 1 and 4. Change the trial response uniformly.
    a, b = trials[3], trials[9]
    x, y, z = charts[[32, 86, 112]]
    planted = np.broadcast_to(np.eye(3, dtype=complex), (2, 3, 3)).copy()
    planted[:, 1:, 1:] = [x, y]
    controls = dict(fixed_charge=order_reader(z, z.conj().T),
                    both_flip=order_reader(x, y), one_flip=order_reader(x, z),
                    ports_1_4=order_reader(a, b),
                    sixfold_response=order_reader(np.linalg.matrix_power(a, 6), np.linalg.matrix_power(b, 6)),
                    planted_second_charged_level=order_reader(*planted, charged=(1, 2)))
    return dict(preparation=preparation(), menu=menu, computed_order_probabilities=controls,
                two_site_ground_loop=dict(positive_rates=loop_control(False),
                                          reversed_hops_on_second_half=loop_control(True)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        SAVED.write_bytes((json.dumps(result, indent=2) + "\n").encode())
    elif result != json.loads(SAVED.read_bytes()):
        raise SystemExit("Identity receipt mismatch")
    print("Charge and order comparison verified.", result["menu"])
