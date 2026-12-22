"""Attempt the OW-09 motion readout on all eighteen deposited one-mark preparations."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import angle_read, material_hand, signed_error
from ...row_09.weak_inertia.__main__ import SWAP, inertia_interval, velocity_square
from ...row_30.native_record.receiver import restriction
from ..acquisition import histogram, mode_frame, projector
from ..recoil_interference.measure import FORMATION, recovered, sphere

HERE = Path(__file__).resolve().parent
STARTS = 2**36
FAMILY = 32768
CONTRAST = math.sqrt(2)
Q = 2 * math.pi / 5


def exact_split(mark, host, edge):
    input_pair = np.kron(mark, host)
    branches = {}
    for sign in (1, -1):
        split = (input_pair + sign * SWAP @ input_pair) / 2
        for index, op in enumerate(law.pair_kraus(law.seam_kraus(edge, CONTRAST))):
            branch = op @ split
            prob = float(np.vdot(branch, branch).real)
            # Both quadratures of the terminal local SWAP see only other word order.
            z = np.vdot(branch, SWAP @ branch)
            if abs(z) > 2e-13:
                raise ArithmeticError("a native commitment kept a charge-position fringe")
            branches[f"{sign}/{index//2}{index%2}"] = prob
    if abs(sum(branches.values()) - 1) > 1e-12:
        raise ArithmeticError("incomplete splitter")
    return branches


def pilot(rng, mark, host, coherent):
    # The coherent control compares two neighboring allocations on the actual
    # five-site wave. The other three locations give identical host/host inputs.
    # The native bank tests only the very first attempted splitter on two sites.
    n = 5 if coherent else 2
    ab, ba = np.kron(mark, host), np.kron(host, mark)
    hh = np.kron(host, host)
    odd = (np.eye(36) - SWAP)/2
    quadratures, banks = [], {}
    for key, phase in (("X", 0.), ("Y", -math.pi/2)):
        if coherent:
            pair = (ab + np.exp(1j*(Q + phase))*ba)/math.sqrt(n)
            minus = float(np.linalg.norm(odd @ pair)**2 + (1-2/n)*np.linalg.norm(odd @ hh)**2)
        else:
            minus = .5  # Each exact_split branch has zero terminal SWAP mean.
        draws = histogram(rng, [1-minus, minus], STARTS)["draws"]
        banks[key] = draws
        quadratures.append(1 - n*draws[1]/STARTS)
    z = complex(*quadratures)
    error = n/2 * math.sqrt(2)*signed_error(STARTS, FAMILY)
    if abs(z) <= error:
        return {"counts": banks, "q": None, "visibility_upper": abs(z)+error}
    phase = math.atan2(z.imag, z.real)
    radius = math.asin(error/abs(z))
    return {"counts": banks, "q": [phase-radius, phase+radius]}


def guide_read(rng, coin, rails, mark, pilot_q, turns):
    # Supplied path-coherent shifts on a five-site cyclic rail. Each direction
    # gets its own initial ensemble. Correct the unequal rail acceptance before
    # averaging their correlations.
    start = np.exp(1j*Q*np.arange(5))/math.sqrt(5)
    lags, intervals = [], []
    for t in (1, 2):
        rows, means, radii = [], [], []
        for direction in (0, 1):
            accepted = int(rng.binomial(STARTS, min(1., abs(np.vdot(rails[:, direction], mark))**2)))
            field = start[:, None]*np.eye(2)[[direction]]
            for _ in range(t):
                field = field @ np.linalg.matrix_power(coin, turns).T
                field = np.column_stack((np.roll(field[:, 0], 1), np.roll(field[:, 1], -1)))
            prob = np.sum(abs(field)**2, axis=0)
            terminal = histogram(rng, prob, accepted)["draws"]
            rows.append({"refused": STARTS-accepted, "R_L": terminal})
            means.append((2*terminal[direction]-accepted)/accepted)
            radii.append(signed_error(accepted, FAMILY))
        center, rad = np.mean(means), np.mean(radii)
        intervals.append({"correlation_interval_99": [max(-1, center-rad), min(1, center+rad)]})
        lags.append(rows)
    v = velocity_square(*intervals)
    return {"lags": lags, "correlations": intervals, "speed_squared": v,
            "curvature_in_step_units": inertia_interval(pilot_q, v)}


def acquire():
    data = (sphere.HERE/"formation.json.gz").read_bytes()
    assert hashlib.sha256(data).hexdigest() == FORMATION
    cells = json.loads(gzip.decompress(data))["levels"]
    stations = []
    for seed in (281801, 281813):
        rng = np.random.default_rng(seed)
        # Independent optical standard at 0.5 rad per station tick; known
        # positive phase and principal branch. Same time marks as the source.
        reference = {}
        for axis, q in (("X", math.cos(.5)), ("Y", math.sin(.5))):
            reference[axis] = histogram(rng, [(1+q)/2, (1-q)/2], STARTS)
        optical = angle_read(reference, FAMILY)
        rows = []
        for level, region in cells.items():
            for cell in region["cells"]:
                if sum(sphere.clock.rest.sphere.first_word(cell)) != 1:
                    continue
                port, ring, stocks = recovered(cell)
                mark, host = stocks[:2]
                edge = tuple(sorted(ring[:2]))
                probabilities = exact_split(mark, host, edge)
                split = histogram(rng, list(probabilities.values()), STARTS)["draws"]
                native = pilot(rng, mark, host, False)
                coherent = pilot(rng, mark, host, True)
                e0, rails0, _ = restriction(CONTRAST)
                # The OW-09 unresolved launch accepts vacuum OR its chosen rail.
                admission = [abs(np.vdot(e0, mark))**2 + abs(np.vdot(r, mark))**2 for r in rails0.T]
                assert max(admission) == 0
                _, circ = mode_frame(edge, 1, CONTRAST)
                rails = np.column_stack((circ.conj(), circ)) @ np.array([[1, 1], [1, -1]])/math.sqrt(2)
                coin = rails.conj().T @ law.seam_kraus(edge, CONTRAST)[1] @ rails
                energy_banks = material_hand(edge, 1, CONTRAST, 1, rng, STARTS)
                ph = angle_read(energy_banks, FAMILY)
                gap = sorted(abs(x) for x in ph)
                # Measure level populations on this released donor separately.
                axial, _ = mode_frame(edge, 1, CONTRAST)
                lines = histogram(rng, [abs(np.vdot(v, mark))**2 for v in (circ.conj(), axial, circ)], STARTS)
                # For one uniformly offered pentagon edge, the native sharp
                # sign and sector read swaps the two sector bits with prob. 1/2.
                position = np.eye(5)[0]
                native_stops = []
                for lag in (1, 2):
                    position = .8*position + .1*(np.roll(position, 1) + np.roll(position, -1))
                    native_stops.append(histogram(rng, position, STARTS))
                rows.append({"native_charge_address_lags": native_stops, "source": [level, cell["cell"], port], "ring": ring,
                             "native_sign_word_counts": dict(zip(probabilities, split)),
                             "native_pilot": native, "literal_launch_lags_1_2":
                                 [{"R_original_refused": STARTS, "L_original_refused": STARTS} for _ in (1, 2)],
                             "coherent_ring_pilot": coherent,
                             "energy_line_counts": lines, "energy_gap_banks": energy_banks,
                             "gap_in_optical_quanta": [gap[0]/optical[1], gap[1]/optical[0]],
                             "one_turn": guide_read(rng, coin, rails, mark, coherent["q"], 1),
                             "two_turns": guide_read(rng, coin, rails, mark, coherent["q"], 2)})
        assert len(rows) == 18
        stations.append({"seed": seed, "optical_calibration": reference, "sources": rows})
    return {"formation_sha256": FORMATION, "starts": STARTS, "stations": stations}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = acquire()
    path = HERE/"counts.json.gz"
    if args.write:
        path.write_bytes(gzip.compress(json.dumps(receipt, sort_keys=True).encode(), mtime=0))
    elif receipt != json.loads(gzip.decompress(path.read_bytes())):
        raise ValueError("charged-flight replay differs from receipt")
    rows = [r for station in receipt["stations"] for r in station["sources"]]
    for key in ("one_turn", "two_turns"):
        values = [r[key]["curvature_in_step_units"] for r in rows]
        print(key, min(v[0] for v in values), max(v[1] for v in values))
    print("maximum native visibility", max(r["native_pilot"]["visibility_upper"] for r in rows))
    print("optical gap envelope", min(r["gap_in_optical_quanta"][0] for r in rows),
          max(r["gap_in_optical_quanta"][1] for r in rows))
