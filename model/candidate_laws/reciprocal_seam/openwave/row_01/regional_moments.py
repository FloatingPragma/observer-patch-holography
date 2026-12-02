"""Read regional charge moments from signed port pulses after a controlled split."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from model.experiments.joined_seam.replay import DOUBLE, VACANT
from ..row_02.coasting import swap_test
from ..row_02.herald import quiet_return, require, single_pair_laws
from ..row_02.spatial_kick import certify_flow, circuit


HERE = Path(__file__).resolve().parent
ROW2 = HERE.parent / "row_02"
TRIALS = 4096
SEED = 202612020101
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def calibrated_turns():
    slow, fast = oriented_cell_frames()
    for frame in (slow, fast):
        r2 = frame[:, 0].dot(frame[:, 0])
        require(all(sp.simplify(frame[:, j].dot(frame[:, j])-r2) == 0 for j in range(12)),
                "Inconsistent frame normalization")
        require((frame * frame.T - 4*r2*sp.eye(3)).applyfunc(sp.simplify) == sp.zeros(3),
                "Invalid frame second moment")
    require((slow*fast.T).applyfunc(sp.simplify) == sp.zeros(3), "Mixed moments changed")
    for p in range(12):
        require(any(slow[:, j] == -slow[:, p] and fast[:, j] == -fast[:, p] for j in range(12)),
                "Missing common antipode")
    # The exact antipodal and frame identities give I3/3 on colour, (Z-I)/2
    # on weak, zero on vacuum and -1 on the determinant double. Verify the
    # complete seven-stock matrices independently with the compiled pulse convention.
    v, w = (np.array(frame.evalf(), dtype=float).T for frame in (slow, fast))
    v /= np.linalg.norm(v, axis=1)[:, None]
    w /= np.linalg.norm(w, axis=1)[:, None]
    weights = 1/12 - w[:, 2]/4
    currents = []
    for u, n in zip(v, w, strict=True):
        x, y, z = u
        cross = np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
        h = np.zeros((7,7), complex)
        h[1:4,1:4] = (np.eye(3) - np.outer(u,u) - 1j*cross)/2
        h[4:6,4:6] = -(np.eye(2) + np.einsum("i,ijk->jk", n, PAULI))/2
        h[6,6] = -1
        currents.append(h)
    three_q = np.array([0,1,1,1,0,-3,-3])
    require(np.allclose(3*np.einsum("p,pij->ij", weights, currents), np.diag(three_q)),
            "Regional probe differs from calibrated charge")
    require(list(three_q % 3) == [0,1,1,1,0,0,0], "Colour centre differs from 2pi phase")
    commands, coefficients = [], []
    for weight, h in zip(weights, currents, strict=True):
        require(np.allclose(h@h@h, h), "Finite signed-pulse reduction fails")
        for sign in (1,-1):
            angle = sign*np.pi/6
            # H^3=H makes this the exact spectral expression for exp(i angle H).
            u = np.eye(7) + 1j*np.sin(angle)*h + (np.cos(angle)-1)*(h@h)
            commands.append(u[4:6,4:6])
            coefficients.append(sign*weight)  # 2 sin(pi/6) = 1
    return np.array(commands), np.array(coefficients), three_q.tolist()


def regional_panel(commands, weights, control, rng):
    # Detector L is the final route endpoint. Detector R is the original herald.
    # Basis UU, UL, LU, LL. The split sends LU to (UL+LU)/sqrt(2).
    split = np.array([0, 1, 1, 0])/sqrt(2)
    state = np.outer(split, split)
    # The gain control gives *each* pointer command a scalar phase with
    # sin(phi)=-1/4. At the same +/- exposures its signed response is -1/2.
    if control:
        phi = np.arcsin(-0.25)
        commands = np.array([np.exp(1j*s*phi)*np.eye(2) for _ in range(12) for s in (1,-1)])
    # Read pointer Y for one local pulse; X for two ordered pulses controlled
    # on the SAME path. Two independent local Y pointers give the cross moment.
    y = (commands - commands.conj().transpose(0,2,1))/(2j)
    product_signs = np.array([[np.trace(state @ np.kron(a,b)).real for b in y] for a in y])
    ordered = commands[:,None] @ commands[None,:]
    local = np.eye(2)/2  # both reduced marginals after the balanced split
    single = np.einsum("ij,pji->p", local, y).real
    double = np.einsum("ij,pqji->pq", local, ordered).real
    cc = np.outer(weights, weights)
    results = {}
    # Each mean is a weighted sum of signed pointer outcomes in [-1,1].
    # 20 estimates (5 moments, 2 births, 2 arms) share a 99% family bound.
    for name, coeff, score, expected in (
        ("L", weights, single, -.5), ("R", weights, single, -.5),
        ("L_squared", -cc, double, .25 if control else .5),
        ("R_squared", -cc, double, .25 if control else .5),
        ("L_times_R", cc, product_signs, .25 if control else 0),
    ):
        exact = float(np.sum(coeff*score))
        require(np.isclose(exact, expected), "Port words failed the independent moment prediction")
        counts = rng.binomial(TRIALS, np.clip((1+score)/2, 0, 1))
        estimate = float(np.sum(coeff*(2*counts/TRIALS-1)))
        radius = sqrt(2*log(2*20/.01)*np.sum(coeff**2)/TRIALS)
        results[name] = {"expectation": expected, "measured": estimate,
                         "simultaneous_99_interval": [estimate-radius, estimate+radius],
                         "signed_word_panels": counts.size,
                         "plus_counts_u32le_sha256": sha256(counts.astype("<u4").tobytes()).hexdigest()}
    return results


def run():
    commands, weights, charges = calibrated_turns()
    core = json.loads((ROW2/"core-bookings.json").read_text())
    routes = json.loads((ROW2/"coasting.json").read_text())
    require(sha256((ROW2/"core-bookings.json").read_bytes()).hexdigest() ==
            routes["selected_sources_receipt_sha256"], "Unmatched routing evidence")
    require(quiet_return() == 47 and swap_test() == 49, "Release operations changed")
    require(circuit()[0]["free_left"] == sp.S.Half, "Registered balanced split changed")
    rng = np.random.Generator(np.random.PCG64(SEED))
    births = []
    for source, route in zip(core["selected_pairs"], routes["sources"], strict=True):
        left, right = source["endpoints"]
        path = route["route"]
        require(path[0] == left and route["herald"] == right and len(set([right,*path])) == 4,
                "Split routing or observer addresses differ")
        order = [DOUBLE if q == 2 else VACANT for q in source["formation_loads"]]
        require(single_pair_laws(order)["formed"][1,0] == sp.S.Half and certify_flow(source) == 4,
                "Herald or quiet service fails")
        require(all(e["own_load"] == 1 for history in route["matched_native_later_contacts"].values()
                    for e in history), "Post-launch guard could measure the internal branch")
        origins = {site: site for site in [right, *path]}
        for start, end in zip(path, path[1:]):
            origins[start], origins[end] = origins[end], origins[start]
        require(origins[path[-1]] == left and origins[right] == right, "Incorrect stock routing")
        # The two localized alternatives differ by |LU><LU| - |UL><UL|.
        # All outside stocks, including the routed backgrounds, have an
        # independent common joint preparation. A boundary-only effect
        # contracts the difference on this factor with its trace.
        inside_difference = sp.diag(0, -1, 1, 0)
        require(sp.trace(inside_difference) == 0, "Exterior trace differs")
        births.append({"candidate_and_herald": [left,right], "two_commanded_swaps": path,
                       "meter_sites_L_then_R": [path[-1],right],
                       "split_unit": regional_panel(commands, weights, False, rng),
                       "two_half_response_calibrators": regional_panel(commands, weights, True, rng)})
    return {
        "release": core["release"], "level": core["level"], "seed": SEED, "trials_per_word": TRIALS,
        "native_address_offset_base": core["native_address_offset_base"],
        "three_times_Q_over_e_vacancy_colours_upper_lower_double": charges,
        "coupling": "Q=sum_p(1/12-w_p,z/4)H_p, calibrated against the upper and lower weak references. The moment probes use finite signed turns of pi/6 on actual code supports, not a constructed charge-eigenvalue measurement.",
        "protocol": "After the higher endpoint's upper herald, apply the previously declared balanced split to the two singles and command two full-stock exchanges along the recorded quiet route. At primary release use fresh pointer preparations at each listed site. A local Y meter reads a single signed turn. A local X meter reads the real overlap of two ordered signed turns. The product of two independent local Y readouts measures their cross response.",
        "gain_control": "Replace the active path response at each site with the scalar phases exp(plus or minus i phi), sin(phi)=-1/4; the same weighted analysis gives -1/2 at each site and +1/4 for each second and cross moment. This is an instrument sensitivity control.",
        "births": births, "uncertainty": "Hoeffding for independent binary pointer repeats per word, simultaneous 99% union bound over 20 moments. Calibration and ideal branch operations are assumed.",
        "exterior": "Changing the location of the one lower sign between the two output stations changes only their joint weak factor. All other stocks have the same reduced preparation after the same two full swaps and the recorded quiet services. Any release-time meter restricted to those other stocks has zero distinguishing contrast. This statement presumes no earlier accumulated field-sensitive or which-way meter.",
        "scope": "Fresh simulated pointer readings on matched archived sharp histories. Transport and splitting use commanded gates. The measurements use the stocks inside two separated regions. A spatial boundary flux equal to the measured electric charge on all independently separable effective excitations remains open.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        require(result == json.loads((HERE/"regional-moments.json").read_text()), "Regional receipt differs")
        print("Regional charge moments verified")
    else:
        print(json.dumps(result, indent=2))
