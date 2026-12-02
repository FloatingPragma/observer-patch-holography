"""Read the complex relative response of both sites of a native weak/vacancy write.

The sign of the retained partner and the return of the collar to blank are the
joint outcomes. A peer-only reference uses six ordinary signed port commands.
The same native contact supplies both paths. No coherent path-control ancilla
is used. The result is a replica instrument on an archived primary service.
"""
import argparse
from hashlib import sha256
from itertools import product
import json
from math import log, sqrt

import numpy as np
import sympy as sp

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from model.experiments.joined_seam.replay import DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP, charged_write
from ..row_01.regional_moments import PAULI, calibrated_turns
from ..row_04.exact_release import verify as verify_release
from ..row_04.free_meter import effects
from .common_port import strict_components
from .herald import HERE, require

SEED = 2026120217
SHOTS = 65536
GRID = 2**32
STAGED_HASH = "5af5bdddec69a775663aff3e461263326f771ec0392ecb940d13fa6989dc4fbb"
EYE = np.eye(2, dtype=complex)
WEAK = (WEAK_UP, WEAK_DOWN)
LABELS = (-1, 0, 1)


def source():
    verify_release()  # Both strict orientations and all three physical weak sign meters.
    staged = (HERE / "staged-motion.json").read_bytes()
    require(sha256(staged).hexdigest() == STAGED_HASH, "Staging record differs")
    site = json.loads(staged)
    core = (HERE / "core-bookings.json").read_bytes()
    require(sha256(core).hexdigest() == site["core_bookings_sha256"], "Formation source differs")
    home, peer, held = (site[k] for k in ("candidate", "vacant_receiver", "original_held_partner"))
    pair, = [p for p in json.loads(core)["selected_pairs"] if p["endpoints"] == [home, held]]
    require(site["formation_rank"] == pair["formation_rank"] < site["service_rank"]
            and site["native_operands_high_ballot_then_low"] == [home, peer]
            and site["sharp_input_candidate_then_receiver"] == [1, 0], "Not the named weak/vacancy write")
    require(any(contact["peer_offset"] == peer and contact["rank"] == site["service_rank"]
                and (contact["own_load"], contact["peer_load"], contact["decision"]) == (1, 0, "quiet")
                for contact in pair["later_contacts_by_endpoint"][0]), "Formation has no such quiet service")
    components = strict_components(*(DOUBLE if q == 2 else VACANT for q in pair["formation_loads"]))
    rho = np.array(sum((v * v.H for v in components.values()), sp.zeros(4)), dtype=complex)
    prepared = []
    for axis, meter in zip(PAULI, effects(), strict=True):
        states = []
        for sign, effect in zip(LABELS, meter, strict=True):
            tag = effect[np.ix_(WEAK, WEAK)]
            joint = np.kron(EYE, tag) @ rho
            substate = np.trace(joint.reshape(2, 2, 2, 2), axis1=1, axis2=3)
            target = (EYE - sign*axis)/4 if sign else 0*EYE
            require(np.allclose(substate, target, atol=1e-14, rtol=0), "Wrong herald sign or weight")
            states.append(substate)
        prepared.append(states)
    return (home, peer, held), np.asarray(prepared)


def path_embedding():
    """Compute each occupied path from W, including its coin and contrast.

    Contract both branches against *every* blank column. This rules out a
    spurious blank success outside the selected two-dimensional code.
    """
    all_columns = {origin: charged_write(*origin) for origin in product(range(len(LOADS)), repeat=2)}
    labels = []
    for on_home in (True, False):
        for weak in WEAK:
            carrier = (weak, VACANT) if on_home else (VACANT, weak)
            hits = [label for label in all_columns[weak, VACANT] if label[2:] == carrier]
            require(len(hits) == 1 and hits[0][1] == 1, "Missing staged weak path")
            labels.append(hits[0])
    require(len({label[0] for label in labels[:2]}) == len({label[0] for label in labels[2:]}) == 1
            and labels[0][0] != labels[2][0], "The two addresses lack distinct coin labels")
    restricted = sp.Matrix([[col.get(label, 0) for col in all_columns.values()] for label in labels])
    columns = [list(all_columns).index((weak, VACANT)) for weak in WEAK]
    write = restricted[:, columns]
    require(write.H*write == sp.eye(2), "Missing staged amplitude")
    a = sp.Matrix(2, 2, sp.symbols("a:4"))
    b = sp.Matrix(2, 2, sp.symbols("b:4"))
    expected = sp.zeros(len(all_columns), 2)
    for i, index in enumerate(columns):
        expected[index, :] = ((a+b)/2)[i, :]
    require((restricted.H*sp.diag(a,b)*write - expected).applyfunc(sp.expand) == sp.zeros(49, 2),
            "Native blank projection differs for independent operators")
    # The complementary coin-parity subspace accounts for all failures on the two paths.
    dark = sp.diag(1,1,-1,-1)*write
    require(write*write.H + dark*dark.H == sp.eye(4)
            and (dark.H*sp.diag(a,b)*write - (a-b)/2).applyfunc(sp.expand) == sp.zeros(2),
            "Unaccounted return outcome")
    return np.array(write, dtype=complex)


def reference_word(turns):
    # For antipodal axes the two weak generators are -P and -(I-P);
    # their signed pi/6 pulses commute and their product is a scalar.
    phases = np.exp(-1j*np.pi/6)*EYE
    slow, fast = oriented_cell_frames()
    matches = [p for p in range(1, 12)
               if slow[:, p] == -slow[:, 0] and fast[:, p] == -fast[:, 0]]
    require(len(matches) == 1, "Port zero has no unique complementary weak projector")
    antipode = matches[0]
    require(np.allclose(turns[antipode]@turns[0], phases, atol=1e-13, rtol=0),
            "Antipodal port commands do not implement a scalar phase")
    reference = np.linalg.matrix_power(turns[antipode] @ turns[0], 3)
    require(np.allclose(reference, -1j*EYE, atol=1e-13, rtol=0), "Quadrature reference differs")
    return reference, [0, antipode]*3


def read_law(write, heralds, home, peer, reference, control="coherent"):
    """Array indexed by herald axis, reference setting, herald sign, failure/blank."""
    for pulse in (home, peer, reference):
        require(pulse.shape == (2, 2) and np.allclose(pulse.conj().T@pulse, EYE, atol=1e-13, rtol=0),
                "Local pulse must be unitary on the weak stock")
    panels = np.zeros((3, 2, 3, 2))
    for setting, plate in enumerate((EYE, reference)):
        branches = (write[:2].conj().T @ home @ write[:2],
                    write[2:].conj().T @ (plate @ peer) @ write[2:])
        if control == "coherent":
            returns = [sum(branches)]
        elif control == "coin_copy":
            returns = branches  # Each unread copy gives its own Kraus term.
        elif control == "parked":
            returns = [home]  # The single stays at home under this comparison write.
        else:
            raise ValueError("Unknown staging law")
        blank = sum(k.conj().T @ k for k in returns)
        panels[:, setting, :, 1] = np.einsum("ab,ksba->ks", blank, heralds).real
        panels[:, setting, :, 0] = np.einsum("ab,ksba->ks", EYE-blank, heralds).real
    require(np.min(panels) > -1e-13 and np.allclose(panels.sum(axis=(2,3)), 1, atol=1e-13, rtol=0),
            "Incomplete joint outcomes")
    return np.clip(panels, 0, 1)


def draw(panels, rng):
    counts = np.empty(panels.shape, dtype=np.int64)
    for index in np.ndindex(3, 2):
        cuts = np.rint(np.cumsum(panels[index].ravel())*GRID).astype(np.int64)
        require(cuts[-1] == GRID and np.all(np.diff(cuts) >= 0), "Invalid cumulative law")
        # A raw PCG word supplies an independent uniform 32-bit grid coordinate.
        raw = rng.bit_generator.random_raw(SHOTS) >> np.uint64(32)
        samples = np.searchsorted(cuts, raw, side="right")
        counts[index] = np.bincount(samples, minlength=6).reshape(3, 2)
    return counts


def decode(panels):
    """For the held singlet the source sign is minus the retained partner sign."""
    require(panels.shape == (3, 2, 3, 2) and np.isrealobj(panels)
            and np.all(panels >= 0) and np.allclose(panels.sum(axis=(2,3)), 1, atol=1e-12, rtol=0),
            "Invalid joint probabilities")
    signed = panels[:,:,:,1] - panels[:,:,:,0]
    whole = signed.sum(axis=2)
    differential = signed[:,:,0] - signed[:,:,2]
    # The Z panel supplies the scalar trace, and all three axes supply vector components.
    trace = whole[2,0] + 1j*whole[2,1]
    vector = differential[:,0] + 1j*differential[:,1]
    return trace*EYE + np.einsum("i,ijk->jk", vector, PAULI)


def run(full=False):
    addresses, heralds = source()
    write = path_embedding()
    turns = calibrated_turns()[0][::2]
    ref, word = reference_word(turns)
    menus = [(f"home/{a}", turn, EYE, "coherent") for a, turn in enumerate(turns)]
    menus += [(f"peer/{b}", EYE, turn, "coherent") for b, turn in enumerate(turns)]
    menus += [(f"both/{a}/{b}", u, v, "coherent")
              for a,u in enumerate(turns) for b,v in enumerate(turns)]
    menus += [("idle", EYE, EYE, "coherent"), ("home_quarter", ref, EYE, "coherent"),
              ("peer_quarter", EYE, ref, "coherent"), ("common_quarter", ref, ref, "coherent"),
              ("copied_idle", EYE, EYE, "coin_copy"), ("parked_idle", EYE, EYE, "parked"),
              ("dual_drive_half_turn", turns[0], ref@ref@turns[0], "coherent")]
    rng = np.random.Generator(np.random.PCG64(SEED))
    digest = sha256()
    tables, inferred, sampled, controls = {}, {}, {}, {}
    # Each menu uses eight signed statistics in [-1,1]. Rounding a cumulative
    # cut to a grid point perturbs the mean of any signed six-bin read by <=5/GRID.
    radius = sqrt(2*log(2*8*len(menus)/0.01)/SHOTS) + 5/GRID
    matrix_error = 4*radius  # Frobenius bound from four complex Pauli coefficients.
    for name, u, v, law in menus:
        panel = read_law(write, heralds, u, v, ref, law)
        exact = decode(panel)
        inferred[name] = exact
        target = u.conj().T @ v if law == "coherent" else (0*EYE if law == "coin_copy" else (1+1j)*EYE)
        require(np.linalg.norm(exact-target) < 1e-12, "Phase meter fails the gate or control")
        counts = draw(panel, rng)
        digest.update(counts.astype("<u4").tobytes())
        if full:
            tables[name] = counts.tolist()
        sampled[name] = decode(counts/SHOTS)
        require(np.linalg.norm(sampled[name]-exact) <= matrix_error, "Sampler outside simultaneous interval")
        if "/" not in name:
            controls[name] = [round(float(panel[2,k,:,1].sum()), 12) for k in range(2)]
    limit = 3*matrix_error + matrix_error**2
    # Every dual drive is held out of the one-ended calibration.
    def composition_error(readings, setting, a, b):
        prediction = readings[f"home/{a}"] @ readings[f"peer/{b}"]
        return np.linalg.norm(readings[setting] - prediction, ord=2)

    settings = [(f"both/{a}/{b}", a, b) for a, b in product(range(12), repeat=2)]
    require(all(composition_error(inferred, *setting) < 1e-12 for setting in settings)
            and abs(composition_error(inferred, "dual_drive_half_turn", 0, 0) - 2) < 1e-12,
            "Calculated joint probabilities fail the one-site composition or its half-turn control")
    misses = [composition_error(sampled, *setting) for setting in settings]
    altered = composition_error(sampled, "dual_drive_half_turn", 0, 0)
    require(max(misses) <= limit < altered, "One-end calibrations failed to discriminate the held programs")
    out = {"source_home_peer_partner": list(addresses), "staged_source_sha256": STAGED_HASH,
           "reference_ports_positive_pi_over_6": word,
           "joint_indices": ["X/Y/Z", "idle/peer_quarter", "minus/outside/plus", "nonblank/blank"],
           "menus": len(menus), "shots_per_axis_and_reference": SHOTS, "pcg64_seed": SEED,
           "seeded_draws_from_calculated_probabilities": len(menus)*6*SHOTS,
           "all_joint_counts_u32le_sha256": digest.hexdigest(),
           "calculated_joint_half_turn_distance": 2,
           "held_dual_settings": len(misses), "maximum_held_operator_discrepancy": round(float(max(misses)), 8),
           "joint_half_turn_discrepancy": round(float(altered), 8), "family_error": 0.01,
           "held_operator_error_bound": round(float(limit), 8),
           "control_unconditional_blank_idle_then_peer_reference": controls}
    if full:
        out["all_joint_counts"] = tables
    return out


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    modes = cli.add_mutually_exclusive_group()
    modes.add_argument("--outcomes", action="store_true", help="Emit all signed and nonblank count bins")
    modes.add_argument("--verify", action="store_true", help="Replay every outcome against its compact receipt")
    args = cli.parse_args()
    material = json.dumps(run(args.outcomes), indent=2) + "\n"
    if args.verify:
        require(material == (HERE / "reservoir_phase.json").read_text(encoding="utf-8"), "Phase receipt differs")
        print("Verified all dual-port readouts and the complete signed count record.")
    else:
        print(material, end="")
