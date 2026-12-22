"""Compare conjugate pairs, host returns and persistent sector marks."""
from hashlib import sha256
from pathlib import Path
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import run_cli, signed_error
from ...row_02.acquisition import histogram
from ...row_09.__main__ import frame

EDGE = (0, 1)
STOPS = (0, 1, 2, 8, 32, 128)
SHOTS = 2**24
SEEDS = (808031, 808043)


def conjugation_audit():
    """Audit equations, independently of the later simulated count banks."""
    reality = sector_leak = conjugation = 0.0
    v = np.array([1, 2j, 3 - 1j, 1j, -2, 4j], dtype=complex)
    v /= np.linalg.norm(v)
    rho = np.outer(v, v.conj())
    settings = 0
    for a, b in law.LABELLING:
        for edge in ((a, b), (b, a)):
            for s in (0.0, 0.5, math.sqrt(2)):
                ops = law.seam_kraus(edge, s)
                settings += 1
                reality = max(reality, *(float(np.max(abs(k.imag))) for k in ops))
                for k in ops:
                    sector_leak = max(sector_leak, float(np.max(abs(
                        law.SECTORS[0] @ k @ law.SECTORS[1]))), float(np.max(abs(
                        law.SECTORS[1] @ k @ law.SECTORS[0]))))
                conjugation = max(conjugation, float(np.max(abs(
                    law.channel(ops, rho.conj()) - law.channel(ops, rho).conj()))))
    if max(reality, sector_leak, conjugation) > 2e-13:
        raise ArithmeticError("the registered real, sector-preserving service changed")
    return {"oriented_contrast_settings": settings, "max_imaginary_kraus_entry": reality,
            "max_cross_sector_entry": sector_leak, "max_conjugation_residual": conjugation}


def pair_records(sector, alternating, *, dephase=False):
    """Shared fresh booking coin; orthogonal conjugates keep that coin fair."""
    modes = frame(EDGE, sector)
    v = np.kron(modes[:, 2], modes[:, 0])
    rho = np.outer(v, v.conj())
    meter = np.kron(modes, modes)
    gates = []
    for edge in (EDGE, EDGE[::-1]):
        sl = slice(3 * sector, 3 * sector + 3)
        u = law.seam_kraus(edge, math.sqrt(2))[sector][sl, sl]
        gates.append(np.kron(u, u))
    out = {}
    for n in range(max(STOPS) + 1):
        if n in STOPS:
            p = np.zeros((4, 4))
            p[:3, :3] = np.diag(meter.conj().T @ rho @ meter).real.reshape(3, 3)
            if p.min() < -2e-13 or abs(p.sum() - 1) > 2e-12:
                raise ArithmeticError("incomplete pair instrument")
            out[n] = p
        if n < max(STOPS):
            u = gates[n % 2 if alternating else 0]
            rho = (rho + u @ rho @ u.conj().T) / 2
            if dephase:
                # Declared changed channel: complete level measurement after service.
                r = meter.conj().T @ rho @ meter
                rho = meter @ np.diag(np.diag(r)) @ meter.conj().T
    return out


def local_bases():
    """Four complete qutrit analyzers, independent of the prepared pair."""
    w = np.exp(2j * np.pi / 3)
    j, k = np.indices((3, 3))
    return [np.eye(3, dtype=complex)] + [w**((a*j*j+k*j) % 3)/math.sqrt(3) for a in range(3)]


def retained_pair(sector, *, dephase=False, erase=False):
    """Actual cross-SWAP outputs followed by each sign's native product service."""
    modes = frame(EDGE, sector)
    v = np.outer(modes[:, 2], modes[:, 0])
    branches = []
    sl = slice(3*sector, 3*sector+3)
    for sign in (1, -1):
        a = (v + sign*v.T) / 2
        u = law.seam_kraus(EDGE, 0.0 if sign == 1 else math.sqrt(2))[sector][sl, sl]
        a = u @ a @ u.T
        rho = np.outer(a.ravel(), a.ravel().conj())
        if dephase:
            rho = np.diag(np.diag(rho))
        if erase:
            # Two independent complete depolarizing channels within this sector.
            # They preserve every common material rotation and both sector marks.
            rho = np.eye(9, dtype=complex) * np.trace(rho) / 9
        branches.append(rho)
    return branches


def retained_counts(rng, sector, dephase, erase=False):
    branches = retained_pair(sector, dephase=dephase, erase=erase)
    banks = []
    bounds = [[], []]
    for b in local_bases():
        meter = np.kron(b, b.conj())
        probs = np.array([np.diag(meter.conj().T @ rho @ meter).real.reshape(3, 3)
                          for rho in branches])
        bank = histogram(rng, probs, SHOTS)
        banks.append(bank)
        for sign, c in enumerate(np.asarray(bank["draws"])):
            n = int(c.sum())
            if n == 0:
                raise ArithmeticError("unresolved retained comparison branch")
            f = np.trace(c) / n
            error = signed_error(n, 4096) / 2
            bounds[sign].append([f-error, f+error])
    intervals = [[(sum(x[0] for x in row)-1)/3, (sum(x[1] for x in row)-1)/3]
                 for row in bounds]
    if (not (dephase or erase) and intervals[0][0] <= 1/3) or ((dephase or erase) and intervals[0][1] >= 1/3):
        raise ArithmeticError("retained conjugate entanglement discriminator failed")
    phi = np.eye(3).ravel()/math.sqrt(3)
    exact = [float(np.vdot(phi, rho @ phi).real/np.trace(rho).real) for rho in branches]
    return {"complete_sign_by_joint_outcome_banks": banks,
            "conditional_singlet_fidelity_intervals_99": intervals,
            "computed_singlet_fidelity": exact,
            "computed_sign_probabilities": [float(np.trace(rho).real) for rho in branches]}


def run():
    """Exact pair probabilities with complete seeded draws from those laws."""
    panels = {f"sector_{b}_{name}": pair_records(b, alternating, dephase=dephase)
              for b in (0, 1) for name, alternating, dephase in (
                  ("forward", False, False), ("alternating", True, False),
                  ("dephased_control", True, True))}
    audit = conjugation_audit()
    summaries = {}
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        rows = {}
        for name, panel in panels.items():
            rows[name] = {}
            for n, p in panel.items():
                bank = histogram(rng, p, SHOTS)
                c = np.asarray(bank["draws"])
                axis = np.array([-1, 0, 1, 0])
                signed_total = float((c * (axis[:, None] + axis[None, :])).sum() / SHOTS)
                rows[name][str(n)] = {"bank": bank,
                    "host_host_fraction": float(c[1, 1] / SHOTS),
                    "sum_of_signed_level_means": signed_total,
                    "sum_mean_error_99": 2 * signed_error(SHOTS, 4096)}
                if abs(signed_total) > 2 * signed_error(SHOTS, 4096):
                    raise ArithmeticError("conjugate pair mean misses zero")
                if c[3].sum() + c[:, 3].sum():
                    raise ArithmeticError("a sector mark changed")
        retained = {f"sector_{b}_{arm}": retained_counts(rng, b, dephase, erase)
                    for b in (0, 1) for arm, dephase, erase in (
                        ("retained", False, False), ("dephased", True, False), ("erased", False, True))}
        labs.append({"seed": seed, "panels": rows, "retained_comparison": retained})
    for name, panel in panels.items():
        summaries[name] = {"host_host_at_128": panel[128][1, 1],
            "all_pair_probabilities": {str(n): p.tolist() for n, p in panel.items()},
            "opposite_sector_probability": max(float(p[3].sum() + p[:, 3].sum())
                                               for p in panel.values())}
    if summaries["sector_0_alternating"]["host_host_at_128"] < 0.05:
        raise ArithmeticError("the host-return counterexample was lost")
    # Both controls represent a host return. Only one supplies a radiation record.
    # They are detector controls, not native photon channels.
    controls = {"host_reset_without_radiation": [0.0, 1.0, 0.0, 0.0],
                "supplied_pair_to_two_radiation_tags": [0.5, 0.0, 0.5, 0.0],
                "supplied_pair_to_three_radiation_tags": [0.5, 0.0, 0.0, 0.5]}
    here = Path(__file__).resolve().parent
    inputs = {"instrument": here / "__main__.py", "protocol": here / "PROTOCOL.md",
              "design": here.parents[1] / "row_08/DESIGN.md",
              "frame": here.parents[1] / "row_09/__main__.py"}
    return {"schema": "oph.mv.pair_return.v1", "law": law.NAME,
        "law_sha256": sha256(Path(law.__file__).read_bytes()).hexdigest(),
        "input_sha256": {k: sha256(p.read_bytes()).hexdigest() for k, p in inputs.items()},
        "shots": SHOTS, "stops": STOPS, "audit": audit,
        "levels": ["minus", "axial_host", "plus", "other_sector"],
        "summary": summaries, "labs": labs,
        "retained_comparison_member": "Full cross-SWAP outputs continue into the sign-conditioned service; the ordinary delivered-register experiment retains its separate probabilities.",
        "detector_control_outcomes": ["pair", "host_no_radiation", "host_two_tags", "host_three_tags"],
        "supplied_detector_control_probabilities": controls,
        "native_radiation_readout": "No calibrated radiation detector is implemented by this contact.",
        "sector_theorem_scope": "Every finite word of registered sector-preserving Kraus branches, including adaptive public bookings."}


if __name__ == "__main__":
    run_cli(__file__, run)
