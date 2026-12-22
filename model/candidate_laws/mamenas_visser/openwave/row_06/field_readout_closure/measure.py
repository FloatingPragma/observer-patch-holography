"""Read two collective spin factors of one retained charged exterior bond."""

import argparse
import gzip
import json
import math
from hashlib import sha256
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_06.coherent_ring.measure import (
    align_source,
)
from model.candidate_laws.mamenas_visser.openwave.observer_metrology.electron_spin import (
    __main__ as charged,
)
from model.candidate_laws.mamenas_visser.openwave.row_06.transverse_doublet.measure import (
    triad,
)
from model.candidate_laws.mamenas_visser.openwave.row_07.whole_exchange.exchange import (
    reference_rotation,
)

HERE = Path(__file__).resolve().parent
STARTS, SEEDS = 2**20, (650051, 650053)
EYE = np.eye(3)
IDENTITY = np.eye(9)
SWAP = IDENTITY.reshape(3, 3, 9).transpose(1, 0, 2).reshape(9, 9)
SINGLET = EYE.reshape(9) / math.sqrt(3)
ODD = (IDENTITY - SWAP) / 2
EVEN = (IDENTITY + SWAP) / 2
PASS = ODD + np.outer(SINGLET, SINGLET)
KAPPA = math.sqrt(3 / 8)
A, B = (1 + KAPPA) / 2, (1 - KAPPA) / 2
ADMIT = (
    "source refusal",
    "positive retained hub",
    "negative retained hub",
    "positive donation even bond",
    "negative donation even bond",
    "positive donation odd bond",
    "negative donation odd bond",
)


def squared(x):
    return float(np.vdot(x, x).real)


def norm(x):
    return float(np.linalg.norm(x, ord=2))


def rot(axis, angle):
    h = law.hat(axis)
    return EYE + math.sin(angle) * h + (1 - math.cos(angle)) * h @ h


def collective_algebra():
    j = [1j * law.hat(axis) for axis in EYE]
    total = [PASS @ (np.kron(h, EYE) + np.kron(EYE, h)) @ PASS for h in j]
    relative = [KAPPA * PASS @ (np.kron(h, EYE) - np.kron(EYE, h)) @ PASS for h in j]
    factors = [
        [(t + sign * v) / 2 for t, v in zip(total, relative, strict=True)]
        for sign in (1, -1)
    ]
    left, right = factors
    residual = [norm(PASS @ PASS - PASS), norm(PASS @ ODD - ODD)]
    for f in factors:
        residual.append(norm(sum(h @ h for h in f) - 3 * PASS / 4))
        for i in range(3):
            for k in range(3):
                residual.append(
                    norm(f[i] @ f[k] + f[k] @ f[i] - (PASS / 2 if i == k else 0))
                )
                residual.append(norm(left[i] @ right[k] - right[k] @ left[i]))
            m, n = (i + 1) % 3, (i + 2) % 3
            residual.append(norm(f[m] @ f[n] - f[n] @ f[m] - 1j * f[i]))
            residual.append(norm(SWAP @ left[i] @ SWAP - right[i]))
    assert max(residual) < 5e-14
    return left, right, max(residual)


def segment(axis, angle, n, rates, coarse):
    m = np.kron(rot(axis, angle * rates[0] / n), rot(axis, angle * rates[1] / n))
    if coarse:
        m = PASS @ m @ PASS
    return np.linalg.matrix_power(m, n)


def interferometer(psi, spec, x, y, *, direct=False):
    n, rates, coarse, collinear = spec
    axes = [x, x if collinear else y]
    v, refused = psi, []
    word = ((axes[0], 1), (axes[1], 1), (axes[0], -1), (axes[1], -1))
    if direct:
        word = ((x, 0.5),) * 4
        if not coarse:
            # Use the registered half-turn permutation twice. The last two gates are idle.
            n, word = 1, ((x, 1), (x, 1), (x, 0), (x, 0))
    for axis, signed in word:
        next_v = segment(axis, signed * math.pi, n, rates, coarse) @ v
        refused.append((squared(v) - squared(next_v)) / 2)
        v = next_v
    signal = np.vdot(psi, v)
    banks = {}
    for q, component in (("X", signal.real), ("Y", signal.imag)):
        bright = (1 + squared(v) + 2 * component) / 4
        dark = (1 + squared(v) - 2 * component) / 4
        banks[q] = dict(
            zip(
                (
                    "leg 1 refusal",
                    "leg 2 refusal",
                    "leg 3 refusal",
                    "leg 4 refusal",
                    "bright",
                    "dark",
                ),
                [*refused, bright, dark],
                strict=True,
            )
        )
    return banks, [float(signal.real), float(signal.imag), squared(v)]


def self_flags(rho):
    """Two independent copies of a normalized local marginal, using Born SWAP parity."""
    normalized = rho / np.trace(rho).real
    plus = min(1.0, (1 + squared(normalized)) / 2)
    return ((1, plus), (-1, 1 - plus))


def booking(parity, aa, bb):
    return "negative" if parity == -1 and (aa == 1 or bb == 1) else "positive"


def crossed(psi, eta, registered, read_frame):
    """Keep the independent AA, BB and retained AB records on the same pure two-port input."""
    matrix = psi.reshape(3, 3)
    flags_a = self_flags(matrix @ matrix.conj().T)
    flags_b = self_flags(matrix.T @ matrix.conj())
    out = {}
    for aa, wa in flags_a:
        for bb, wb in flags_b:
            for parity in (1, -1):
                name = booking(parity, aa, bb)
                instrument = (
                    math.sqrt((1 + parity * eta) / 2) * EVEN
                    + math.sqrt((1 - parity * eta) / 2) * ODD
                )
                native, passive = registered[name], read_frame[name].T
                turned = np.kron(native, native) @ instrument @ psi
                out[f"{aa},{bb},{parity}"] = (
                    math.sqrt(wa * wb) * np.kron(passive, passive) @ turned
                )
    return out


def endpoint_table(states, modes):
    axis_basis = np.kron(modes, modes)
    weights = {}
    for sign, v in states.items():
        for j, weight in enumerate(abs(axis_basis.conj().T @ v) ** 2):
            weights[f"{sign}/{(1, 0, -1)[j // 3]}/{(1, 0, -1)[j % 3]}"] = float(weight)
    return weights


def receiver_table(states, modes, receiver_turns):
    """One registered contact of endpoint A with a fresh tracial first-triplet receiver."""
    weights = {}
    for core_sign, v in states.items():
        m = v.reshape(3, 3)
        rho = m @ m.conj().T
        incoming = np.kron(rho, EYE / 3)
        for aa, wa in (
            self_flags(rho) if np.trace(rho).real > 1e-24 else ((1, 0.0), (-1, 0.0))
        ):
            for bb, wb in self_flags(EYE / 3):
                for parity, projector in ((1, EVEN), (-1, ODD)):
                    u, frame = receiver_turns[booking(parity, aa, bb)]
                    turns = np.kron(u, u)
                    branch = turns @ projector @ incoming @ projector @ turns.conj().T
                    receiver = np.trace(branch.reshape(3, 3, 3, 3), axis1=0, axis2=2)
                    basis = frame @ modes
                    diag = np.diag(basis.conj().T @ receiver @ basis).real
                    for value, weight in zip((1, 0, -1), diag, strict=True):
                        weights[f"{core_sign}/{aa},{bb},{parity}/{value}"] = float(
                            wa * wb * weight
                        )
    return weights


def chamber(psi, left, right, lz, rz, z, modes, active, passive, receiver):
    laws, metrics = {}, {}
    for hand, rates in (("left", left), ("right", right)):
        x = triad(z)[0]
        prep = segment(x, math.pi, 128, rates, True) @ psi
        mass = squared(prep)
        metrics[hand + " preparation pass"] = mass
        metrics[hand + " twice Lz and Rz"] = [
            float(2 * np.vdot(prep, h @ prep).real / mass) for h in (lz, rz)
        ]
        for operation, eta in (("open", None), ("weak", 0.6), ("sharp", 1.0)):
            states = (
                {"unchecked": prep}
                if eta is None
                else crossed(prep, eta, active, passive)
            )
            for sensor, table in (
                ("endpoints", endpoint_table(states, modes)),
                ("receiver", receiver_table(states, modes, receiver)),
            ):
                laws[f"hand/{hand}/{operation}/{sensor}"] = {
                    "preparation refusal": 1 - mass,
                    **table,
                }
        # Reverse the passive detector frames by a fixed physical cell half-turn on all the readouts.
        h = rot(x, math.pi)
        turned_basis = h @ modes
        transformed = {"unchecked": np.kron(h, h) @ prep}
        laws[f"hand/{hand}/frame/endpoints"] = {
            "preparation refusal": 1 - mass,
            **endpoint_table(transformed, turned_basis),
        }
    for action in ("open", "weak", "sharp", "frame"):
        for sensor in (
            ("endpoints",) if action == "frame" else ("endpoints", "receiver")
        ):
            a, b = (laws[f"hand/{k}/{action}/{sensor}"] for k in ("left", "right"))
            metrics[f"{action} {sensor} TV given accepted pulse"] = float(
                sum(abs(a[k] - b[k]) for k in a) / (2 * mass)
            )
    return laws, metrics


def phase_calibration(psi, tangent, active, passive):
    """Exploratory check prompted by the public replica bits. Rephase just the singlet."""
    prep = segment(tangent, math.pi, 128, (A, B), True) @ psi
    mass = squared(prep)
    component = SINGLET * np.vdot(SINGLET, prep)
    laws, readings = {}, {}
    for name, phase in (
        ("zero", 1),
        ("quarter", 1j),
        ("opposite-quarter", -1j),
        ("half", -1),
    ):
        wave = prep + (phase - 1) * component
        words = crossed(wave, 1, active, passive)
        table = {k: squared(v) for k, v in words.items()}
        readings[name] = [
            sum(v for k, v in table.items() if k.split(",")[0] == "1") / mass,
            sum(v for k, v in table.items() if k.split(",")[2] == "1") / mass,
        ]
        laws["phase/" + name] = {"preparation refusal": 1 - mass, **table}
    return laws, readings


def instrument(edge):
    swings, charts = {}, {}
    for name, contrast in (("positive", 0.0), ("negative", math.sqrt(2))):
        operators = law.seam_kraus(edge, contrast)
        u = operators[0][:3, :3]
        chart = reference_rotation(edge, 0, contrast)
        np.testing.assert_allclose(chart, u, atol=1e-13, rtol=0)
        np.testing.assert_allclose(operators[1][:, :3], 0, atol=1e-13, rtol=0)
        np.testing.assert_allclose(
            np.kron(u, u) @ PASS, PASS @ np.kron(u, u), atol=1e-13
        )
        swings[name], charts[name] = u, chart
    return swings, charts


def spatial_addresses(x, y):
    vectors = law.port_vectors()[0]
    maps = []
    for axis in (x, y):
        moved = (rot(axis, math.pi) @ vectors.T).T
        permutation = np.argmin(
            np.linalg.norm(moved[:, None] - vectors, axis=2), axis=1
        )
        np.testing.assert_allclose(moved, vectors[permutation], atol=1e-12, rtol=0)
        assert set(permutation) == set(range(12)) and np.all(
            permutation[permutation] == np.arange(12)
        )
        maps.append(permutation)
    a, b = maps
    assert np.array_equal(a[b], b[a]) and np.any(a != b)
    return [p.tolist() for p in maps]


def run():
    tag, survival, clocks, ring, core, host, _, _, _ = align_source()
    x, y, z = triad(host)
    modes = np.column_stack(
        ((x + 1j * y) / math.sqrt(2), z, (x - 1j * y) / math.sqrt(2))
    )
    left, right, error = collective_algebra()
    lz, rz = (sum(c * h for c, h in zip(z, f, strict=True)) for f in (left, right))
    edge, neighbour = ring[:2], (ring[0], ring[-1])
    active, passive = instrument(edge)
    ru, rc = instrument(neighbour)
    receiver = {s: (ru[s], rc[s]) for s in ru}
    delivered = np.kron(core, host)
    odd = crossed(delivered, 1, active, passive)["1,1,-1"]
    np.testing.assert_allclose(squared(odd), 0.5, atol=1e-13)
    psi = odd / math.sqrt(squared(odd))
    for h in (lz, rz):
        np.testing.assert_allclose(2 * h @ psi, psi, atol=1e-12)
    global_x, global_y = EYE[:2]
    perms = spatial_addresses(global_x, global_y)
    specs = {f"left-{n}": (n, (A, B), True, False) for n in (1, 8, 32, 128)}
    specs.update(
        {
            "right-128": (128, (B, A), True, False),
            "spatial": (1, (1, 1), False, False),
            "unfiltered": (1, (A, B), False, False),
            "collinear": (128, (A, B), True, True),
        }
    )
    laws, fringe = {}, {}
    for name, spec in specs.items():
        banks, fringe[name] = interferometer(psi, spec, global_x, global_y)
        for quadrature, probs in banks.items():
            laws[f"fringe/{name}/{quadrature}"] = probs
    p, metrics = chamber(
        psi, (A, B), (B, A), lz, rz, z, modes, active, passive, receiver
    )
    laws.update(p)
    phases, replica = phase_calibration(psi, x, active, passive)
    laws.update(phases)
    direct = {}
    for name, rates, coarse in (
        ("left", (A, B), True),
        ("right", (B, A), True),
        ("spatial", (1, 1), False),
    ):
        banks, direct[name] = interferometer(
            psi, (32, rates, coarse, False), global_x, global_y, direct=True
        )
        for q, prob in banks.items():
            laws[f"direct/{name}/{q}"] = prob
    weights = np.array(
        [1 - survival, survival / 4, survival / 4, *[survival / 8] * 4], dtype=float
    )
    raw = {}
    for seed, phase_seed, direct_seed in zip(
        SEEDS, (650071, 650081), (650101, 650107), strict=True
    ):
        main_rng, phase_rng, direct_rng = (
            np.random.default_rng(s) for s in (seed, phase_seed, direct_seed)
        )
        for name, probs in laws.items():
            rng = {"phase": phase_rng, "direct": direct_rng}.get(
                name.split("/")[0], main_rng
            )
            born = np.array(list(probs.values()))
            if abs(born.sum() - 1) > 2e-10 or np.min(born) < -2e-11:
                raise ValueError((name, born))
            born = np.where(abs(born) < 1e-12, 0, born)
            counts = rng.multinomial(STARTS, weights)
            terminal = rng.multinomial(counts[-2:].sum(), born / born.sum())
            raw[f"{seed}/{name}"] = {
                "source": counts.tolist(),
                "outcomes": dict(zip(probs, terminal.tolist(), strict=True)),
            }
    encoded = (json.dumps(raw, sort_keys=True, separators=(",", ":")) + "\n").encode()
    out = {
        "schema": "mv.field_readout.v1",
        "charged_tag": tag,
        "source_opportunities": clocks,
        "source_survival": survival,
        "ring": ring,
        "source_axis": z.tolist(),
        "donor_bond": list(edge),
        "receiver_bond": list(neighbour),
        "source_bins": ADMIT,
        "starts_per_bank": STARTS,
        "seeds": SEEDS,
        "exploratory_phase_seeds": [650071, 650081],
        "phase_self_positive_cross_positive": replica,
        "exploratory_direct_turn_seeds": [650101, 650107],
        "direct_turn_real_imag_survival": direct,
        "physical_half_turns_address_maps": perms,
        "collective_algebra_max_operator_residual": format(error, ".3e"),
        "archive_sha256": {
            "daughter": charged.ROLE_HASH,
            "cyclic": charged.CYCLIC_HASH,
        },
        "fringe_real_imag_signal_survival": fringe,
        "addressed_measurements": metrics,
        "raw_uncompressed_sha256": sha256(encoded).hexdigest(),
    }
    return out, encoded


def rounded(x):
    if isinstance(x, dict):
        return {k: rounded(v) for k, v in x.items()}
    if isinstance(x, (tuple, list)):
        return [rounded(v) for v in x]
    if isinstance(x, float):
        return round(x, 12) + 0.0
    return x


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt, evidence = run()
    result = json.dumps(rounded(receipt), indent=2, allow_nan=False) + "\n"
    target, raw = HERE / "results.json", HERE / "records.json.gz"
    if args.write:
        target.write_text(result)
        raw.write_bytes(gzip.compress(evidence, mtime=0))
    elif target.read_text() != result or gzip.decompress(raw.read_bytes()) != evidence:
        raise SystemExit("Regeneration differs from the preserved receipt")
    print(
        "Reproduced both laboratories' full source, path, endpoint and receiver records."
    )
