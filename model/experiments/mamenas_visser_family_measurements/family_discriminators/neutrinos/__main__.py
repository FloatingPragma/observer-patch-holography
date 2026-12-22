"""Read remote neutral tags after a gateway resource and a conclusive public comparison."""

import argparse
from functools import cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.experiments.mamenas_visser_family_measurements.assignments.leptons.__main__ import (
    current_pointer,
)
from model.experiments.mamenas_visser_family_measurements.family_hypotheses.neutrinos.__main__ import (
    FOURIER,
    spin_axes,
)
from model.experiments.mamenas_visser_family_measurements.neutrinos.__main__ import (
    tag_basis,
)
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.rest_mass.__main__ import (
    material,
)
from . import relay

HERE = Path(__file__).resolve().parent
SHOTS = 2**23
BOOK = 2**26
LIMIT = 65536
ALPHA = 0.01
SEEDS = (817321, 817337)
CUTS = (0, 1, 2, 4, 8, 16)


def draw(rng, probabilities):
    p = np.asarray(probabilities).real
    if not np.isclose(p.sum(), 1, atol=2e-11, rtol=0) or p.min() < -2e-12:
        raise ArithmeticError("Lost a relay outcome.")
    p = np.maximum(0, p.round(13)).ravel()
    return rng.multinomial(SHOTS, p / p.sum()).reshape(np.shape(probabilities))


@cache
def interval(count):
    count = int(count)
    tail = ALPHA / (2 * LIMIT)
    return (
        float(beta.ppf(tail, count, SHOTS - count + 1)) if count else 0.0,
        float(beta.ppf(1 - tail, count + 1, SHOTS - count)) if count < SHOTS else 1.0,
    )


def basis_read(rho, frame):
    return np.diag(frame.conj().T @ rho @ frame).real


def source():
    data = sphere.EXCERPT.read_bytes()
    src = json.loads(data)
    peer = next(p for p in src["peers"] if p["port"] == 3)
    word = sphere.first_word(src)
    if (
        peer["peer_cell"],
        peer["peer_port"],
        peer["peer_sector"],
        word[6],
        word[3],
    ) != (268435456, 0, 0, 0, 0):
        raise ArithmeticError("The gateway addresses or enrolled sectors changed.")
    turn, active = material(sphere.steps(src), 6, 0, np.sqrt(2))
    return turn.real, {
        "archive_sha256": sha256(data).hexdigest(),
        "source_port": 6,
        "resource_port": 3,
        "remote": peer,
        "source_incident_active": active,
    }


def tomograph(rng, turn):
    frames = [spin_axes(v) for v in np.eye(3)]
    h = np.array(
        [
            [draw(rng, abs(d.conj().T @ turn @ s[:, 0]) ** 2) for s in frames]
            for d in frames
        ]
    )
    signed = (h[:, :, 0] - h[:, :, 2]) / SHOTS
    a, _, b = np.linalg.svd(signed)
    fit = a @ np.diag([1, 1, np.linalg.det(a @ b)]) @ b
    return fit, h.tolist()


def score(counts_by_basis):
    p_lowers, error_uppers, rates, difference_uppers = [], [], {}, []
    for basis, data in counts_by_basis.items():
        # tag x first refusal/accepted x distant outcome
        h = np.asarray(data)
        a = h[:, -1, :]
        n = a.sum(axis=1)
        wrong = n - a.diagonal()
        p_lowers.append(np.mean([interval(v)[0] for v in n]))
        error_uppers.append(np.mean([interval(v)[1] for v in wrong]))
        rates[basis] = {
            "accepted": int(n.sum()),
            "all_starts": 3 * SHOTS,
            "conditional_correct": float(a.trace() / n.sum()) if n.sum() else None,
            "errors_per_start": float(wrong.sum() / (3 * SHOTS)),
        }
        unannounced = h.sum(axis=1)
        bounds = np.array([[interval(c) for c in row] for row in unannounced])
        difference_uppers.append(
            np.max(bounds[:, :, 1].max(axis=0) - bounds[:, :, 0].min(axis=0))
        )
    p = max(p_lowers)
    e = sum(error_uppers)
    return {
        "basis": rates,
        "both_basis_success_lower": round(float(p), 9),
        "unnormalized_classical_excess_lower": round(float(2 * p / 3 - e), 9),
        "conditional_process_fidelity_lower": round(float(max(0, 1 - e / p)), 9)
        if p
        else 0,
        "withheld_message_tag_variation_upper": round(float(max(difference_uppers)), 9),
    }


def resource_read(rng, retained, failures, frames):
    out, errs, passed = {}, [], []
    fail = [np.trace(r).real for r in failures]
    for name, frame in frames.items():
        analyzer = np.kron(frame.conj(), frame)
        bank = draw(rng, np.r_[fail, basis_read(retained, analyzer)])
        h = bank[-9:].reshape(3, 3)
        err = int(h.sum() - h.trace())
        passed.append(interval(int(h.sum()))[0])
        errs.append(interval(err)[1])
        out[name] = {
            "preparation_refusals": bank[:-9].tolist(),
            "accepted_joint": h.tolist(),
        }
    return {
        "counts": out,
        "conditional_trace_fidelity_lower": round(
            max(0, 1 - sum(errs) / max(passed)), 9
        ),
    }


def signed_read(rng, ends, frame, enabled):
    turn = np.eye(3, dtype=complex)
    if enabled:
        turn[:2, :2] = np.array([[1, -1j], [-1j, 1]]) / np.sqrt(2)
    rate = abs(current_pointer(turn, 0)[:, 0].reshape(3, 5)) ** 2
    p = []
    for rho in ends:
        tags = basis_read(rho, frame)
        p.append(
            [*(rate[1, 1] * tags), *(rate[1, 4] * tags), rate[0].sum() * tags.sum()]
        )
    return draw(rng, p).tolist()


def instrument(
    rng,
    sender,
    receiver,
    resource,
    effects,
    early=(),
    sacrificial=False,
    daughter=False,
):
    raw = {}
    daughters = {}
    for basis, z in sender.items():
        tables = []
        for tag in range(3):
            v = z[:, tag]
            ends = [
                *early,
                *relay.admissions(
                    effects, np.outer(v, v.conj()), resource, sacrificial
                ),
            ]
            rows = [basis_read(r, receiver[basis]) for r in ends]
            tables.append(draw(rng, rows).tolist())
            if basis == "Z" and daughter:
                daughters[str(tag)] = {
                    arm: signed_read(rng, ends, receiver["Z"], enabled)
                    for arm, enabled in (("pulse", True), ("off", False))
                }
        raw[basis] = tables
    out = {"tag_x_first_refusal_then_pass_x_far_tag": raw, "inference": score(raw)}
    if daughter:
        out["daughter_outcomes"] = (
            "correct pointer tags 0,1,2; opposite pointer tags 0,1,2; unconverted"
        )
        out["daughter_counts"] = daughters
    return out


def station(seed, source_turn, geometric, one):
    rng = np.random.default_rng(seed)
    twists, calibration = relay.calibration(rng, BOOK)
    local_plus, local_minus = relay.menus(twists)
    local = relay.effects(local_plus, 64)
    fitted, calcounts = tomograph(rng, source_turn)
    z = source_turn @ tag_basis()
    zr = fitted @ tag_basis()
    sender = {"Z": z, "X": z @ FOURIER}
    receiver = {"Z": zr, "X": zr @ FOURIER}
    correlated = (
        sum((np.outer(v, v.conj()) for v in (np.kron(t.conj(), t) for t in z.T))) / 3
    )
    arms = {}

    def test(name, resource, filters, **options):
        arms[name] = instrument(rng, sender, receiver, resource, filters, **options)

    for n in CUTS:
        test(f"geometric_{n}", relay.TRACE, geometric[: n + 1])
        test(f"incident_{n}", relay.TRACE, local[: n + 1])
    test("incident_64", relay.TRACE, local)
    test("single_axis_16", relay.TRACE, one)
    test("exact_trace", relay.TRACE, [relay.TRACE])
    test("dephased_resource", correlated, local)
    test("independent_resource", relay.I9 / 9, local)
    # The ordinary native sign uses fresh independent A and isotropic B stocks.
    # Its terminal sign has probability 2/3; it does not measure either delivered port.
    test(
        "native_booking",
        relay.TRACE,
        [(2 / 3) * relay.I9],
        sacrificial=True,
        daughter=True,
    )
    test("sacrificial_filter", relay.TRACE, local, sacrificial=True, daughter=True)
    test("no_flag", relay.TRACE, [relay.I9])
    resources = {}
    for depth in (16, 64):
        stock, early = relay.prepare_pair(local_plus, local_minus, depth)
        resources[str(depth)] = resource_read(rng, stock, early, receiver)
        test(
            f"product_gateway_{depth}",
            stock,
            local[: depth + 1],
            early=early,
            daughter=depth == 64,
        )
    return {
        "seed": seed,
        "calibration": calibration,
        "source_tomography_counts": calcounts,
        "resource_calibration": resources,
        "settings": arms,
    }


def run():
    turn, info = source()
    plus, _ = relay.menus(relay.halfturns())
    geometric = relay.effects(plus, 16)
    for n, effect in enumerate(geometric):
        if not np.allclose(
            effect, relay.TRACE + (3 / 5) ** n * relay.FIVE, atol=2e-12, rtol=0
        ):
            raise ArithmeticError("Twofold filter failed its exact prediction.")
    one = relay.effects(plus[:1], 16)
    return {
        "schema": "oph.mv.neutral-gateway-relay.v1",
        "starts_per_input": SHOTS,
        "sources": info,
        "protocol_sha256": {
            f: sha256((HERE / f).read_bytes()).hexdigest()
            for f in ("PROTOCOL.md", "DEPTH_PROTOCOL.md")
        },
        "sites": "A=cell0:6, B=cell0:3, C=cell268435456:0. Each comparison acts on AB or BC only.",
        "record_order": "Gateway preparation first refusals, local analyzer first refusals, final success. All categories retain Bob's readout.",
        "confidence": 1 - ALPHA,
        "elementary_budget": LIMIT,
        "labs": [station(seed, turn, geometric, one) for seed in SEEDS],
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--verify-archive", type=Path)
    args = ap.parse_args()
    if args.verify_archive and sphere.extract(args.verify_archive) != json.loads(
        sphere.EXCERPT.read_bytes()
    ):
        raise SystemExit("Gateway excerpt differs from the original sphere archive.")
    result = run()
    path = HERE / "results.json"
    if args.check:
        if json.loads(path.read_bytes()) != result:
            raise SystemExit("Neutral relay records differ.")
        print("Both gateway resource and relay records reproduced.")
    else:
        path.write_text(json.dumps(result, indent=1) + "\n")
        print(path)


if __name__ == "__main__":
    main()
