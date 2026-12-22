"""Two local native comparisons using a shared herald from real sphere returns."""

import argparse
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.observer_metrology.charge.balance import (
    ROTOR,
    kick_probabilities,
)
from model.candidate_laws.mamenas_visser.openwave.row_01.__main__ import cell_geometry
from model.candidate_laws.mamenas_visser.openwave.row_01.separated_caps.__main__ import (
    TAPE,
    physical_release,
)
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
SEEDS = (740221, 740229)
STARTS = 2**24
ARMS = ("native", "marginal_release", "parked", "scramble_right")
HANDS = ("++", "+-", "-+", "--")
SIGNS = (-1, 1)
CODES = tuple(product(SIGNS, repeat=7))
SWAP = np.eye(9).reshape(3, 3, 3, 3).swapaxes(0, 1).reshape(9, 9)
PROJ = {s: (np.eye(9) + s * SWAP) / 2 for s in SIGNS}
EFFECTS = {(a, b): np.kron(PROJ[a], PROJ[b]) for a, b in product(SIGNS, repeat=2)}


def packet(value):
    return json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n"


def rounded(value):
    return np.asarray(value).round(14).tolist()


def trace(left, right):
    return float(np.einsum("ij,ji", left, right).real)


def marginals(joint):
    four = joint.reshape(3, 3, 3, 3)
    return np.einsum("ibjb->ij", four), np.einsum("aiaj->ij", four)


def sphere_donors():
    excerpt = json.loads(rest.sphere.EXCERPT.read_bytes())
    sectors = rest.sphere.first_word(excerpt)
    tape = rest.sphere.steps(excerpt)
    edges = sorted(law.LABELLING)
    a, b = next((i, j) for i, j in edges if sectors[i] == sectors[j] == 0)

    def neighbors(port):
        return sorted(int(y if x == port else x) for x, y in edges if port in (x, y))

    left = next(p for p in neighbors(a) if p != b)
    right = next(p for p in neighbors(b) if p not in (a, left))
    donors = []
    fired = []
    for port in (a, b):
        formation, ticks = rest.material(tape, port, sectors[port], math.sqrt(2))
        vector = formation[:, 0]
        np.testing.assert_allclose(vector.imag, 0, atol=1e-12, rtol=0)
        assert abs(np.vdot(vector, vector) - 1) < 1e-12
        donors.append(vector.real)
        fired.append(ticks)
    unitary = law.seam_kraus((a, b), math.sqrt(2))[0][:3, :3]
    np.testing.assert_allclose(unitary.imag, 0, atol=1e-12, rtol=0)
    return (a, b), (left, right), donors, unitary.real, fired


def herald_classes(donors, unitary, arm):
    reagent = np.kron(*donors)
    out = {}
    for s in SIGNS:
        ket = PROJ[s] @ reagent
        weight = float(np.vdot(ket, ket).real)
        if min(weight, 1 - weight) < 1e-10:
            raise ValueError("one of the two relay preparations cannot be compared")
        ket /= math.sqrt(weight)
        if s < 0 and arm != "parked":
            ket = np.kron(unitary, unitary) @ ket
        rho = np.outer(ket, ket.conj())
        if arm == "marginal_release":
            rho = np.kron(*marginals(rho))
        out[s] = weight, rho
    return out


def distribution(arms, probes):
    left, right = probes
    probabilities = {}
    for herald, (weight, relay) in arms.items():
        left_half, right_half = marginals(relay)
        self_means = [trace(x, x) for x in (left_half, left, right_half, right)]
        joint = np.kron(np.kron(left, relay), right)
        cross = {key: trace(effect, joint) for key, effect in EFFECTS.items()}
        for h, dl, tl, cl, dr, tr, cr in CODES:
            if h != herald:
                continue
            singles = math.prod(
                (1 + s * m) / 2
                for s, m in zip((dl, tl, dr, tr), self_means, strict=True)
            )
            probabilities[(h, dl, tl, cl, dr, tr, cr)] = (
                weight * cross[cl, cr] * singles
            )
    p = np.array([probabilities[code] for code in CODES])
    assert abs(p.sum() - 1) < 1e-11 and np.min(p) > -1e-12
    p = np.maximum(p, 0)
    return p / p.sum()


def momentum_standards(rng):
    bins = np.rint(np.fft.fftfreq(ROTOR) * ROTOR).astype(int)
    out = {}
    for name, kicks in {
        "texture": (0, 0),
        "marker_left": (2, 0),
        "two_half_kicks": (1, 1),
    }.items():
        laws = [kick_probabilities(0, k) for k in kicks]
        for p, k in zip(laws, kicks, strict=True):
            np.testing.assert_allclose(p, bins == k, rtol=0, atol=1e-12)
        pair = np.kron(*laws)
        draws = rng.multinomial(STARTS, pair / pair.sum()).reshape(ROTOR, ROTOR)
        out[name] = [
            [int(bins[i]), int(bins[j]), int(draws[i, j])]
            for i, j in zip(*np.nonzero(draws), strict=True)
        ]
    return out


def acquire():
    edge, ports, donors, unitary, fired = sphere_donors()
    vertices, _ = cell_geometry()
    returned = json.loads(TAPE.read_bytes())
    upstream = HERE.parent / "retained_winding/results.json"
    winding = json.loads(upstream.read_bytes())
    receipt = {
        "study": "Relative winding with native, spatially separated comparisons",
        "row": "OW-01",
        "local_grade": "partial",
        "full_criterion": "HOLD",
        "domain": "Sector-zero returned texture pair and real level-13 reporter donors; Q=0",
        "starts_per_setting": STARTS,
        "seam": edge,
        "probe_ports": ports,
        "source_sha256": {
            str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest()
            for p in (rest.sphere.EXCERPT, TAPE, upstream)
        },
        "sphere_active_bookings": fired,
        "sphere_rays": rounded(donors),
        "negative_turn": rounded(unitary),
        "sign_order": [
            "relay_AB",
            "left_donor_self",
            "left_texture_self",
            "left_AB",
            "right_donor_self",
            "right_texture_self",
            "right_AB",
        ],
        "code_order": "lexicographic, minus preceding plus",
        "constant_records": {
            "relay_self_A": 1,
            "relay_self_B": 1,
            "native_texture_sector_outputs": [0, 0, 0, 0],
            "native_texture_regional_momentum_bins": [0, 0],
        },
        "experiments": [],
    }
    raw = {}
    for seed, old, known in zip(SEEDS, returned["labs"], winding["labs"], strict=True):
        rng = np.random.default_rng(seed)
        positive = physical_release(vertices, old["public_tape"][:90], True)
        # The reflected laboratory loading is the conjugate of the positive
        # loading in the common real frame; its measured winding comes from the
        # previously recorded closed-face experiment on this same preparation.
        probes = [positive[i] for i in ports]
        winding_signs = [
            known["readings"][name]["winding"]["integer"]
            for name in ("release", "conjugate")
        ]
        if known["source_seed"] != old["seed"] or winding_signs != [1, -1]:
            raise ValueError("wrong winding release or conjugate")
        records = {}
        for arm in ARMS:
            relays = herald_classes(donors, unitary, arm)
            for hands in HANDS:
                chosen = [
                    rho if h == "+" else rho.conj()
                    for rho, h in zip(probes, hands, strict=True)
                ]
                if arm == "scramble_right":
                    chosen[1] = (chosen[1] + chosen[1].conj()) / 2
                prob = distribution(relays, chosen)
                records[arm + "/" + hands] = rng.multinomial(STARTS, prob).tolist()
        raw[str(seed)] = {"counts": records, "rotors": momentum_standards(rng)}
        receipt["experiments"].append(
            {
                "seed": seed,
                "winding_release_seed": old["seed"],
                "closed_windings": winding_signs,
                "positive_probe_real": rounded([x.real for x in probes]),
                "positive_probe_imag": rounded([x.imag for x in probes]),
            }
        )
    banks = packet(raw)
    receipt["raw_sha256"] = sha256(banks.encode()).hexdigest()
    return packet(receipt), banks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for name, contents in zip(("results.json", "counts.json"), acquire(), strict=True):
        path = HERE / name
        if args.write:
            path.write_text(contents)
        elif contents != path.read_text():
            raise SystemExit(f"{name} differs from the regenerated experiment")
    print(
        "All original starts, both relay heralds, both stations and three rotor standards reproduced."
    )


if __name__ == "__main__":
    main()
