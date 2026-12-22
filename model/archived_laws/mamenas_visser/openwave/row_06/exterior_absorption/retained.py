"""Absorb the actual comparison stocks after a measured marked-sector arrival."""

import argparse
from functools import cache
from hashlib import sha256
import json

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.observer_metrology.electron_spin import (
    __main__ as charged,
)
from model.candidate_laws.mamenas_visser.openwave.stock_transport import (
    __main__ as transport,
)
from model.experiments.mamenas_visser_family_measurements.gauge_symmetry.__main__ import (
    actions,
)
from . import instrument
from .__main__ import HERE


STARTS = 2**28
SEEDS = [652633, 652637]
TAIL = 0.01 / (2 * 1024)
PATH = (0, 1, 8)


@cache
def geometry():
    perm = instrument.geometry()[2]
    [(first, second)] = [(a, b) for p, a, b in actions() if np.array_equal(p, perm)]
    rot = np.zeros((6, 6))
    rot[:3, :3], rot[3:, 3:] = first, second
    blanks = law.port_vectors()[1]
    radial = np.zeros((12, 6), complex)
    radial[:, 3:] = blanks / np.linalg.norm(blanks, axis=1)[:, None]
    return rot, perm, radial


def kernel(site, far, u, v, retained):
    original = np.outer(u, v)
    for sign in (1, -1):
        post = transport.project_swap(original, sign)
        turn = sum(law.seam_kraus((site, far), np.sqrt(2) if sign < 0 else 0.0))
        if not retained:
            yield sign, False, float(np.vdot(post, post).real), turn @ u, turn @ v
            continue
        for moved in (False, True):
            full = np.zeros_like(post)
            if moved:
                full[3:, :3] = post[3:, :3]
                left, right = v, u
            else:
                full[:3, 3:] = post[:3, 3:]
                left, right = u, v
            prob = float(np.vdot(full, full).real)
            if abs(abs(np.vdot(np.outer(left, right), full)) ** 2 - prob) > 2e-13:
                raise ArithmeticError("Location read did not retain the full material")
            yield sign, moved, prob, turn @ left, turn @ right


def branches(core, hops, retained):
    payload = geometry()[2].copy()
    payload[0] = np.r_[core, np.zeros(3)]
    frontier = [("", 1.0, payload)]
    finished = []
    for i in range(hops):
        a, b = PATH[i : i + 2]
        next_frontier = []
        for word, weight, materials in frontier:
            for sign, moved, p, left, right in kernel(
                a, b, materials[a], materials[b], retained
            ):
                after = materials.copy()
                after[a], after[b] = left, right
                key = word + ("+" if sign > 0 else "-")
                if moved and i + 1 < hops:
                    next_frontier.append((key, weight * p, after))
                else:
                    finished.append((key, b if moved else a, weight * p, after))
        frontier = next_frontier
    return finished


def character(materials):
    rot, perm, _ = geometry()
    _, materials = instrument.absorb(materials, geometry()[2])
    body = materials.copy()
    chars = [1.0 + 0j]
    for _ in range(4):
        body = body[np.argsort(perm)] @ rot.T
        chars.append(np.prod(np.sum(materials[1:].conj() * body[1:], axis=1)))
    return instrument.probabilities(np.tile(chars, 2))


def binned(counts):
    total = int(counts.sum())

    def ci(k):
        return [
            float(beta.ppf(TAIL, k, total - k + 1)) if k else 0.0,
            float(beta.isf(TAIL, k + 1, total - k)) if k < total else 1.0,
        ]

    return {
        "n": total,
        "angular_counts": counts.tolist(),
        "integer_intervals": [ci(int(k)) for k in counts[::2]],
        "half_integer_interval": ci(int(counts[1::2].sum())),
    }


def run():
    tag, survival, positive, clock = charged.source()
    assert tag == 1
    rngs = [np.random.default_rng(s) for s in SEEDS]
    labs = [{}, {}]
    for hops in (1, 2):
        for service in ("retained", "delivered", "quiet"):
            settings = (
                {"plus": positive, "minus": positive.conj()}
                if service != "quiet"
                else {"off": None}
            )
            for source, core in settings.items():
                rows = (
                    branches(core, hops, service == "retained")
                    if core is not None
                    else [("", 0, 1.0, geometry()[2])]
                )
                weights = np.array(
                    [p * character(mat) for _, _, p, mat in rows]
                ).ravel()
                p = np.r_[survival * weights, 1 - survival]
                if abs(p.sum() - 1) > 2e-13:
                    raise ArithmeticError("Lost trial mass")
                p = np.maximum(p.round(14), 0)
                for lab, rng in zip(labs, rngs, strict=True):
                    drawn = rng.multinomial(STARTS, p / p.sum())
                    table = drawn[:-1].reshape(-1, 10)
                    arrived = table[[x[1] == PATH[hops] for x in rows]].sum(axis=0)
                    lab[f"{service}/{hops}/{source}"] = {
                        "history_terminal_and_angular_counts": [
                            [word, site, bins.tolist()]
                            for (word, site, _, _), bins in zip(
                                rows, table, strict=True
                            )
                        ],
                        "refusals": int(drawn[-1]),
                        "all": binned(table.sum(axis=0)),
                        "arrivals": binned(arrived) if arrived.sum() else None,
                    }
    return {
        "schema": "oph.mv.ow06.retained-angular.v1",
        "protocol_sha256": sha256(
            (HERE / "RETAINED_PROTOCOL.md").read_bytes()
        ).hexdigest(),
        "stock_transport_design_sha256": sha256(
            (HERE.parents[1] / "stock_transport/DESIGN.md").read_bytes()
        ).hexdigest(),
        "source_daughter_sha256": charged.ROLE_HASH,
        "source_bookings_sha256": charged.CYCLIC_HASH,
        "tag": tag,
        "source_clock_opportunities": clock,
        "path": list(PATH),
        "seeds": SEEDS,
        "starts_per_bank": STARTS,
        "simultaneous_confidence": 0.99,
        "labs": labs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "retained.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif json.loads(path.read_bytes()) != result:
        raise SystemExit("The retained-stock shell readings differ from replay")
    print(
        "Verified 20 charged-source comparison-stock absorption banks, including every stay and arrival."
    )


if __name__ == "__main__":
    main()
