"""Cross each source-return verifier with every launch and keep its exterior spin bank."""

import argparse
import gzip
import hashlib
import json

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from . import measure as study


STOPS = (2, 7, 12)
SEEDS = (805461, 805487)
PRECISION_SEEDS = (805489, 805507)
PRECISION_SHOTS = 2**29


def charts(data, arm):
    stops = {t: np.zeros((3, 3, 2**t, 2, 3)) for t in STOPS}
    cart = {t: np.zeros((3, 3, 2**t, 3)) for t in STOPS}
    fixed = [
        [target for _, target, _ in study.components(data, "boundary", h)]
        for h in study.HANDS
    ]
    bases = [np.linalg.eigh(1j * law.hat(axis))[1] for axis in np.eye(3)]
    calendar = (
        (data["inside"] + data["boundary"])
        if arm == "internal"
        else (data["boundary"] + data["inside"])
    )
    ks = data["parked" if arm == "parked" else "native"]
    for i, hand in enumerate(study.HANDS):
        components = list(study.components(data, arm, hand))
        for c, (weight, _, ket) in enumerate(components):
            donor = c // (len(components) // 2)
            vectors = ket[None]
            for t in range(max(STOPS) + 1):
                if t in stops:
                    frame = vectors.reshape(-1, 27, 3)
                    polar = frame @ data["analyzer"].conj()
                    norm = (abs(polar) ** 2).sum(axis=1)
                    for v in range(3):
                        hit = (
                            abs(np.einsum("i,wik->wk", fixed[v][donor].conj(), polar))
                            ** 2
                        )
                        stops[t][v, i, :, 0] += weight * hit
                        stops[t][v, i, :, 1] += weight * np.maximum(norm - hit, 0)
                    for axis, basis in enumerate(bases):
                        cart[t][axis, i] += weight * (
                            abs(frame @ basis.conj()) ** 2
                        ).sum(axis=1)
                if t < max(STOPS):
                    branches = [vectors @ k.T for k in ks[calendar[t % len(calendar)]]]
                    vectors = np.stack(branches, axis=1).reshape(-1, 81)
    return stops, cart


def summary(array):
    by_hand = []
    for i in (1, 2):
        b = array[i].sum(axis=0)
        hit = b[0].sum()
        by_hand.append(
            {
                "selected": float(hit / b.sum()),
                "joint": float((b[0] @ study.SPIN) / b.sum()),
                "selected_spin": float((b[0] @ study.SPIN) / hit)
                if hit / b.sum() > 1e-12
                else None,
            }
        )
    pair = {
        k: (
            float(by_hand[0][k] - by_hand[1][k])
            if all(z[k] is not None for z in by_hand)
            else None
        )
        for k in by_hand[0]
    }
    return {"per_hand": by_hand, "positive_minus_negative": pair}


def run():
    data = study.instruments()
    rngs = [np.random.default_rng(s) for s in SEEDS]
    targeted = [np.random.default_rng(s) for s in PRECISION_SEEDS]
    raw, result, sensitivity = {}, {}, {}
    for arm in study.STOP:
        crossed, cartesian = charts(data, arm)
        for t in STOPS:
            name = f"{arm}/{t}"
            entries = {}
            for v, hand in enumerate(study.HANDS):
                table = crossed[t][v]
                np.testing.assert_allclose(
                    table.sum(axis=(1, 2, 3)), 1, rtol=0, atol=2e-12
                )
                panel = {"law": summary(table), "stations": []}
                for station, rng in enumerate(rngs):
                    counts = study.draw(
                        rng,
                        np.r_[1 - data["accept"], data["accept"] * table.ravel() / 3],
                    )
                    raw[f"{name}/verifier{hand}/{station}"] = counts
                    panel["stations"].append(
                        summary(np.array(counts[1:]).reshape(table.shape))
                    )
                if (
                    t == 2
                    and hand in (1, -1)
                    and arm in ("boundary", "parked", "erased")
                ):
                    pair = []
                    for station, rng in enumerate(targeted):
                        counts = study.draw(
                            rng,
                            np.r_[
                                1 - data["accept"], data["accept"] * table.ravel() / 3
                            ],
                            PRECISION_SHOTS,
                        )
                        raw[f"precision/{name}/verifier{hand}/{station}"] = counts
                        pair.append(summary(np.array(counts[1:]).reshape(table.shape)))
                    sensitivity[f"{name}/verifier{hand}"] = pair
                entries[str(hand)] = panel
            matrix = cartesian[t]
            spin_word = (matrix[:, 1] - matrix[:, 2]) @ study.SPIN
            whole = spin_word.sum(axis=1)
            optimal = abs(spin_word).sum(axis=1)
            result[name] = {
                "verifiers": entries,
                "cartesian_signed": whole.tolist(),
                "cartesian_optimal_posted_word": optimal.tolist(),
            }
    packed = (json.dumps(raw, sort_keys=True, separators=(",", ":")) + "\n").encode()
    receipt = {
        "schema": "mv.ow05.crossed_verifier.v1",
        "seeds": SEEDS,
        "shots": study.TRIALS,
        "stops": STOPS,
        "alpha": study.ALPHA,
        "looks": study.LOOKS,
        "count_sha256": hashlib.sha256(packed).hexdigest(),
        "precision_shots": PRECISION_SHOTS,
        "precision_seeds": PRECISION_SEEDS,
        "precision": sensitivity,
        "entries": result,
    }
    return (
        json.dumps(study.clean(receipt), indent=2, allow_nan=False) + "\n"
    ).encode(), packed


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    receipt, raw = run()
    out, bank = study.HERE / "crossed.json", study.HERE / "crossed-counts.json.gz"
    if args.write:
        out.write_bytes(receipt)
        bank.write_bytes(gzip.compress(raw, mtime=0))
    elif out.read_bytes() != receipt or gzip.decompress(bank.read_bytes()) != raw:
        raise SystemExit("Crossed verifier records differ")
    print(
        "Verified both laboratories on each fixed source verifier and all three exterior spin components."
    )
