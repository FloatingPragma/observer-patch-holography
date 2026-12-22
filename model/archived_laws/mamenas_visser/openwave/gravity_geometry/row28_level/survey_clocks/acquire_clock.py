"""Read reciprocal formation gates and acquire the full stopped sign and material-clock records."""

import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "receiver_capacity"))
import acquire_contacts as formation  # noqa: E402
from model.candidate_laws.mamenas_visser import candidate  # noqa: E402
from acquire_surveys import compressed  # noqa: E402

CAP, TRIALS, CAL = 256, 32768, 1048576
SEEDS = (288211, 288241)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def gate_census():
    root = formation.ARCHIVE
    files = json.loads(formation.read(root / "manifest.json", formation.MANIFEST))[
        "files"
    ]
    cfg = json.loads(
        formation.read(root / "protocol.json", files["protocol.json"]["sha256"])
    )
    shape = (
        np.asarray(cfg["root_neighbor"], dtype=np.int32),
        np.asarray(cfg["root_reciprocal_slot"], dtype=np.uint8),
    )
    all_counts, hashes = (
        {},
        {
            "manifest.json": formation.MANIFEST,
            "protocol.json": files["protocol.json"]["sha256"],
        },
    )
    for lev in (0, 6):
        n = 20 * 4**lev
        key = f"L{lev}.gates"
        hashes[key] = files[key]["sha256"]
        a = np.frombuffer(formation.read(root / key, hashes[key]), np.uint8).reshape(
            n, 3
        )
        adj, back = formation.neighbors(shape, lev, 0, n)
        own, remote = a & 15, a >> 4
        if not (
            np.all(own < 12)
            and np.all(own[adj, back] == remote)
            and np.all(adj[adj, back] == np.arange(n)[:, None])
        ):
            raise ValueError("Reciprocal port census failed")
        sel = np.arange(n)[:, None] < adj
        counts = Counter(
            tuple(sorted(map(int, x))) for x in zip(own[sel], remote[sel], strict=True)
        )
        assert sum(counts.values()) * 2 == 3 * n
        all_counts[lev] = counts
    return all_counts, hashes


def instruments(a, b, gen):
    terms = candidate.seam_terms(gen[a], gen[b])
    s = np.sqrt(2)
    h = 1j * s * terms[0] + s * s * terms[1]
    op = candidate.kraus(candidate.seam_unitary(terms, s))
    identity = candidate.kraus(candidate.seam_unitary(terms, 0))
    probs = []
    for start in (0, 3):
        _, vec = np.linalg.eigh(h[start : start + 3, start : start + 3])
        psi = np.zeros(6, complex)
        psi[start : start + 3] = (vec[:, 1] + vec[:, 2]) / np.sqrt(2)
        eigen = np.zeros(6, complex)
        eigen[start : start + 3] = vec[:, 2]

        def departure(v, ops):
            stock = np.outer(v, v.conj())
            val = candidate.probability(
                candidate.channel(ops, stock), np.eye(6) - stock
            )
            return float(np.clip(val, 0, 1))

        assert max(departure(psi, identity), departure(eigen, op)) < 1e-12
        probs.append(round(departure(psi, op), 13))
    return tuple(probs)


def acquire():
    counts, hashes = gate_census()
    gen = candidate.generators(*candidate.port_vectors())
    grouping, representatives = {}, {}
    for lev, board in counts.items():
        mix = Counter()
        for (a, b), n in sorted(board.items()):
            probs = instruments(a, b, gen)
            assert instruments(b, a, gen) == probs
            label = "/".join(f"{x:.10f}" for x in probs)
            mix[label] += n
            representatives[label] = [a, b]
        grouping[lev] = dict(sorted(mix.items()))
    eye = np.eye(36)
    swap = eye.reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    stocks = [v / 3 for v in candidate.SECTORS]
    ab = [
        candidate.probability(np.kron(stocks[0], s), (eye - swap) / 2) for s in stocks
    ]
    assert np.allclose(ab, [1 / 3, 1 / 2], rtol=0, atol=1e-14)
    meters = {"disabled": 0.0}
    for label, edge in sorted(representatives.items()):
        for band, q in enumerate(instruments(*edge, gen)):
            meters[f"{label}.{band}"] = q
    output = {}
    # Reuse the bank for physically identical scalar channels, including exact zero.
    for mi, q in enumerate(sorted(set(meters.values()))):
        banks = []
        for seed in SEEDS:
            rng = np.random.default_rng(seed + 1009 * mi)
            cal = int(np.sum(rng.random(CAL) < q))
            arms = []
            for p in ab:
                alive = np.zeros(TRIALS, dtype=np.int16)
                h = []
                offers = negative = booked = clicked = 0
                for n in range(1, CAP + 1):
                    m = len(alive)
                    if not m:
                        break
                    draws = rng.random((m, 4))
                    aa, bb = draws[:, 0] < ab[0], draws[:, 1] < ab[0]
                    sign = draws[:, 2] < p
                    # Phi=(1-2aa)+(1-2bb)-2(1-2ab), clipped to [0,2].
                    active = sign & ~(aa & bb)
                    hit = active & (draws[:, 3] < q)
                    alive += sign
                    obs = np.bincount(alive[hit], minlength=n + 1)
                    for k in np.flatnonzero(obs):
                        h.append([n, int(k), 1, int(obs[k])])
                    offers += m
                    negative += int(sign.sum())
                    booked += int(active.sum())
                    clicked += int(hit.sum())
                    alive = alive[~hit]
                obs = np.bincount(alive, minlength=CAP + 1)
                h.extend([CAP, int(k), 0, int(obs[k])] for k in np.flatnonzero(obs))
                assert sum(v[-1] for v in h) == TRIALS
                arms.append(
                    {
                        "counts": h,
                        "offers_ABnegative_booked_clicks": [
                            offers,
                            negative,
                            booked,
                            clicked,
                        ],
                    }
                )
            banks.append(
                {"seed": seed + 1009 * mi, "calibration_clicks": cal, "arms": arms}
            )
        output[str(q)] = banks
    return {
        "protocol_sha256": sha((HERE / "DESIGN.md").read_bytes()),
        "primary_formation_sha256": hashes,
        "gate_census": grouping,
        "representative_ordered_ports": representatives,
        "meter_click_probabilities": meters,
        "sign_minus_probabilities": ab,
        "cap": CAP,
        "trials_per_arm": TRIALS,
        "calibration_trials": CAL,
        "banks": output,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    opts = cli.parse_args()
    data = (
        json.dumps(acquire(), separators=(",", ":"), sort_keys=True) + "\n"
    ).encode()
    dest = HERE / "clock-records.json.gz"
    if opts.write and not dest.exists():
        dest.write_bytes(compressed(data))
    if gzip.decompress(dest.read_bytes()) != data:
        raise ValueError("Clock acquisition changed")
    print(
        "Verified original reciprocal gates, native operators, fresh swap words and stopped spin counts."
    )
