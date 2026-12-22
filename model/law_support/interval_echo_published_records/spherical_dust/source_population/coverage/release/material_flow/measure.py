"""Comoving-tracer and binding readouts on the released physical rail digits."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .. import transport

HERE = Path(__file__).resolve().parent
OLD = (0, 1, 4, 12)
NEW = (2, 3, 6, 8, 10, 14, 16)
TIMES = tuple(sorted(OLD + NEW))
SHOTS = 2**44
SEED = 190811
WORDS = ("00", "01", "10", "11")
D = 51 / 1024


def preparations():
    weights = dict(zip(WORDS, np.eye(4), strict=True))
    for mounting, sign in (("facing", 1), ("reversed", -1)):
        for arm, d in (("dense", 0), ("sparse", D)):
            weights[f"{mounting}/{arm}"] = 0.25 + sign * d * np.array([1, -1, -1, 1])
    return weights


def addresses(car, sec, dist):
    shell = dist[np.arange(car.n) // 12]
    step = np.zeros(car.n, dtype=int)
    used = set()
    for u, v in car.external:
        assert u not in used and v not in used
        used.update((u, v))
        step[u], step[v] = shell[v] - shell[u], shell[u] - shell[v]
    assert max(abs(step)) <= 1
    codes = [
        6 * shell[p] + 3 * sec.adjacent.astype(int) + step[p] + 1
        for p in (sec.aa, sec.bb)
    ]
    n = max(shell) + 1
    seam_count = np.bincount(shell, weights=car.degree, minlength=n) / 2
    return codes, np.cumsum(seam_count), n


def responses(car, sec, states, kappa, dist, address):
    code, seams, n = address
    caps, prob, number, _ = transport.meters(car, sec, states, kappa, dist)
    cap = caps.cumsum()
    table = []
    scale = 4 * kappa
    for psi, parity, occ in zip(states.T, prob, number, strict=True):
        p = abs(psi) ** 2
        hist = sum(
            np.bincount(a, weights=p / 2, minlength=6 * n) for a in code
        ).reshape(n, 2, 3)
        np.testing.assert_allclose(2 * hist.sum(axis=(1, 2)), occ, atol=3e-12, rtol=0)
        E = (
            caps * (scale / (scale + 1) * parity[:, 1] + parity[:, 2] + parity[:, 3])
        ).cumsum()
        K = (caps * parity[:, 2] / (scale + 1)).cumsum()
        number_in = 2 * hist.sum(axis=(1, 2)).cumsum()
        bonds_in = hist[:, 1, :].sum(axis=1).cumsum()
        boundary = scale * (
            np.r_[hist[1:, :, 0].sum(axis=1), 0.0] - hist[:, :, 2].sum(axis=1)
        )
        np.testing.assert_allclose(
            E,
            6 * scale * number_in - 2 * scale * bonds_in + K + boundary,
            atol=3e-8,
            rtol=0,
        )
        table.append((hist.ravel(), K / seams, E / cap))
    return cap, [np.array(k) for k in zip(*table, strict=True)]


def instruments(table, rng, prep, shots=SHOTS):
    hist, odd, energy = [prep @ v for v in table]
    assert min(hist.min(), odd.min(), energy.min()) >= -2e-12
    hist = np.maximum(hist, 0)
    return dict(
        selected_double=rng.multinomial(shots, hist / hist.sum())
        .reshape(-1, 2, 3)
        .tolist(),
        odd=rng.binomial(shots, np.clip(odd, 0, 1)).tolist(),
        energy=rng.binomial(shots, np.clip(energy, 0, 1)).tolist(),
    )


def acquire(level, kappa, record):
    car = transport.federation(level)
    sec = transport.PairSector(car)
    digits, starts, initial = transport.launch(car, sec)
    assert [list(p) for p in starts] == record["launches"]
    dist = transport.owner_distances(car)
    address = addresses(car, sec, dist)
    h = sec.hamiltonian(4 * kappa)
    states, _, order = transport.propagate(
        h, initial, kappa, int(max(car.degree)), TIMES
    )
    seed = SEED + 100000 * level + 1000 * kappa
    weights = preparations()
    samples = {}
    sharp = []
    for a, b in starts:
        close = b in car.neighbours[a]
        deg = int(car.degree[a] + car.degree[b] - 2 * close)
        idx = sec.index(a, b)
        column = h.getrow(idx)
        assert column.nnz == deg + 1 and column[0, idx] == deg / 2 - 8 * kappa * close
        np.testing.assert_array_equal(
            column.data[column.indices != idx], np.full(deg, -0.5)
        )
        sharp.append(dict(adjacent=close, moves=deg))
    for t in TIMES:
        cap, table = responses(car, sec, states[t], kappa, dist, address)
        for w, E in enumerate(record["exact_word_energies"]):
            assert abs(cap[-1] * table[2][w, -1] - E) < 3e-8
        if str(t) in record["readings"]:
            deposited = record["readings"][str(t)]
            np.testing.assert_allclose(
                table[2] * cap,
                np.cumsum(deposited["word_energy"], axis=1),
                atol=4e-8,
                rtol=0,
            )
        rng = np.random.default_rng(seed + t)
        samples[str(t)] = {s: instruments(table, rng, w) for s, w in weights.items()}
    frozen = {}
    if level == 1 and kappa == 8:
        for t in (0, 16):
            phase = np.exp(-1j * t * h.diagonal())
            _, table = responses(
                car, sec, initial * phase[:, None], kappa, dist, address
            )
            rng = np.random.default_rng(seed + t + 90)
            frozen[str(t)] = {s: instruments(table, rng, w) for s, w in weights.items()}
    return dict(
        kappa=kappa,
        ports=car.n,
        owners=car.cells,
        configurations=sec.P,
        sharp=sharp,
        chebyshev_order=order,
        cap=cap.tolist(),
        seams=address[1].tolist(),
        samples=samples,
        frozen=frozen,
    )


def run():
    path = transport.HERE / "transport.json"
    source = json.loads(path.read_bytes())
    for arm in ("sparse", "dense"):
        for p in source["source_banks"][arm].values():
            np.testing.assert_allclose(
                np.array(p) / source["source_shots"],
                preparations()["facing/" + arm],
                atol=transport.width(source["source_shots"]),
                rtol=0,
            )
    panels = {}
    for level, k in ((0, 8), (1, 8), (1, 0)):
        name = f"{20 * 4**level}/{k}"
        print("Reading native board", name, flush=True)
        panels[name] = acquire(level, k, source["panels"][name])
    return dict(
        input_sha256=sha256(path.read_bytes()).hexdigest(),
        shots=SHOTS,
        family_error=0.01,
        comparison_budget=131072,
        old_times=OLD,
        new_times=NEW,
        panels=panels,
    )


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--write", action="store_true")
    args = arg.parse_args()
    data = run()
    out = HERE / "records.json"
    if args.write:
        out.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    else:
        assert json.loads(out.read_bytes()) == json.loads(json.dumps(data))
    print(out.name, len(data["panels"]), "panels")
