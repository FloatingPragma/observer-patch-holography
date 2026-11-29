"""Time an unforced regional material launch on complete native three-sign bookings."""

import argparse
import json
import math
import numpy as np
from native import C_VALUES, EDGES, HERE, POL, law, protocol, rho

N = 8192
GATES = {e: sum(law.seam_kraus(e, math.sqrt(2))).real for e in EDGES}
RECEIVERS = [8, 10]
LISTEN = [(8, 9), (10, 11)]
DELTA = POL[1]
KAPPA = float(POL @ POL)


def run(c, launch, seed, n=N):
    rng = np.random.default_rng(seed)
    R = rho(c)
    pd = np.diag(R)
    labels = (rng.random((n, 12)) >= 1 / 64).astype(np.int8)
    pair = rng.choice(4, n, p=pd)
    labels[:, 1] = pair // 2
    labels[:, 2] = pair % 2
    clean = np.all(labels == 1, axis=1)
    axes = np.zeros((n, 12, 3))
    axes[:, :, 0] = 1
    if launch:
        axes[:, 0] = np.array([0.0, 1.0, 0.0])
    seen = set()

    def marginal(i):
        if i in seen:
            return (labels[:, i] == 0).astype(float)
        if i not in (1, 2):
            return np.full(n, 1 / 64)
        other = 3 - i
        if other not in seen:
            return np.full(n, sum(pd[:2]) if i == 1 else pd[0] + pd[2])
        if i == 1:
            q = (pd[0] / (pd[0] + pd[2]), pd[1] / (pd[1] + pd[3]))
        else:
            q = (pd[0] / (pd[0] + pd[1]), pd[2] / (pd[2] + pd[3]))
        return np.where(labels[:, other] == 0, q[0], q[1])

    first = np.full((2, n), 13, dtype=np.int8)
    tick = np.zeros((2, n), dtype=np.int16)
    hits_tick = np.zeros((2, n), dtype=np.int16)
    marks = []
    sect = []
    epochs = {}

    def material_readout(age):
        rows = []
        for j in RECEIVERS:
            pquiet = (labels[:, j] == 1) * (
                DELTA + (1 - 3 * DELTA) * axes[:, j, 0] ** 2
            )
            observed = rng.random(n) >= pquiet
            rows.append([int(observed.sum()), int(observed[clean].sum())])
        epochs[str(age)] = rows

    material_readout(0)
    for age in range(1, 13):
        sweep = []
        ssec = []
        for edge in EDGES:
            a, b = edge
            x, y = marginal(a), marginal(b)
            dot = np.einsum("ij,ij->i", axes[:, a], axes[:, b])
            polar_overlap = (
                3 * DELTA**2
                + 2 * DELTA * (1 - 3 * DELTA)
                + (1 - 3 * DELTA) ** 2 * dot**2
            )
            probs = (
                (1 - KAPPA * (x * x + (1 - x) ** 2)) / 2,
                (1 - KAPPA * (y * y + (1 - y) ** 2)) / 2,
                (1 - polar_overlap * (x * y + (1 - x) * (1 - y))) / 2,
            )
            A, B, X = [rng.random(n) < q.clip(0, 1) for q in probs]
            word = 4 * A.astype(np.int8) + 2 * B + X
            active = X & ~(A & B)
            sweep.append(np.bincount(word, minlength=8).tolist())
            ssec.append(
                np.bincount(2 * labels[:, a] + labels[:, b], minlength=4).tolist()
            )
            for g, receiver in enumerate(RECEIVERS):
                if receiver in edge:
                    tick[g] += rng.random(n) < 0.5
                if edge == LISTEN[g]:
                    new = active & (first[g] == 13)
                    first[g, new] = age
                    hits_tick[g, new] = tick[g, new]
            for i in edge:
                for z in (0, 1):
                    mask = active & (labels[:, i] == z)
                    block = GATES[edge][3 * z : 3 * z + 3, 3 * z : 3 * z + 3]
                    axes[mask, i] = axes[mask, i] @ block.T
            seen.update(edge)
        marks.append(sweep)
        sect.append(ssec)
        if age in (1, 4, 12):
            material_readout(age)
    assert len(seen) == 12
    readings = []
    for g, j in enumerate(RECEIVERS):
        survival = first[g] == 13
        hits_tick[g, survival] = tick[g, survival]
        for name, mask in (("all", np.ones(n, dtype=bool)), ("all_second", clean)):
            readings.append(
                dict(
                    receiver=j,
                    stratum=name,
                    n=int(mask.sum()),
                    sweep_first=np.bincount(first[g, mask], minlength=14).tolist(),
                    tick_at_first_or_timeout=np.bincount(
                        hits_tick[g, mask], minlength=61
                    ).tolist(),
                    clock_ticks_offered=int(tick[g, mask].sum()),
                    receiver_polarization=[
                        epochs[str(a)][g][int(name == "all_second")]
                        for a in (0, 1, 4, 12)
                    ],
                )
            )
    return dict(
        c=c,
        launched=launch,
        edges=EDGES,
        n=n,
        protected_pair=np.bincount(pair, minlength=4).tolist(),
        events=marks,
        sector_branches=sect,
        flight=readings,
    )


def collect():
    spec = protocol()
    seed = spec["seeds"][1]
    results = []
    for k, c in enumerate(C_VALUES):
        for launch in (False, True):
            results.append(
                run(c, launch, np.random.SeedSequence([seed, k, int(launch)]))
            )
    witness = []
    for launch in (False, True):
        twins = [run(c, launch, [seed, 99, int(launch)], 512) for c in (0.375, 0.625)]
        names = ("events", "sector_branches", "flight", "protected_pair")
        assert all(twins[0][k] == twins[1][k] for k in names)
        witness.append(dict(launched=launch, n=512, identical_fields=names))
    return dict(protocol=spec["sha256"], seed=seed, runs=results, coupled=witness)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    d = collect()
    buf = json.dumps(d, separators=(",", ":"), allow_nan=False) + "\n"
    dst = HERE / "flight.json"
    if cli.parse_args().write:
        dst.write_text(buf)
    else:
        assert json.loads(dst.read_bytes()) == json.loads(buf)
    for z in d["runs"]:
        print(
            z["c"],
            z["launched"],
            [
                (q["receiver"], q["n"], sum(q["sweep_first"][1:5]))
                for q in z["flight"]
                if q["stratum"] == "all_second"
            ],
        )
