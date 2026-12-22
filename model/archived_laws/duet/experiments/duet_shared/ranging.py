"""Unsteered return after visiting each of the other observers."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as duet

from . import candidate, echo_clocks, flight, pulses


def settings():
    for s in range(261010000, 261010128):
        yield duet.NAME if s < 261010096 else candidate.NAME, (0, 13)[s % 2], s


def shells(links):
    """Spectral directions and effective resistances from delivered contacts."""
    n = len(links)
    lap = 3 * np.eye(n)
    for i, adj in enumerate(links):
        lap[i, list(adj)] = -1
    assert n == 20 and np.array_equal(lap, lap.T) and np.all(lap.sum(axis=1) == 0)
    eig, modes = np.linalg.eigh(lap)
    assert abs(eig[0]) < 1e-12 and eig[4] > 1
    np.testing.assert_allclose(eig[1:4], 3 - sqrt(5), atol=1e-12, rtol=0)
    projector = modes[:, 1:4] @ modes[:, 1:4].T * (n / 3)
    np.testing.assert_allclose(np.diag(projector), 1, atol=1e-12, rtol=0)
    inv = np.linalg.pinv(lap, hermitian=True)
    resistance = inv.diagonal()[:, None] + inv.diagonal()[None, :] - 2 * inv
    group = np.zeros((n, n), dtype=int)
    for root in range(n):
        seen = frontier = {root}
        for depth in range(1, 6):
            frontier = {h for k in frontier for h in links[k]} - seen
            group[root, list(frontier)] = depth
            seen = seen | frontier
        assert len(seen) == 20
        assert np.bincount(group[root]).tolist() == [1, 3, 6, 6, 3, 1]

    def average(values):
        rows = [values[group == k] for k in range(1, 6)]
        assert all(np.ptp(x) < 1e-11 for x in rows)
        return np.array([x.mean() for x in rows])

    cosine = average(projector)
    # Antipodal directions. Avoid amplifying eigensolver roundoff in asin.
    assert abs(cosine[-1] + 1) < 1e-12
    cosine[-1] = -1
    r = average(resistance)

    def distance(k):
        return 2 / np.sqrt(k) * np.arcsin(np.sqrt(k * np.clip((1 - cosine) / 2, 0, 1)))

    f = echo_clocks.FACE
    z = echo_clocks.Q / echo_clocks.P
    return dict(
        shell=group.tolist(),
        resistance=r.tolist(),
        round=distance(1 - 4.5 * (1 - sqrt(5) / 3) ** 2).tolist(),
        centred=distance(1).tolist(),
        paused=(57 * f * r).tolist(),
        continuous=(57 * f * r + z * f * (3 * r - 1)).tolist(),
        hit=(1 / (3 * r)).tolist(),
    )


def release(task):
    directory, (name, a, seed) = task
    law = pulses.prepare(name, a, False)
    rng = np.random.default_rng(seed)
    rows = []
    visited = {a}
    pending = set()
    paid = 0
    covered = False
    for _ in range(500000):
        op = duet.proposal(rng, law)
        row, answers = law.compare(op, rng)
        homes = list(law.actors(op))
        bits = [x["answer"] == "ready" for x in answers]
        admitted = [x.get("admitted") for x in answers]
        assert [x["home"] for x in answers] == homes
        rows.append(
            [
                op.kind,
                op.index,
                op.choice,
                homes,
                bits,
                admitted,
                row["before"]["reserve2"],
                row["after"]["reserve2"],
                row["outcome"],
            ]
        )
        if row["outcome"] == "transferred":
            paid += 1
            payer, receiver = homes[op.choice], homes[1 - op.choice]
            visited.add(receiver)
            pending.discard(receiver)
            if paid <= 48:
                pending.add(payer)
            if receiver == a and len(visited) == 20:
                covered = True
            if covered and paid >= 48 and not pending:
                break
    else:
        raise RuntimeError(f"Unfinished release {seed}")
    raw = flight.encode(rows)
    with (directory / name / f"{seed}.json.gz").open("xb") as f:
        f.write(gzip.compress(raw, compresslevel=3, mtime=0))
    return dict(
        law=name,
        origin=a,
        arm="cover",
        seed=seed,
        contacts=len(rows),
        sha256=sha256(raw).hexdigest(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("training", type=Path)
    args = parser.parse_args()
    folder = args.directory
    folder.mkdir()
    fit = json.loads(args.training.read_bytes())
    for name in flight.LAWS:
        (folder / name).mkdir()
    pred = {name: shells(fit[name]["links"]) for name in flight.LAWS}
    forecast = folder / "ranges.json"
    forecast.write_bytes(flight.encode(pred))
    pins = {
        p.parent.name + "/" + p.name: sha256(p.read_bytes()).hexdigest()
        for p in (
            Path(__file__),
            Path(duet.__file__),
            Path(candidate.__file__),
            Path(flight.__file__),
            Path(pulses.__file__),
            Path(echo_clocks.__file__),
            args.training,
            forecast,
        )
    }
    runs = []
    with ProcessPoolExecutor(max_workers=4) as pool:
        for run in pool.map(release, ((folder, setting) for setting in settings())):
            runs.append(run)
            if len(runs) % 8 == 0:
                print(len(runs), sum(r["contacts"] for r in runs), flush=True)
    (folder / "manifest.json").write_bytes(
        flight.encode(dict(pins=pins, runs=runs, numpy=np.__version__))
    )
