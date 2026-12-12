"""Run the disjoint charged receivers on the registered complete small sphere."""

from argparse import ArgumentParser
from hashlib import sha256
import json

import networkx as nx
import numpy as np

from ....row_04.quantum_flight import launch
from ....row_23.pair_response import measure as native
from .certificate import HERE, check, verify
from .instrument import exposures, choose, detector, predict, reconstruct

SEED = 2026121244
FILE = HERE / "banks.json"


def bank(g, v, n, rng):
    """Freeze a direction before sampling a fresh ±1 bank for every setting."""
    w = np.linalg.eigh(g)[1][:, 0]
    w *= np.exp(-1j * np.angle(w[np.argmax(abs(w))]))
    vector = np.rint(np.column_stack((w.real, w.imag)) * 10**6).astype(int).tolist()
    signs = []
    for i in range(4):
        for j in range(i + 1, 4):
            p = np.column_stack((v[:, i, j].real, v[:, i, j].imag)) / 2 + 0.5
            signs.append([i, j, rng.binomial(n, p.round(12)).tolist()])
    out = dict(copies_per_sign=n, vector=vector, positive=signs)
    measured, upper = check(out)
    assert upper < 0
    return out


def iq(x):
    return [round(float(x.real), 11), round(float(x.imag), 11)]


def controls(x, d, b):
    v = detector(x, d, b)
    masked = detector(x, np.zeros_like(d), b)
    # The dephased launch is the equal mixture of Z± on every X and Y trial.
    for trial in (2, 4):
        np.testing.assert_allclose(masked[trial], masked[trial + 1], atol=1e-12, rtol=0)
    assert np.min(np.linalg.eigvalsh(reconstruct(masked))) > -1.0e-12
    mixed = v.copy()
    mixed[2:] = v[:2].mean(0)
    assert np.min(np.linalg.eigvalsh(reconstruct(mixed))) > -1.0e-12
    r = detector(x, d, np.zeros_like(b))
    np.testing.assert_allclose(r, 1, atol=1.0e-12, rtol=0)
    return dict(
        plus=iq(v[2, 0, 1]),
        minus=iq(v[3, 0, 1]),
        dephased=iq(mixed[2, 0, 1]),
        first_only=iq(masked[2, 0, 1]),
        idle=iq(r[2, 0, 1]),
    )


def examine(key, src, rcv, f, dist, rng, echo=False):
    s = src["owners"]
    r = rcv["owners"]
    assert not set(s) & set(r)
    outside = sorted(set(range(80)) - set(s) - set(r))[:2]
    assert len(outside) == 2
    count = 2 if echo else 70
    d = src["launch"][int(echo)]
    x = d * f.phase**count
    b = rcv["read"][int(echo)][0]
    # Refer every detector to release. At the common end the early arms have
    # propagated longer. A common final rotation drops out of each comparison.
    arms = np.vstack(
        [np.zeros_like(b), b * f.phase ** (-count - np.arange(128)[:, None])]
    )
    forecasts = predict(x, d, arms)
    three, _ = choose(forecasts, 2)
    four, idx = choose(forecasts, 3)
    acts = arms[idx]
    g = predict(x, d, acts)
    v = detector(x, d, acts)
    np.testing.assert_allclose(reconstruct(v), g, atol=1e-12, rtol=0)
    assert np.linalg.eigvalsh(g)[0] < 0
    direct = controls(x, d, acts)
    assert direct["plus"] != direct["minus"]
    stats = bank(g, v, 2 ** (46 if echo else 36), rng)
    row = dict(
        rims=key,
        hops=dist,
        extra_colours=outside,
        idle_plus_two=three,
        idle_plus_three=four,
        controls=direct,
        counts=stats,
    )
    if echo or key == [23, 4]:
        row["start"] = [controls(x, d, arms[[0, j]]) for j in (1, 2)]
        contrast = [
            abs(complex(*q["plus"]) - complex(*q["minus"])) for q in row["start"]
        ]
        if echo:
            assert contrast[0] == 0 and contrast[1] > 0.000008
        else:
            assert contrast[0] > 1e-6
    return row


def collect(mounted):
    release = "20261203-electric-seams-v1"
    path = launch.RUNS / "level1-seed2026120113.npz"
    digest = sha256(path.read_bytes()).hexdigest()
    manifest = native.MANIFEST
    if mounted:
        assert sha256(manifest.read_bytes()).hexdigest() == native.FINGERPRINT
        registered = json.loads(manifest.read_bytes())
        assert registered["release"] == release
        assert registered["files"]["level1/" + path.name]["sha256"] == digest
    prior = json.loads((HERE.parent / "comparison.json").read_bytes())["source"]
    assert (
        prior["archive_sha256"] == digest
        and prior["manifest_sha256"] == native.FINGERPRINT
    )
    assert prior["release"] == release and prior["run_index_sha256"] == launch.PIN
    f, cases = launch.complete()
    circuits = {
        case[0]: exposures(f, case)
        for case in cases
        if case[1] == min(a for a, _ in case[2])
    }
    assert len(circuits) == 11
    graph = nx.Graph(f.edges)
    rng = np.random.default_rng(SEED)
    pairs = []
    for i, s in circuits.items():
        for j, r in circuits.items():
            if set(s["owners"]) & set(r["owners"]):
                continue
            dist = min(
                nx.shortest_path_length(graph, a, b)
                for a in s["owners"]
                for b in r["owners"]
            )
            pairs.append(examine([i, j], s, r, f, dist, rng))
    echo_distance = min(
        nx.shortest_path_length(graph, a, b) for a in (44, 48) for b in (4, 8)
    )
    echo = examine([23, 4], circuits[23], circuits[4], f, echo_distance, rng, True)
    records = dict(
        release=release,
        level=1,
        seed=2026120113,
        manifest_sha256=native.FINGERPRINT,
        run_index_sha256=launch.PIN,
        archive_sha256=digest,
        design_sha256=sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        rims={str(k): v["owners"] for k, v in circuits.items()},
        sampling_seed=SEED,
        pairs=pairs,
        echo=echo,
    )
    verify(records)
    return records


def reproduce(saved, current):
    for p, q in zip(
        saved["pairs"] + [saved["echo"]],
        current["pairs"] + [current["echo"]],
        strict=True,
    ):
        a, b = p["counts"], q["counts"]
        for name in ("positive", "vector"):
            if name == "vector":
                np.testing.assert_allclose(a[name], b[name], atol=1, rtol=0)
            else:
                for x, y in zip(a[name], b[name], strict=True):
                    assert x[:2] == y[:2]
                    np.testing.assert_allclose(
                        x[2], y[2], atol=1e-10 * a["copies_per_sign"], rtol=0
                    )
        p["counts"] = b
    assert saved == current


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without optimization.")
    cli = ArgumentParser()
    cli.add_argument("--archive-only", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = collect(not args.archive_only)
    if args.write:
        with FILE.open("x") as fp:
            fp.write(json.dumps(result, separators=(",", ":")) + "\n")
    stored = json.loads(FILE.read_bytes())
    scores = verify(stored)
    print("Four choices, largest upper bound: ", float(max(u for _, u in scores[:-1])))
    print("Echo bound: ", float(scores[-1][1]))
    reproduce(stored, result)
