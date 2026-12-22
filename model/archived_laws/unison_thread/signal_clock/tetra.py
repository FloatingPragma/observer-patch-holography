"""Verify the nine predictions against complete paired Thread deliveries."""

import json

from flint import ctx
import numpy as np

from . import analytic, commuting, feasible, packet, read, return_packet, tetra_run
from .run import HERE, s
from .tetra_run import SITES, SETTINGS, VIEW

check = feasible.check
BITS = 640
PHASES = {328: [(1387, 4)]}


def branch(base, trial, edge):
    """Check all appointment and winner constraints on the first twenty writes."""
    n = 20
    t, h, j = SETTINGS[edge]
    np.testing.assert_array_equal(base.pair[edge], [h, j])
    left, right = base.pair.T
    ids = np.full((1280, 1280), -1)
    ids[left, right] = ids[right, left] = np.arange(1920)
    slots = ids[np.arange(1280)[None, :, None], trial["lab"]]
    np.testing.assert_array_equal(np.sort(slots, 2), np.sort(base.slot[:n], 2))
    np.testing.assert_array_equal(slots[:t], base.slot[:t])
    np.testing.assert_array_equal(slots[t - 1, [h, j], -1], [edge, edge])
    wins = base.wins[:n].copy()
    wins[t - 1, edge] ^= True
    np.testing.assert_array_equal(wins, trial["wins"])
    gain = base.gain[:n] + trial["diff"][:n]
    moves = gain[np.arange(n)[:, None, None], slots] * np.where(
        base.pair[slots, 0] == np.arange(1280)[None, :, None], 1, -1
    )
    initial = base.initial[0]
    start = np.vstack([initial, initial + moves.sum(2).cumsum(0)[:-1]])
    path = feasible.Branch(
        start[:, left] - start[:, right], slots, gain, wins, start, base.rank, base.pair
    )
    feasible.replay(path)
    return path


def priorities(base, arm, cycles, first, last, z=(), relaxed=False):
    """A choice of z is used only for strict feasibility of the recorded gains."""

    def steps(path):
        gain = path.gain[: last - 1]
        return commuting.exact(gain, cycles, z) if z else analytic.centre(gain, cycles)

    for t, (a, b) in enumerate(zip(steps(base), steps(arm), strict=True), 2):
        if t <= first:
            continue
        fail = feasible.certificate(
            base, arm, t, [y - x for x, y in zip(a, b, strict=True)], relaxed
        )
        if fail:
            return dict(through=t - 1, contradiction=fail)
    return dict(through=last)


def probes(base, arm, cycles, edge, labels, hits):
    """Test the whole gain contrast at the first possible hit of each remote seam."""
    last = max(labels.values())
    check(last <= len(arm.gain), "short prefix")
    phases = PHASES.get(edge, ())
    results = {"identity": priorities(base, arm, cycles, SETTINGS[edge][0], last)}
    if results["identity"]["through"] < last:
        results["relaxed"] = priorities(
            base, arm, cycles, SETTINGS[edge][0], last, relaxed=True
        )
    if phases:
        results["pulse"] = priorities(
            base, arm, cycles, SETTINGS[edge][0], last, phases, True
        )
    valid = max(v["through"] for v in results.values()) >= last
    values = {}
    resolved = np.zeros(len(hits), bool)
    streams = [
        analytic.centre(observed.gain[:last], cycles) for observed in (base, arm)
    ]
    for t, (a, b) in enumerate(zip(*streams, strict=True), 1):
        for seam in np.flatnonzero(hits == t):
            resolved[seam] = valid and not (b[seam] - a[seam]).contains(0)
        for seam, at in labels.items():
            if t == at:
                contrast = b[seam] - a[seam]
                values[seam] = dict(
                    label=t,
                    witness=contrast.str(15),
                    proved=valid and not contrast.contains(0),
                )
    return results, values, resolved


def report():
    manifest = VIEW / "manifest.json"
    check(manifest.is_file(), "wait for complete settlements")
    trials = tetra_run.load()
    info, _ = packet.baseline.load()
    cycles = analytic.rings(info)
    pair, graph = read.geometry(info)
    base = feasible.load()["base"]
    np.testing.assert_array_equal(base.pair, pair)
    feasible.replay(base)
    previous = return_packet.load()[0]["reply"]
    old = json.loads((HERE / "nonzero.json").read_bytes())
    np.testing.assert_array_equal(
        analytic.bound(previous["diff"], graph)[SITES], [174, 188, 188, 188]
    )
    check(
        old["reply"]["certified"] == 1920
        and old["incoming"] == s.digest(return_packet.VIEW / "hashes.json"),
        "previous proof",
    )
    stops = json.loads(manifest.read_bytes())["cases"]
    delays = np.zeros((4, 4), int)
    delays[0] = analytic.bound(previous["diff"], graph)[SITES] - 174
    distances = read.dijkstra(
        graph, directed=False, indices=SITES, unweighted=True
    ).astype(int)
    out = dict(
        manifest=s.digest(manifest),
        prefix=s.digest(feasible.SLOTS),
        ledger=s.digest(analytic.LEDGER),
        previous=s.digest(HERE / "nonzero.json"),
        bits=BITS,
        sites=SITES,
        eps=list(packet.EPS),
        known_firsts=previous["front"][:, SITES].T.tolist(),
        cases={},
    )
    with ctx.workprec(BITS):
        feasible.common(base, max(t for t, _, _ in SETTINGS.values()))
        for edge, (t, h, j) in SETTINGS.items():
            trial = trials[edge]
            path = branch(base, trial, edge)
            starts = packet.first(trial["diff"] != 0)
            check(not np.any((starts > 0) & (starts < t)), "prior difference")
            hits = analytic.bound(trial["diff"], graph)
            labels = {target: int(hits[target]) for target in SITES if target != edge}
            controls, values, resolved = probes(base, path, cycles, edge, labels, hits)
            delays[SITES.index(edge)] = hits[SITES] - t
            close = trial["close"]
            firsts = np.array([packet.first(abs(close) > eps) for eps in packet.EPS])
            np.testing.assert_array_equal(firsts, trial["front"][:, SITES])
            check(
                np.all((trial["front"][0] == 0) | (trial["front"][0] >= hits)),
                "early closing",
            )
            inside = hits <= max(labels.values())
            shortest = t + read.dijkstra(
                graph, directed=False, indices=edge, unweighted=True
            )
            arm = dict(
                launch=t,
                homes=[h, j],
                first_gain_seams=np.flatnonzero(starts == t).tolist(),
                local_closing=float(close[t - 1, SITES.index(edge)]),
                common=len(close),
                settlement=stops[str(edge)]["writes"],
                seals=[r["seal"] for r in stops[str(edge)]["seals"]],
                through=max(labels.values()),
                supported=int(inside.sum()),
                certified=int(resolved.sum()),
                advanced=int(np.sum(inside & (hits < shortest))),
                certified_advanced=int(np.sum(resolved & (hits < shortest))),
                first_close_at_bound=int(np.sum(inside & (trial["front"][0] == hits))),
                priority=controls,
                targets={},
            )
            for target, row in values.items():
                col = SITES.index(target)
                ties = np.flatnonzero(
                    (starts > 0) & (starts + distances[col] == row["label"])
                )
                result = dict(
                    row,
                    tied_transfers=[
                        [int(starts[i]), int(i), int(trial["diff"][starts[i] - 1, i])]
                        for i in ties
                    ],
                    expected=t + 14,
                    firsts=firsts[:, col].tolist(),
                    measured_at_bound=float(close[row["label"] - 1, col]),
                )
                result["matched"] = (
                    result["proved"] and result["label"] == result["expected"]
                )
                arm["targets"][str(target)] = result
            out["cases"][str(edge)] = arm
    out["directed"] = delays.tolist()
    out["reciprocal"] = ((delays + delays.T) / 2).tolist()
    out["matched"] = sum(
        r["matched"] for arm in out["cases"].values() for r in arm["targets"].values()
    )
    return out


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
