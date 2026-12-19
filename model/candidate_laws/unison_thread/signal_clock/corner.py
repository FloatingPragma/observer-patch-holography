"""Check a putative geodesic extension from measured launch locations."""

import json
from pathlib import Path
import sys

import numpy as np
from flint import ctx

from . import analytic, feasible, packet, return_packet, corner_run, reverse_run, read
from .run import BASE, HERE, s

VIEW = HERE / "corner_view"
S, T, A, P, R = [742, 1883], [730, 1882], 4, 1439, 159
SITES = [*S, *T, A, P, R]
check = feasible.check


def delivered(path, key):
    dest = path / key
    record = json.loads((path / "manifest.json").read_bytes())["cases"][key]
    check(
        record["files"] == {k: s.digest(dest / k) for k in s.run.booking.FILES},
        "different run",
    )
    log = json.loads((dest / "home.json").read_bytes())
    with np.load(dest / "pass.npz") as a, np.load(dest / "versions.npz") as b:
        sample = log, dict(a), dict(b)
    check(
        (log["level"], log["seed"], log["passes"], log["strict_repairs"])
        == (3, 1663001, record["writes"], 183),
        "wrong start or end",
    )
    check(s.run.check_copies(*sample) == record["seals"], "different endpoints")
    third = s.law.deliver(*sample, 944)
    check(
        third[3]["receiver"] == 944
        and "seed" not in third[0]
        and third[3]["active_sha256"] == record["seals"][0]["active_sha256"],
        "different active record",
    )
    first = s.law.deliver(*sample, 0)
    check(third[0] == first[0], "different journal")
    for k, v in first[1].items():
        np.testing.assert_array_equal(v, third[1][k])
    np.testing.assert_array_equal(first[2], third[2])
    return third[:3], third[3]


def export(root, out, back, corner, reverse, dest):
    folders = dict(
        base=root, b15=out, b109=out, reply=back, corner=corner, reverse=reverse
    )
    old = dict(
        base=packet.baseline.HERE / "view",
        b15=packet.VIEW,
        b109=packet.VIEW,
        reply=return_packet.VIEW,
    )
    dest.mkdir(parents=True, exist_ok=False)
    receipts = {}
    for name, path in folders.items():
        key = BASE if name == "base" else BASE + "-" + name
        manifest = path / "manifest.json"
        if name in old:
            check(
                s.digest(manifest) == s.digest(old[name] / "manifest.json"),
                "previous manifest",
            )
        else:
            meta = json.loads(manifest.read_bytes())
            pin = corner_run.meta() if name == "corner" else reverse_run.plan()
            check(all(meta[k] == v for k, v in pin.items()), "new plan")
            (dest / (name + ".json")).write_bytes(manifest.read_bytes())
        history, seal = delivered(path, key)
        info, tape, _ = history
        if name == "base":
            original = history
        local = dict(close=tape["close"][:198, SITES])
        if name in ("corner", "reverse"):
            t, h, j = (2, 944, 947) if name == "corner" else (3, 944, 900)
            check(meta["cases"][key]["swaps"] == [[t, h, j]], "wrong setting")
            _, delta = packet.comparison(original, history, t, h, j)
            local.update(
                diff=delta["diff"][:3],
                lab=tape["lab"][:3],
                wins=np.packbits(tape["lo"][:3] > tape["hi"][:3]),
            )
        if name in ("base", "corner", "reverse"):
            local.update(
                words=packet.response.sphere._codes(info).reshape(1280, -1, 3)[944, :3],
                partners=tape["lab"][:3, 944],
                lo=tape["lo"][:3, [P, R]],
                hi=tape["hi"][:3, [P, R]],
            )
        file = dest / (name + ".npz")
        np.savez_compressed(file, **local)
        receipts[name] = dict(
            manifest=s.digest(manifest), file=s.digest(file), seal=seal
        )
        print(name, flush=True)
    (dest / "receipts.json").write_text(json.dumps(receipts, indent=1) + "\n")


def load():
    receipts = json.loads((VIEW / "receipts.json").read_bytes())
    trials = {}
    for k, record in receipts.items():
        archive = dict(
            base=packet.baseline.HERE / "view",
            b15=packet.VIEW,
            b109=packet.VIEW,
            reply=return_packet.VIEW,
        )
        path = (archive[k] / "manifest.json") if k in archive else VIEW / (k + ".json")
        file = VIEW / (k + ".npz")
        check(
            record["manifest"] == s.digest(path) and record["file"] == s.digest(file),
            "verification",
        )
        source = json.loads(path.read_bytes())["cases"][
            BASE if k == "base" else BASE + "-" + k
        ]
        check(
            record["seal"]["receiver"] == 944
            and all(
                row["active_sha256"] == record["seal"]["active_sha256"]
                for row in source["seals"]
            ),
            "receipt",
        )
        with np.load(file) as a:
            trials[k] = dict(a)
    return trials


def choose(base, opportunity, graph, radial):
    for j in range(1, len(base.gain)):
        for e in np.flatnonzero(opportunity & (base.gain[j] != 0)):
            ends = base.pair[e]
            if not np.all(base.slot[j, ends, -1] == e):
                continue
            earlier = base.slot[j, ends, :2]
            gain = (
                np.where(base.pair[earlier, 0] == ends[:, None], 1, -1)
                * base.gain[j, earlier]
            )
            if (base.initial[j, ends].sum() + gain.sum()) % 2:
                for r in sorted(graph[e].indices):
                    if radial[r] == radial[e] + 1:
                        return [j + 1, int(e), *map(int, ends), int(r)]
    raise ValueError("no launch")


def replay(base, x, t, e):
    # Verify the complete measured three-write history under shared winners.
    a, b = base.pair.T
    ids = np.full((1280, 1280), -1)
    ids[a, b] = ids[b, a] = np.arange(1920)
    gain = base.gain[:3] + x["diff"]
    slot = ids[np.arange(1280)[None, :, None], x["lab"]]
    np.testing.assert_array_equal(np.sort(slot, 2), np.sort(base.slot[:3], 2))
    wins = np.unpackbits(x["wins"]).reshape(3, 1920).astype(bool)
    target = base.wins[:3].copy()
    target[t - 1, e] ^= True
    np.testing.assert_array_equal(wins, target)
    np.testing.assert_array_equal(base.slot[:t], slot[:t])
    move = gain[np.arange(3)[:, None, None], slot] * np.where(
        base.pair[slot, 0] == np.arange(1280)[None, :, None], 1, -1
    )
    start = np.vstack([base.initial[0], base.initial[0] + move.sum(2).cumsum(0)[:-1]])
    trial = feasible.Branch(
        start[:, a] - start[:, b], slot, gain, wins, start, base.rank, base.pair
    )
    feasible.replay(trial)
    return trial


def report():
    raw = load()
    info, _ = packet.baseline.load()
    pair, graph = read.geometry(info)
    data = packet.load()[0] | return_packet.load()[0]
    base = feasible.load()["base"]
    d = {}
    record = dict(
        sites=SITES,
        addresses=pair[SITES].tolist(),
        receipts=s.digest(VIEW / "receipts.json"),
    )
    for key, launch, src in (("b15", 16, S), ("b109", 110, T), ("reply", 174, [A])):
        earliest = analytic.bound(data[key]["diff"], graph) - launch
        np.testing.assert_array_equal(np.flatnonzero(earliest == 0), src)
        spatial = read.dijkstra(graph, indices=src, unweighted=True).min(0).astype(int)
        np.testing.assert_array_equal(earliest, spatial)
        d[key] = spatial
        obs = packet.first(raw[key]["close"] != raw["base"]["close"])
        np.testing.assert_array_equal(obs, data[key]["front"][0, SITES])
        record[key] = dict(delay=spatial[SITES].tolist(), first=obs.tolist())
    tie = (d["reply"] - d["b15"] == 14) & (d["reply"] - d["b109"] == 14)
    record["ties"] = int(tie.sum())
    record["selected"] = choose(base, tie, graph, d["reply"])
    check(record["selected"] == [2, P, 944, 947, R], "selection")
    cycles = analytic.rings(info)
    with ctx.workprec(160):
        central = list(analytic.centre(base.gain[:3], cycles))
        feasible.common(base, 3)
        for name, t, e in (("corner", 2, P), ("reverse", 3, R)):
            x = raw[name]
            trial = replay(base, x, t, e)
            values = list(analytic.centre(trial.gain, cycles))
            for j in (2, 3):
                diff = [
                    y - a for a, y in zip(central[j - 2], values[j - 2], strict=True)
                ]
                check(
                    feasible.certificate(base, trial, j, diff, False) is None,
                    "infeasible",
                )
            sources = np.flatnonzero(x["diff"][t - 1])
            check(e in sources and not x["diff"][: t - 1].any(), "wrong sources")
            if e == P:
                np.testing.assert_array_equal(sources, [P])
            delta = x["close"][:3] - raw["base"]["close"][:3]
            at = packet.first(delta != 0)[-2:]
            check(not delta[: t - 1].any(), "earlier response")
            tested = R
            witness = values[2][tested] - central[2][tested]
            check(not witness.contains(0), "zero extension")
            record[name] = dict(
                sources=sources.tolist(),
                first=at.tolist(),
                contrasts=delta[:, -2:].tolist(),
                R_at_three=witness.str(15),
            )
    return record


if __name__ == "__main__":
    if len(sys.argv) > 1:
        export(*map(Path, sys.argv[1:]))
    else:
        print(json.dumps(report(), indent=1))
