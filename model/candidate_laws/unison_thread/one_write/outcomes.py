"""Sealed A and B readings in all eight ordinary spheres and three replays."""

from pathlib import Path
import sys
import json
import numpy as np
from . import settle as s, ordinary as o, read, scale, travel, mirror


def manifest(root, saved):
    if s.digest(root / "manifest.json") != s.digest(s.HERE / saved):
        raise ValueError("records differ")
    return json.loads((root / "manifest.json").read_bytes())


def see(root, key, row, trip):
    sample = o.load(root, key, row)
    data = []
    seals = []
    for h in (trip["anchor"], trip["far"]):
        info, tape, y, seal = read.delivered(sample, h)
        if seal["active_sha256"] != row["seals"][0]["active_sha256"]:
            raise ValueError("different copy")
        if data:
            if data[0] != info:
                raise ValueError("different log")
            for name, readings in tape.items():
                np.testing.assert_array_equal(data[1][name], readings, strict=True)
            np.testing.assert_array_equal(data[2], y, strict=True)
        data = info, tape, y
        seals.append(seal)
        # Inspect the chronological trace independently from both deliveries.
        table = o.contacts(info, tape)
        route = o.first(trip["start"], trip["anchor"], trip["value"], table)
        if key.count("-") == 1 and route != (trip["moves"], trip["contacts"]):
            raise ValueError("unrepeated trip")
    return data, seals, sample


def results(root):
    sources = manifest(root, "ordinary.json")["cases"]
    scores = o.selection(root)
    if scores != json.loads((s.HERE / "selection.json").read_bytes()):
        raise ValueError("selection changed")
    cases = {}
    for key, row in sources.items():
        triple = scores["cases"][key]
        trip = triple["selected"]
        if not trip:
            cases[key] = None
            continue
        (info, tape, _), seals, _ = see(root, key, row, trip)
        if seals != triple["seals"]:
            raise ValueError("different seals")
        ruler = scale.estimate(info, tape, threshold=800)
        w = ruler["radius_floor"] - 1e-8
        points = [trip["anchor"]] + [x[2] for x in trip["moves"]]
        faces = np.array(info["faces"])[points]
        xyz = travel.geometry.chart(info["faces"]).xyz[faces]
        c = travel.chords(xyz)
        span = trip["span"]
        far = trip["chord"]
        if abs(far - c[0, trip["at"]]) > 1e-12:
            raise ValueError("changed geometry")
        length, keep = travel.path(w * c)
        bound = travel.root(lambda k: span - travel.path(travel.cost(c, w, k))[0])
        cases[key] = dict(
            A=points[0],
            B=trip["far"],
            departure=trip["start"] + 1,
            span=span,
            ruler=ruler,
            flat_round=2 * w * far,
            flat_chain=length,
            via=[points[h] for h in keep],
            static_k_all=bound,
            flat_radius_limit=span / (2 * far),
        )
    return cases


def view(data, trip):
    info, tape, y = data
    table = o.contacts(info, tape)
    words, peers, slots = table
    a, b = trip["anchor"], trip["far"]
    t, end = trip["start"], trip["start"] + trip["span"]
    route = o.first(t, a, trip["value"], table)
    trace = []
    for label, i, j in trip["moves"]:
        if label > len(words):
            trace.append(None)
            continue
        u = label - 1
        (k,) = np.flatnonzero(peers[u, i] == j)
        v = slots[u, i, k]
        x = int(words[u, i, k])
        z = int(words[u, j, v])
        if z != (x // 9 % 3 * 27 + x // 27 * 9 + x % 3 * 3 + x // 3 % 3):
            raise ValueError("wrong opposite word")
        trace.append([label, i, int(k), j, int(v), x, z])
    return dict(
        start_home=words[t:end, a].tolist(),
        remote=words[t:end, b].tolist(),
        lab_A=peers[t:end, a].tolist(),
        lab_B=peers[t:end, b].tolist(),
        sign_A=y[t:end, a].tolist(),
        sign_B=y[t:end, b].tolist(),
        edges=trace,
        first_return=route[0] if route else None,
    )


def contrasts(root, reruns):
    key, trip = mirror.chosen()
    base = manifest(root, "ordinary.json")["cases"][key]
    arms = manifest(reruns, "mirror.json")
    if any(arms[k] != v for k, v in mirror.pin().items()) or list(
        arms["cases"]
    ) != list(mirror.arms()):
        raise ValueError("wrong arms")
    return compare(root, reruns, key, trip, base, arms["cases"])


def compare(root, reruns, key, trip, base, cases, examine=None, capture=None):
    data, seals, sample = see(root, key, base, trip)
    info, tape, _ = data
    if capture is not None:
        capture(data)
    old = np.array(s.law.audit(*sample))
    idx = {tuple(p): e for e, p in enumerate(read.reader.layout(info).pair)}
    out = {"original": dict(**view(data, trip), seals=seals)}
    for name, row in cases.items():
        changes = mirror.arms((key, trip))[name][1]
        if row["swaps"] != changes:
            raise ValueError("intervention changed")
        second, receipts, saved = see(reruns, name, row, trip)
        alt = np.array(s.law.audit(*saved))
        first = changes[0][0] - 1
        n = min(len(alt), len(old)) - 1
        np.testing.assert_array_equal(alt[: first + 1], old[: first + 1])
        check = second[1]
        expected = (tape["lo"] - tape["hi"])[:n]
        for label, i, j in changes:
            if label <= n:
                expected[label - 1, idx[min(i, j), max(i, j)]] *= -1
        residual = float(np.max(abs(expected - (check["lo"] - check["hi"])[:n])))
        if residual > 1e-10:
            raise ValueError("other offer swap")
        for col, other in (("lo", "hi"), ("hi", "lo")):
            x = tape[col][first].copy()
            for label, i, j in changes:
                if label == first + 1:
                    edge = idx[min(i, j), max(i, j)]
                    x[edge] = tape[other][first, edge]
            np.testing.assert_array_equal(x, check[col][first])
        np.testing.assert_array_equal(
            tape["lab"][: first + 1], check["lab"][: first + 1]
        )
        a = trip["anchor"]
        stop = min(trip["start"] + trip["span"], n)
        diff = np.where(np.any(old[: stop + 1, a] != alt[: stop + 1, a], axis=1))[0]
        extra = examine(data, second, trip) if examine else {}
        out[name.split("-")[-1]] = dict(
            **extra,
            **view(second, trip),
            seals=receipts,
            common_until=first,
            contrast_error=residual,
            swapped=[x for x in changes if x[0] < len(alt)],
            first_A_change=int(diff[0]) if len(diff) else None,
            last_A_compared=stop,
        )
    return out


if __name__ == "__main__":
    root, repeats = map(Path, sys.argv[1:])
    print(
        json.dumps(
            dict(ordinary=results(root), comparisons=contrasts(root, repeats)),
            indent=1,
            allow_nan=False,
        )
    )
