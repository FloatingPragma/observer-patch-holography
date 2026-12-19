"""Trace ordinary Thread deliveries by hand lineage and sorted offer replay.

Run from the repository as python -m model.candidate_laws.unison_thread.one_write.natural_audit
../runs/thread-one-write-162-ordinary. Solver uses no loop amplitudes.
A lineage is a formal tag under the declared swap and read/reset rules, not an
independent measurement of a wavefunction, an address or a particle.
"""

from collections import defaultdict
from pathlib import Path
import sys
import json

import numpy as np

from ...chime import sphere
from ...unison.round_screen import geometry
from ...unison_loom.connection import Mesh
from .. import law
from . import settle as s


def replay(info, tape, signs):
    """Sort one legal extension and log all contacts touching a non-single hand."""
    n = len(info["faces"])
    words = sphere._codes(info).reshape(n, -1, 3).astype(int).tolist()
    lab = tape["lab"].tolist()
    ballot = np.array(info["ballots"])
    ends = Mesh(info).ends
    a, b = ends.T
    small, large = np.sort(ballot[ends], axis=1).T
    pairs = ends.tolist()
    load = list(info["initial_loads"])
    tag = list(range(n))
    track = defaultdict(list)
    starts = []
    last = []
    for t, peers in enumerate(lab):
        if t >= 2:
            for i, x in enumerate(load):
                if x != 1:
                    starts.append((t, i, x, tag[i], len(track[tag[i]])))
        delta = np.array(load)[a] - np.array(load)[b]
        score = delta * tape["close"][t - 1] - abs(delta) / 2 if t else np.zeros(len(a))
        order = np.lexsort((-small, -large, -score)).tolist()
        slots = [0] * n
        changed = [False] * n
        favors_a = (tape["lo"][t] > tape["hi"][t]).tolist()
        for e in order:
            i, j = pairs[e]
            k, h = slots[i], slots[j]
            assert peers[i][k] == j and peers[j][h] == i
            x, y = load[i], load[j]
            g = x + y
            u = g // 2 + (g % 2) * favors_a[e]
            v = g - u
            f = words[i][t][k]
            r = words[j][t][h]
            assert f == 27 * x + 9 * y + 3 * u + v and r == 27 * y + 9 * x + 3 * v + u
            if x != 1:
                track[tag[i]].append([t + 1, i, k, j, h, f, r])
            if y != 1:
                track[tag[j]].append([t + 1, j, h, i, k, r, f])
            if x != u:
                changed[i] = changed[j] = True
                if g % 2:
                    tag[i], tag[j] = tag[j], tag[i]
            load[i], load[j] = u, v
            slots[i] += 1
            slots[j] += 1
        assert min(slots) == max(slots) == 3
        last.append(tag.copy())
        for i, x in enumerate(load):
            ask = changed[i] and x == 1
            assert ask == bool(signs[t, i])
            if ask:
                tag[i] = n * (t + 1) + i
    assert load == info["final_loads"]
    return starts, track, last


def paths(starts, track):
    """One lineage at a time, independently of the paired-slot tracer."""
    for start, origin, value, hand, index in starts:
        visits = []
        moves = []
        here = origin
        for row in track[hand][index:]:
            end, i, k, j, h, word, _ = row
            if end > start + 6 or (not moves and end > start + 1) or word // 9 % 3 != 1:
                break
            assert word // 27 == value and i == here
            if visits:
                t, old, slot, other, dest, _, _ = visits[-1]
                prev = slot if old == i else dest
                assert old == i or other == i
                assert 3 * (end - t) + k - prev == 1
            else:
                assert k == 0
            visits.append(row)
            if word % 3 == value:
                moves.append([end, i, j])
                here = j
                if j == origin:
                    yield (
                        dict(
                            start=start,
                            anchor=origin,
                            value=value,
                            moves=moves,
                            contacts=visits,
                            span=end - start,
                        ),
                        hand,
                    )
                    break


def check(info, tape, signs, target):
    starts, track, last = replay(info, tape, signs)
    faces = np.array(info["faces"])
    xyz = geometry.chart(faces).xyz[faces]
    center = xyz.sum(axis=1)
    center /= np.linalg.norm(center, axis=1)[:, None]

    def support(i, j):
        d = center[i] - center[j]
        d /= np.linalg.norm(d)
        lo = min(xyz[i] @ d)
        hi = max(xyz[j] @ d)
        return float(max(0.0, lo - hi - 1e-9) if lo > 0 > hi else 0.0)

    all_routes = []
    count = 0
    for path, hand in paths(starts, track):
        count += 1
        a = path["anchor"]
        c = [support(a, i) for _, i, _ in path["moves"][1:]]
        if max(c) > 0:
            all_routes.append((max(c) / path["span"], path, hand, c))
    assert count == target["returns"] and len(all_routes) == target["separated"]
    best = max(score for score, *_ in all_routes)
    # Equal separations of symmetry-related patches can round differently.
    ties = [row for row in all_routes if best - row[0] < 1e-12]
    want = target["selected"]
    [(score, path, hand, c)] = [
        row for row in ties if all(v == want[k] for k, v in row[1].items())
    ]
    at = want["at"]
    assert abs(c[at - 1] - max(c)) < 1e-12
    assert abs(score - want["ratio"]) < 1e-12 and abs(c[at - 1] - want["chord"]) < 1e-12
    a, b = path["anchor"], want["far"]
    hops = [row for row in path["contacts"] if row[5] % 3 == path["value"]]
    dep, arr, send, end = hops[0], hops[at - 1], hops[at], hops[-1]
    assert arr[3] == b == send[1] and dep[1] == a == end[3]
    assert 3 * (send[0] - arr[0]) + send[2] - arr[4] > 0
    assert 3 * (end[0] - dep[0]) + end[4] - dep[2] > 0
    assert dep[0] == path["start"] + 1
    assert end[0] == path["start"] + path["span"]
    return dict(
        appointments=len(tape["lab"]) * len(faces) * 3 // 2,
        returns=count,
        separated=len(all_routes),
        near_ties=len(ties),
        earliest_near_tie=[ties[0][1]["start"], ties[0][1]["anchor"]],
        A=a,
        B=b,
        value=path["value"],
        A_bracket=[path["start"], end[0]],
        launch=dep[:3],
        receive=[arr[0], b, arr[4]],
        forward=send[:3],
        returning=[end[0], a, end[4]],
        B_closes_between=list(range(arr[0], send[0])),
        returning_hand_still_at_A_before_read=(last[end[0] - 1][a] == hand),
        A_sign_at_close=int(signs[end[0] - 1, a]),
        A_load_at_close=int(sphere._codes(info)[a, 3 * end[0] - 1] // 3 % 3),
        support=c[at - 1],
        ratio=score,
    )


def report(root):
    manifest = s.digest(root / "manifest.json")
    selection = json.loads((s.HERE / "selection.json").read_bytes())
    assert s.digest(s.HERE / "ordinary.json") == manifest == selection["manifest"]
    book = json.loads((root / "manifest.json").read_bytes())
    assert book["plan"] == s.digest(s.HERE / "ORDINARY_PLAN.md")
    assert list(book["cases"]) == [f"L2-{1632000 + i}" for i in range(1, 9)]
    results = {}
    for key, row in book["cases"].items():
        path = root / key
        assert all(s.digest(path / f) == h for f, h in row["files"].items())
        with np.load(path / "pass.npz") as t, np.load(path / "versions.npz") as v:
            sample = json.loads((path / "home.json").read_bytes()), dict(t), dict(v)
        assert key == f"L{sample[0]['level']}-{sample[0]['seed']}"
        law.audit(*sample)
        target = selection["cases"][key]
        ref = None
        for seal in row["seals"] + target["seals"]:
            info, tape, signs, actual = law.deliver(*sample, seal["receiver"])
            assert actual == seal and "seed" not in info
            if ref is None:
                ref = info, tape, signs
            else:
                assert ref[0] == info
                np.testing.assert_array_equal(ref[2], signs)
                for k in tape:
                    np.testing.assert_array_equal(tape[k], ref[1][k], strict=True)
        result = check(*ref, target)
        assert [x["receiver"] for x in target["seals"]] == [result["A"], result["B"]]
        results[key] = result
    choice = max(results, key=lambda k: results[k]["ratio"])
    assert choice == selection["choice"]
    return dict(
        manifest=manifest,
        selection=s.digest(s.HERE / "selection.json"),
        choice=choice,
        slot_origin=0,
        cases=results,
    )


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), indent=1, allow_nan=False))
