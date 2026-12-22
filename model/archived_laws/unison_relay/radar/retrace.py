"""Read disjoint-patch retraces in existing Relay deliveries, without running a law."""

from collections import Counter, defaultdict
import json
from math import sqrt
from pathlib import Path

import numpy as np

from ...unison.round_screen import geometry
from ...unison_reply import front, packet
from ..echo import clock
from ..exchange import acquire, bearing_runs, remote, steer
from ..strings import runs

HERE = Path(__file__).parent
RULER = HERE.parent / "ruler.json"
SOURCES = {"early": acquire, "delayed": remote, "bearing": bearing_runs, "paths": runs}
WITNESS = "1-20"


def stories(words, visits, release):
    """Follow a unique non-single through singles. Stop at ANY other non-single."""
    histories = [[] for _ in range(20)]
    for k in range(release - 1, len(words)):
        slots = [0] * 20
        for a, b in front._contacts(visits[k]):
            w = int(words[k, a, slots[a]])
            v = int(words[k, b, slots[b]])
            slots[a] += 1
            slots[b] += 1
            x, y, u, z = (w // p % 3 for p in (27, 9, 3, 1))
            if v != 27 * y + 9 * x + 3 * z + u:
                raise ValueError("different contact words")
            if x != 1 and y != 1:
                for j in (a, b):
                    if histories[j]:
                        yield histories[j]
                    histories[j] = []
            elif x != u:
                if x == 1:
                    a, b = b, a
                charge = x + y - 2
                if histories[b] or (histories[a] and histories[a][-1][-1] != charge):
                    raise ValueError("discontinuous path")
                histories[b] = histories[a]
                histories[a] = []
                histories[b].append((k + 1, a, b, charge))
    yield from filter(bool, histories)


def retraces(story, faces):
    """Include all simple outward prefixes with uninterrupted exact reversal."""
    for i in range(1, len(story)):
        turn = story[i][1]
        seen = {turn}
        for j in range(min(i, len(story) - i)):
            a, b = story[i - 1 - j], story[i + j]
            if a[1] in seen or a[1:3] != b[2:0:-1]:
                break
            seen.add(a[1])
            if set(faces[a[1]]).isdisjoint(faces[turn]):
                yield story[i - 1 - j : i + j + 1]


def seam_lags(faces, neighbors):
    """One kick reads loops on its two corners. Distances count dependence steps."""
    seams = {
        (a, b): set(faces[a]).intersection(faces[b])
        for a, row in enumerate(neighbors)
        for b in row
        if a < b
    }
    if len(seams) != 30 or any(len(s) != 2 for s in seams.values()):
        raise ValueError("expected closed L0")
    adj = np.array([[bool(x & y) for y in seams.values()] for x in seams.values()])
    dist = np.where(adj, 1, len(seams))
    np.fill_diagonal(dist, 0)
    for k in range(len(seams)):
        dist = np.minimum(dist, dist[:, k, None] + dist[k, None, :])
    return {
        (e, f): int(dist[i, j])
        for i, e in enumerate(seams)
        for j, f in enumerate(seams)
    }


def patch_chord(x, y):
    """Sharp unit-radius chord on the three disjoint L0 patch types."""
    dots = x @ y.T
    c = 1 / sqrt(5)
    types = {
        (1, 3): sqrt((5 - sqrt(5)) / 10),
        (2, 1): c,
        (3, 0): -c,
    }
    return sqrt(2 - 2 * types[(int((dots < -0.9).sum()), int((dots > 0).sum()))])


def timing(trip, patches, lags, radius):
    n = len(trip) // 2
    a, b = trip[0][1], trip[n][1]
    send, receive = trip[0][0], trip[-1][0]
    arrive, depart = trip[n - 1][0], trip[n][0]
    e, f = (tuple(sorted(move[1:3])) for move in (trip[0], trip[n - 1]))
    lag = lags[e, f]
    if arrive >= depart or lag < 2:
        raise ValueError("repeated visit or intersecting endpoints")
    # The clock dates intervals. Allow the entire departure and return intervals.
    budget = receive - send + 1
    chord = patch_chord(patches[a], patches[b])
    return dict(
        path=[v[1] for v in trip[:n]] + [b],
        charge=trip[0][-1],
        writes=[v[0] for v in trip],
        budget=budget,
        minimum_isolated_lag=lag,
        early_legs=int(arrive - send < lag) + int(receive - depart < lag),
        chord_per_radius=chord,
        minimum_flat_periods=2 * chord * radius,
    )


def panel(name, key):
    if name == "early":
        return "early_resolution" if key.startswith("0-") else "early_fresh"
    if name == "bearing" and key.startswith("sweep-"):
        return "bearing_sweep"
    if name == "paths":
        return (
            "path_calibration"
            if key.startswith("cal-")
            else ("path_blind" if int(key) <= 96 else "path_signal")
        )
    return name


def contrast(arms):
    """Difference away common meter errors at the third opening, before release."""

    def read(arm, s):
        i, t, h = arm
        steer.read(i, t, h, 1, s)
        mid = (t["lo"][2] + t["hi"][2]) / 2
        loops = t["rate"][2][:, [0, 2]]
        return mid, loops

    neutral, background = read(arms[1], 0)
    costs = []
    for j in (0, 2):
        mid, loops = read(arms[j], j - 1)
        delta = mid - neutral
        kin = float(delta @ delta / 12)
        pot = float(-6 / 25 * (loops - background).sum())
        costs.append(dict(kinetic=kin, potential=pot, total=kin + pot))
    return costs


def report():
    ruler = json.loads(RULER.read_bytes())
    radius = ruler["radius_floor"]
    panels = defaultdict(Counter)
    matched = defaultdict(lambda: defaultdict(dict))
    receipts, active, witness, shortest = {}, set(), {}, {}
    faces = None
    for name, source in SOURCES.items():
        receipts[name] = packet.digest(source.BOOK)
        cases = json.loads(source.BOOK.read_bytes())["cases"]
        release = 3 if name == "early" else 26
        for key, (i, t, h) in source.load():
            sig = clock.commitment(i, t, h)
            seals = cases[key]["seals"]
            if sig in active or any(s["active_sha256"] != sig for s in seals):
                raise ValueError("duplicate or unverified active record")
            active.add(sig)
            if faces is None:
                faces = i["faces"]
                patches = geometry.chart(faces).xyz[faces]
                lags = seam_lags(faces, i["neighbors"])
            if faces != i["faces"] or len(h) < release:
                raise ValueError("wrong screen or premature end")
            p = panel(name, key)
            rows = [
                timing(trip, patches, lags, radius)
                for story in stories(front._words(i), t["lab"], release)
                for trip in retraces(story, faces)
            ]
            fast = [r for r in rows if r["budget"] == 2]
            flat = [r for r in rows if r["minimum_flat_periods"] > r["budget"]]
            early = [r for r in rows if r["early_legs"]]
            panels[p].update(
                arms=1,
                active_writes=len(h),
                with_return=int(bool(rows)),
                windows=len(rows),
                adjacent_writes=len(fast),
                with_early_leg=int(bool(early)),
                early_leg_windows=len(early),
                with_flat_conflict=int(bool(flat)),
                flat_conflict_windows=len(flat),
            )
            if fast:
                shortest[name + "/" + key] = fast
            if name in ("early", "delayed"):
                group, arm = key.rsplit("-", 1)
                # Each arm is read separately. Compare exact route, sign and dates.
                matched[p][group][int(arm)] = sorted(
                    (r["path"], r["charge"], r["writes"]) for r in rows
                )
                if name == "early" and group == WITNESS:
                    witness[int(arm)] = (i, t, h)

    pairs, shifts = {}, {}
    for p, trials in matched.items():
        counts = Counter()
        for group, arms in trials.items():
            neg, zero, pos = (arms[j] for j in range(3))
            # Match a departure at the same write, charge, and complete outward
            # path. At an origin the first seam is visited once per write.
            tables = []
            for arm in (neg, zero, pos):
                index = {(k[0], q, tuple(path)): k for path, q, k in arm}
                if len(index) != len(arm):
                    raise ValueError("ambiguous departure")
                tables.append(index)
            common = set.intersection(*(set(t) for t in tables))
            for key in sorted(common):
                dates = [t[key] for t in tables]
                if len({k[-1] for k in dates}) > 1:
                    shifts.setdefault(p + "/" + group, []).append(
                        dict(path=list(key[2]), charge=key[1], writes=dates)
                    )
            counts.update(
                same_dispatch_and_route=len(common),
                triplets=1,
                any_return=int(any(arms.values())),
                same_nonempty=int(bool(neg) and neg == zero == pos),
                reversal_differs=int(neg != pos),
                reversal_changes_presence=int(bool(neg) != bool(pos)),
                signed_agree_but_neutral_differs=int(neg == pos != zero),
            )
        pairs[p] = counts
    return dict(
        receipts=receipts,
        ruler_sha256=packet.digest(RULER),
        radius_floor=radius,
        distinct_arms=len(active),
        panels=panels,
        paired_controls=pairs,
        matched_return_shifts=shifts,
        adjacent_writes=shortest,
        prelaunch_field_minus_plus=contrast(witness),
    )


if __name__ == "__main__":
    (HERE / "retrace.json").write_text(json.dumps(report(), indent=1) + "\n")
