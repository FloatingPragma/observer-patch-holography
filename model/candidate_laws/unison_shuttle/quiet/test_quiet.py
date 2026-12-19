"""Audit natural arc selection, order information and independent meter scores."""

from functools import lru_cache
import json

import numpy as np
from scipy.special import gammaincc

from ...unison_loom import reader
from .. import records
from ..relay.test_loops import forecast
from ..relay.test_paths import Arm
from .read import ROOT


def selected(faces, arm, currents):
    # The earliest possible release (write two) suffices on all twelve bookings.
    for k in range(faces.max() + 1):
        inside = (faces == k).any(1)
        x = arm.start[1, inside]
        if (x == 0).sum() == (x == 2).sum() == 1 and (arm.end[1, inside] == 1).all():
            if not currents[inside[arm.low] ^ inside[arm.high]].any():
                return k


def fixed_slots(arm, f):
    """Compute both outgoing loads at every slot without using any meter."""
    peers = arm.slots[1]
    i = np.arange(len(peers))[:, None]
    gain = np.zeros((len(i), len(i)), int)
    gain[arm.low, arm.high] = f
    gain -= gain.T
    after = np.zeros_like(gain)
    after[i, peers] = arm.start[1, :, None] + np.cumsum(gain[i, peers], axis=1)
    return after.min() >= 0 and after.max() <= 2 and np.max(abs(after - after.T)) <= 1


def movable(arm, ring, ballot, alt, boundary):
    """Reinsert unequal-load ring contacts by changing their withheld closes.

    With the boundary included, freeze all other contacts in their observed
    relative order. A success is a witness. Dropping the boundary and retaining
    just the forced zero-priority tie gives a necessary test for any witness.
    """
    x = arm.start[1]
    a, b = arm.low, arm.high
    left, right = np.isin(a, ring), np.isin(b, ring)
    interior = left & right
    domain = np.flatnonzero(left | right if boundary else interior)
    free = set(np.flatnonzero(interior & (x[a] != x[b])))

    def rank(e):
        delta = x[a[e]] - x[b[e]]
        priority = delta * arm.tape["close"][0, e] - abs(delta) / 2 if boundary else 0
        return priority, sorted((ballot[a[e]], ballot[b[e]]), reverse=True)

    forced = set(domain) - free

    @lru_cache(None)
    def possible(pending):
        if not pending:
            return True
        loads = {h: x[h] for h in ring}
        for e in set(domain) - pending:
            if interior[e]:
                loads[a[e]] += alt[e]
                loads[b[e]] -= alt[e]
        choices = free & pending
        if pending - free:
            nxt = max(pending - free, key=rank)
            # An adjustable score can go above or below the whole tie.
            # For a witness never interleave it into a fixed equal-score block.
            if (
                boundary
                and forced - pending
                and min(map(rank, forced - pending))[0] == rank(nxt)[0]
            ):
                choices.clear()
            choices.add(nxt)
        for e in choices:
            i = loads.get(a[e], arm.old_low[1, e]) + alt[e]
            j = loads.get(b[e], arm.old_high[1, e]) - alt[e]
            if (
                0 <= min(i, j)
                and max(i, j) <= 2
                and abs(i - j) <= 1
                and possible(pending - {e})
            ):
                return True
        return False

    return possible(frozenset(domain))


def check_meters(info, tape, arm, r, row):
    mesh = reader.layout({k: info[k] for k in ("faces", "partners", "level")})
    d = tape["lo"][0] - tape["hi"][0]
    # Only supply writes one and two. The empty last slot asks for the next
    # output before any further gain. No write-three measurement is supplied.
    prefix = np.zeros((3, len(mesh.pair)), int)
    prefix[:2] = arm.gain[:2]
    prefix[1, np.isin(mesh.pair, r["ring"]).all(1)] = 0
    paths = [p["path"] for p in r["paths"]]
    first = [forecast(mesh, d, prefix, 1, p)[0] for p in paths]
    charge = arm.gain[:22].copy()
    charge[:2] = prefix[:2]
    a, b = [forecast(mesh, d, charge, 1, p) for p in paths]
    np.testing.assert_array_equal(first, [a[0], b[0]])
    y = np.c_[
        tape["rate"][2:22].reshape(20, -1), (tape["lo"][2:22] + tape["hi"][2:22]) / 2
    ]
    home = np.isin(np.arange(mesh.n), r["ring"])
    source = np.unique(np.array(info["faces"])[home])
    outside = np.r_[
        ~np.isin(np.arange(mesh.corners), source).repeat(4), ~home[mesh.pair].any(1)
    ]
    c = 4 * r["corner"]
    for group, idx in [
        ("all", slice(None)),
        ("outside", np.s_[:, outside]),
        ("next", 0),
        ("ring", np.s_[:, c : c + 4]),
    ]:
        rss = np.array([np.sum((y - m)[idx] ** 2) / 3 for m in (a, b)])
        gap = np.linalg.norm((a - b)[idx]) / np.sqrt(3)
        v = y[idx].size
        p = gammaincc(v / 2, rss / 2)
        for which in ("actual", "rounded"):
            s = row[which][group]
            assert v == s["values"]
            np.testing.assert_allclose(
                [gap, (rss[1] - rss[0]) / (2 * gap), *2 * np.minimum(p, 1 - p)],
                [s["gap"], s["score"], s["tail_a"], s["tail_b"]],
                atol=1e-8,
                rtol=0,
            )
    residuals = [np.sum((y[0] - m) ** 2) for m in first]
    signed = (1 if row["truth"] == "a" else -1) * (residuals[1] - residuals[0]) / 6
    return signed, np.sum((first[0] - first[1]) ** 2) / 3


def test_quiet():
    data = json.loads((ROOT.parent / "result.json").read_text())
    assert data["manifest"] == records.booking.digest(ROOT / "manifest.json")
    manifest = json.loads((ROOT / "manifest.json").read_text())
    assert manifest["quiet_plan"] == records.booking.digest(ROOT.parent / "PLAN.md")
    rows = data["cases"]
    assert set(rows) == {f"shuttle/L2-{n}/quiet" for n in range(240191, 252191, 1000)}
    ambiguous, forced, forward = [], [], []
    for name, info, tape in records.cases(ROOT):
        row = rows.pop(name)
        r = row["launch"]
        assert (
            row["writes"] == info["passes"] >= 22
            and r["write"] == 2
            and row["horizon"] == 20
        )
        arm = Arm(info, tape)
        faces = np.array(info["faces"])
        k = r["corner"]
        assert set(r["ring"]) == set(np.flatnonzero((faces == k).any(1)))
        forward.append(check_meters(info, tape, arm, r, row))
        actual = arm.gain[1]
        assert fixed_slots(arm, actual)
        mask = np.isin(arm.low, r["ring"]) & np.isin(arm.high, r["ring"])
        paths = [p["path"] for p in r["paths"]]
        short, long = sorted(paths, key=len)
        assert len(short) < len(long) and paths["ab".index(row["truth"])] == short
        for path in paths:
            assert arm.start[1, path[0]] == 2 and arm.start[1, path[-1]] == 0
            directed = set(zip(path, path[1:]))
            f = actual.copy()
            for e in np.flatnonzero(mask):
                a, b = arm.low[e], arm.high[e]
                f[e] = int((b, a) in directed) - int((a, b) in directed)
            assert np.count_nonzero(f[mask]) == len(path) - 1
            net = np.bincount(arm.low, f, len(faces)) - np.bincount(
                arm.high, f, len(faces)
            )
            np.testing.assert_array_equal(arm.start[1] + net, arm.end[1])
            assert selected(faces, arm, f) == k
            if path == short:
                np.testing.assert_array_equal(f, actual)
            else:
                if fixed_slots(arm, f):
                    ambiguous.append(name)
                if not movable(arm, r["ring"], info["ballots"], f, True):
                    assert not movable(arm, r["ring"], info["ballots"], f, False)
                    forced.append(name)
    assert not rows
    likelihood, distance = np.sum(forward, axis=0)
    pooled = json.loads((ROOT.parent / "forward.json").read_text())["next"]
    np.testing.assert_allclose(
        [pooled["log_likelihood_ratio"], pooled["score"], pooled["expected"]],
        [likelihood, likelihood / np.sqrt(distance), np.sqrt(distance) / 2],
        atol=1e-8,
        rtol=0,
    )
    assert ambiguous == ["shuttle/L2-245191/quiet"]
    assert forced == ["shuttle/L2-247191/quiet"]
