"""All rest pairs. Oriented triangle automorphisms, chord Gram and dual work scores."""

from hashlib import sha256
import json

import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import norm

from ...unison_loom import balance
from .. import records
from ..cycles import prices
from .test_rest import HERE, PIN, audit_contacts


def geometry(faces):
    # An oriented edge at a pentagon fixes a map of the oriented mesh by
    # extension over adjacent triangles. Reversing each target triangle
    # enumerates the improper maps as an independent distance control.
    third = {}
    ids = {}
    for k, f in enumerate(faces):
        ids[frozenset(f)] = k
        for a, b, c in (f, f[1:] + f[:1], f[2:] + f[:2]):
            third[a, b] = c
    roots = np.flatnonzero(np.bincount(np.ravel(faces)) == 5)
    flags = [e for e in third if e[0] in roots]
    assert len(flags) == 60
    permutations = []
    for flip in (False, True):
        for image in flags:
            match = dict(zip(flags[0], image, strict=True))
            stack = [flags[0]]
            visited = set()
            while stack:
                a, b = stack.pop()
                if (a, b) in visited:
                    continue
                visited.add((a, b))
                c = third[a, b]
                x, y = match[a], match[b]
                opposite = third[y, x] if flip else third[x, y]
                match.setdefault(c, opposite)
                assert match[c] == opposite
                stack.extend([(b, a), (a, c), (c, b)])
            assert len(visited) == 240 and len(set(match.values())) == 42
            permutations.append([ids[frozenset(map(match.get, f))] for f in faces])
    assert np.unique(permutations, axis=0).shape == (120, 80)
    # Express every midpoint as a normalized sum of its two parent vertices.
    coeff = np.zeros((42, 12))
    coeff[roots] = np.eye(12)
    for k, r in enumerate(roots):
        for a, b in flags:
            if a == r:
                coeff[b, k] = 1
    near = coeff.T @ coeff == 1
    gram = np.where(
        near, 1 / np.sqrt(5), np.where((near @ near), -1 / np.sqrt(5), -1.0)
    )
    np.fill_diagonal(gram, 1)

    def unit(x):
        return x / np.sqrt(np.sum((x @ gram) * x, axis=1))[:, None]

    home = unit(unit(coeff)[faces].sum(axis=1))
    chord = np.sqrt(np.maximum(0, 2 - 2 * home @ gram @ home.T))
    return np.array(permutations), chord


def prefixes(info, tape, D, f, cuts):
    # Combine independent absolute and increment readings for every prefix.
    # Subtract the *weights* before squaring for overlapping measurements.
    C = balance.loops(info, D)
    B = csr_matrix(2 * C / abs(C).sum(0))
    y = np.vstack([(tape["lo"][1:] + tape["hi"][1:]) / 2, tape["close"][-1]])
    z = tape["rate"] @ np.array([0, 0.4, 0, -0.6])
    increments = f - (B @ z.T).T
    out = {}
    for k in cuts:
        current = f.copy()
        current[k:] = 0
        lag = np.vstack([current[1:], np.zeros(120)])
        for name, w, base in (
            ("first", lag / 6, np.count_nonzero(current) / 12),
            ("mid", (lag + current) / 12, 0),
        ):
            eta = prices.calibrate(B, w)
            opening = w - eta
            opening[:-1] += eta[1:]
            value = base + np.sum(y * opening) + np.sum(increments * eta)
            weights = np.r_[
                np.sqrt(3) * opening.ravel(), -np.sqrt(39) / 5 * (B.T @ eta.T).ravel()
            ]
            out[name, k] = value, weights
    return out


def test_distances_and_all_joint_prices():
    report = json.loads((HERE / "distance.json").read_bytes())
    base = HERE / "sample"
    assert (
        sha256((base / "manifest.json").read_bytes()).hexdigest()
        == PIN
        == report["manifest"]
    )
    assert sha256((HERE / "DISTANCE.md").read_bytes()).hexdigest() == report["plan"]
    z = report["threshold"]
    groups = {g: [] for g in ("all", "nondecreasing", "turn", "identical")}
    faces = None
    for key, info, tape in records.cases(base):
        if faces is None:
            faces = info["faces"]
            perm, chord = geometry(faces)
        assert faces == info["faces"]
        D = balance.design(info)[0]
        f, _, options, load = audit_contacts(info, tape, D)
        options = [(-n, i, j) for n, i, j, pairs in options if pairs == 1]
        cuts = {k for _, i, j in options for k in (i, j)}
        score = prefixes(info, tape, D, f, cuts)
        entries = report["cases"][key]
        rows = {(r["i"], r["j"]): r for r in entries}
        assert len(rows) == len(entries) == len(options)
        for n, i, j in options:
            row = rows[i, j]
            u, v = [[int(x.argmin()), int(x.argmax())] for x in load[[i - 1, j - 1]]]
            assert row["u"] == u and row["v"] == v and row["moves"] == n
            a, b = chord[tuple(u)], chord[tuple(v)]
            np.testing.assert_allclose(row["sep"], [a, b], atol=1e-12, rtol=0)
            iso = (perm[:, u] == v).all(1)
            # Swapping signs or reflecting can preserve the length. Neither
            # by itself qualifies the ordered endpoints for a proper turn.
            tied = iso.any() or (perm[:, u] == v[::-1]).all(1).any()
            assert tied == (abs(a - b) < 1e-10)
            classes = ["all"]
            if b > a or tied:
                classes.append("nondecreasing")
            if iso[:60].any():
                classes.append("turn")
            if u == v:
                classes.append("identical")
            assert classes == row["classes"]
            lower = []
            for name in ("first", "mid"):
                x, w = score[name, i]
                y, t = score[name, j]
                estimate = y - x
                se = np.sqrt(np.sum((t - w) ** 2))
                got = row["score"][name]
                np.testing.assert_allclose(
                    [estimate, se], [got["value"], got["se"]], rtol=1e-9, atol=1e-10
                )
                lower.append(estimate - z * se)
            for g in classes:
                groups[g].append((min(lower), key, i, j))
    np.testing.assert_allclose(2 * len(groups["all"]) * norm.sf(z), 0.01)
    for name, rows in groups.items():
        result = report["results"][name]
        assert result["count"] == len(rows)
        assert result["histories"] == len({r[1] for r in rows})
        assert result["positive"] == sum(r[0] > 0 for r in rows)
        best = result["best"]
        value, key, i, j = max(rows)
        assert (best["key"], best["i"], best["j"]) == (key, i, j)
        np.testing.assert_allclose(value, best["lower"], atol=1e-10)
