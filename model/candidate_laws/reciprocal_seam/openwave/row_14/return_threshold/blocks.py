"""Regroup by weak-stock counts, charge blinded. Compare with the alternating source."""

import argparse
from hashlib import sha256
from itertools import combinations
import json

import numpy as np
from scipy.linalg import expm
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

from .alternating import HERE, chamber, frame_matrix, profile, rounded
from .lines import Target
from .contrast import orientation, witness
from .pulses import banks, open_pick, read, run

OUT = HERE / "blocks.json"


def partitions(s):
    if not s:
        yield []
        return
    for two in combinations(s[1:], 2):
        group = (s[0], *two)
        left = tuple(i for i in s if i not in group)
        for rest in partitions(left):
            yield [list(group), *rest]


def locate(t, vec):
    """The signed record is opened only after all partitions have been compared."""
    w = np.array(t.sites) != 1
    p = np.sum(abs(vec.reshape(len(w), -1)) ** 2, axis=1)
    assert abs(sum(p) - 1) < 1e-10
    vals = []
    for triples in partitions(tuple(range(9))):
        counts = w[:, triples].sum(axis=2)
        hit = float(p @ (counts == 1).all(axis=1))
        error = float(p @ (((counts - 1) ** 2).sum(axis=1)))
        vals.append((hit, error, triples))
    assert len(vals) == 280
    plain = vals[0]
    scores = {}
    for k, sign in enumerate([1, -1]):
        order = sorted(vals, key=lambda row: round(sign * row[k], 11), reverse=True)
        best = [z for z in order if abs(z[k] - order[0][k]) < 1e-9]
        scores["hit" if k == 0 else "squared_error"] = dict(
            winners=len(best),
            best=best[0],
            runner_up=order[len(best)] if len(best) < len(order) else None,
            ahead_of_consecutive=sum(
                sign * (row[k] - plain[k]) > 1e-9 for row in order
            ),
        )
    return dict(consecutive=plain, scores=scores, profile=profile(np.array(t.sites), p))


def returns(words, index, wave, b):
    """Measure the odd probability on each full transposition, preserving all seam writes."""
    table = []
    for j, k in combinations(range(9), 2):
        move = list(range(j, k)) + list(range(k - 2, j - 1, -1))
        # Compute every diagonal contribution in the support of the
        # crossed arm, allowing its partner to have zero amplitude.
        odd = 0.5
        for i in np.flatnonzero(wave):
            w, f = run(words[i], b, move)
            assert f[-1] == b
            odd -= 0.5 * wave[i] * wave[index[w]]
        table.append([j, k, float(odd)])
    inside = [r for r in table if r[0] // 3 == r[1] // 3]
    out = [r for r in table if r[0] // 3 != r[1] // 3]
    assert len(inside) == 9 and min(r[2] for r in inside) > 1 - 1e-10
    return dict(odd=table, other_max=max(r[2] for r in out))


def setup(p, held):
    t = Target(9, p)
    b = -p
    words, idx, h = chamber(t, b)
    if held:
        h += diags(np.repeat(t.boundary() / 2, 90))
    f = frame_matrix(t) / 36
    small = f.T @ (h @ f)
    vals, z = np.linalg.eigh(small)
    v = z[:, 0]
    ray = f @ v
    _, _, u = t.lowest(b, held=held)
    sources = []
    for phase in [1, -1]:
        c = np.exp(2j * np.pi / 3 * phase * np.arange(3)) / np.sqrt(3)
        launch = f @ c
        before = profile(
            np.array(t.sites), (abs(launch.reshape(-1, 90)) ** 2).sum(axis=1)
        )
        assert np.allclose(before["groups"], p / 3)
        sources.append(
            [phase, float(abs(launch @ u.ravel()) ** 2), float(abs(c @ v) ** 2)]
        )
    out = dict(
        idle_flux_pair=[b + 3 * p, b],
        sources_phase_open_monitored=sources,
        source_groups=[round(i, 12) for i in before["groups"]],
        before=locate(t, u),
        after=locate(t, ray),
        matrix_x54=np.rint(small * 54).astype(int).tolist(),
        ground=vals[0],
        next_line=vals[1],
        return_test=returns(words, idx, ray, b),
        contrast=witness(words, idx, ray, b),
        before_ends=orientation(words, b, u.ravel()),
        after_ends=orientation(words, b, ray),
    )
    assert np.allclose(small * 54, out["matrix_x54"], atol=1e-9, rtol=0)
    # Repeated checks over one action. Projection at each reading.
    # 'held' separately denotes the continuous exterior label comparison.
    finite = {}
    for count in (8, 64, 512):
        one = f.T @ expm_multiply((-1j / count) * h, f)
        filtered = np.linalg.matrix_power(one, count)
        final = filtered @ v
        retained = float(np.vdot(final, final).real)
        quality = float(abs(v @ final) ** 2 / retained)
        out.setdefault("repeat", []).append([count, retained, quality])
        finite[count] = filtered
    return out, (words, idx, f, v, small, finite)


def transfer(arm0, arm1):
    words, _, f, u, h, x = arm0
    _, idx, g, v, k, y = arm1
    plan = open_pick(0) + [9] + open_pick(5)
    lift = np.zeros((3, 3))
    for i in np.flatnonzero(np.any(f, axis=1)):
        w, flux = run(words[i], 0, plan)
        if w[-1] == 5 and flux[-1] == -1:
            j = idx[w]
            lift += np.outer(g[j], f[i])
            restored, ff = run(w, -1, plan[::-1])
            assert restored == words[i] and ff[-1] == 0
    assert np.linalg.norm(lift) > 0
    data = dict(pickup=lift.tolist(), selected=float(abs(v @ lift @ u) ** 2))
    for key in ["ideal", *x]:
        a, b = (expm(-1j * h), expm(-1j * k)) if key == "ideal" else (x[key], y[key])
        history, rev = [], []
        for d in range(3):
            early = v @ np.linalg.matrix_power(b, d) @ lift @ u
            late = v @ lift @ np.linalg.matrix_power(a, d) @ u
            history.append(banks(early, late))
            rev.append(banks(late, early))
        lines = dict(phase_counters=history)
        if key == "ideal":
            lines.update(release=read(history), inverse=read(rev))
        else:
            left, r, c, s = history[1]
            lines.update(
                apparent_phase=float(np.arctan2(c - s, left - r)),
                visibility=float(np.hypot(left - r, c - s) / (left + r)),
            )
        data[str(key)] = lines
    return data


def study():
    primary = json.loads((HERE / "readings.json").read_bytes())
    data = dict(
        plan=sha256((HERE / "BLOCKS.md").read_bytes()).hexdigest(),
        manifest_sha256=primary["manifest_sha256"],
    )
    for name, held in [("stopped", False), ("held_same_windings", True)]:
        n, i = setup(0, held)
        p, j = setup(1, held)
        pulse = transfer(i, j)
        assert abs(n["ground"] - p["ground"] - pulse["ideal"]["release"]) < 1e-10
        data[name] = dict(neutral=n, positive=p, transfer=pulse)
    return rounded(data)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--write", action="store_true")
    table = study()
    if cli.parse_args().write:
        with OUT.open("x") as f:
            f.write(json.dumps(table, indent=2) + "\n")
    else:
        assert table == json.loads(OUT.read_bytes())
    for key in ("stopped", "held_same_windings"):
        x = table[key]
        print(
            key,
            x["transfer"]["selected"],
            x["transfer"]["ideal"]["release"],
            x["transfer"]["512"],
        )
        for name in ("neutral", "positive"):
            m = x[name]
            print(
                name,
                m["sources_phase_open_monitored"],
                m["repeat"],
                m["return_test"]["other_max"],
            )
            print("open", m["before"])
            print("monitored", m["after"])
