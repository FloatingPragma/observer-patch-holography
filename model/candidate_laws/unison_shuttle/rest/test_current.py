"""Check signed trips by outgoing records and flux by a grounded Cholesky solve."""

from graphlib import TopologicalSorter
import json

import numpy as np
from scipy.stats import norm, chi2

from ...chime import sphere, memory
from .. import records
from . import current


def paths(info, slots, hands, row):
    i, j = row["i"], row["j"]
    words = sphere._codes(info).reshape(80, -1, 3).transpose(1, 0, 2).astype(int)
    q = words[i - 1 : j, :, -1] // 3 % 3 - 1
    np.testing.assert_array_equal(abs(q).sum(1), 2)
    np.testing.assert_array_equal(q.sum(1), 0)
    D = np.zeros((80, 120))
    addresses = memory.chart(info)[2]
    ids = np.arange(80)[:, None]
    D[ids, addresses] = np.where(ids < np.asarray(info["neighbors"]), 1, -1)
    index = np.full((80, 80), -1)
    index[ids, info["neighbors"]] = addresses
    events = {s: [] for s in [1, -1]}
    delays = 0.0
    signs = 0
    # Reconstruct contact precedence as edges of a DAG. Reverse it so
    # peeling all ready vertices yields the latest admissible layers.
    directions = current.chart(info["faces"]).xyz[info["faces"]].mean(1)
    directions /= np.linalg.norm(directions, axis=1, keepdims=True)
    for t in range(i, j):
        order = index[ids, slots[t]].tolist()
        dag = TopologicalSorter()
        for a, b, c in order:
            dag.add(a, b)
            dag.add(b, c)
        dag.prepare()
        level = {}
        k = 0
        while dag.is_active():
            ready = dag.get_ready()
            for e in ready:
                level[e] = k
            dag.done(*ready)
            k += 1
        assert k == row["layers"][t - i] and len(level) == 120
        old, new = words[t] // 27, words[t] // 3 % 3
        changed = (old != new).any(axis=1)
        np.testing.assert_array_equal(abs(hands[t]), changed)
        signs += int(changed.sum())
        moves = []
        for h, r in zip(*np.where((old != 1) & (new == 1))):
            dest = int(slots[t, h, r])
            label = k - level[order[h][r]]
            s = int(old[h, r] - 1)
            moves.append((label, h, dest, s))
        lag = np.zeros(80)
        for label, h, dest, s in sorted(moves):
            assert h == (events[s][-1][-1] if events[s] else np.argmax(q[0] * s))
            events[s].append([t + 1, label, dest])
            velocity = np.linalg.norm(directions[h] - directions[dest]) * k / 32
            assert velocity < 1
            loss = velocity**2 / (k * (1 + np.sqrt(1 - velocity**2)))
            lag[h], lag[dest] = lag[dest] + loss, lag[h] + loss
        delays += lag @ lag
    assert signs == row["moved_hands"]
    np.testing.assert_allclose(row["hand_bound"], 0.70 * np.sqrt(delays))
    for s, name in [(1, "plus"), (-1, "minus")]:
        endpoint = (s * q).argmax(1)
        assert row[name]["cuts"] == endpoint.tolist()
        assert row[name]["arrivals"] == events[s]
        v = [endpoint[0]] + [a[-1] for a in events[s]]
        np.testing.assert_array_equal(np.bincount(v, minlength=80), row[name]["visits"])
        speed = [
            np.linalg.norm(directions[u] - directions[w])
            * row["layers"][t - i - 1]
            / 32
            for u, (t, _, w) in zip(v[:-1], events[s], strict=True)
        ]
        np.testing.assert_allclose(max(speed), row[name]["peak"])
    assert sum(map(len, events.values())) == row["moves"]
    return D, q


def partial(target, other):
    """Remove the other direction at each cut, then fit the static component."""
    unit = other / np.linalg.norm(other, axis=1, keepdims=True)

    def remove(x):
        return x - (unit * x).sum(axis=1, keepdims=True) * unit

    gram = len(unit) * np.eye(79) - unit.T @ unit
    static = np.linalg.lstsq(gram, remove(target).sum(0), rcond=1.0e-11)[0]
    residual = remove(target - static)
    np.testing.assert_allclose(residual.sum(0), 0, atol=1.0e-10)
    return residual


def projections(D, q0, q, means):
    # Drop home zero, then center the spatial weights. This gives an
    # independent orthonormal frame for all neutral source differences.
    L = np.linalg.cholesky(3 * D[1:] @ D[1:].T)
    W = np.column_stack((np.zeros(79), np.linalg.inv(L))).T
    W -= W.mean(axis=0)
    pos = W[q.argmax(1)]
    neg = -W[q.argmin(1)]
    X = pos + neg
    Y = (means @ D.T + q0) @ W
    controls = {
        "fixed": np.broadcast_to(X[0], X.shape),
        "delayed": np.vstack((X[0], X[:-1])),
    }
    out = {}
    for k, c in controls.items():
        llr = ((Y - c) ** 2 - (Y - X) ** 2).sum() / 2
        information = ((X - c) ** 2).sum()
        out[k] = [information, llr + information / 2]
    for k, w in [
        ("motion", X - X.mean(0)),
        ("plus", partial(pos, neg)),
        ("minus", partial(neg, pos)),
    ]:
        out[k] = [(w * w).sum(), (w * Y).sum()]
    return out, ((X - Y) ** 2).sum()


def test_receiver_motion():
    obj = json.loads((current.HERE / "current.json").read_bytes())
    assert (
        records.booking.digest(current.ROOT / "manifest.json")
        == obj["manifest"]
        == current.PIN
    )
    assert records.booking.digest(current.ROOT / "receipts.json") == obj["receipts"]
    assert records.booking.digest(current.HERE / "result.json") == obj["selection"]
    meta = json.loads((current.ROOT / "manifest.json").read_bytes())
    cutoff = norm.isf(0.01 / (33 * 12))
    joint = {k: np.zeros(2) for k in current.TESTS}
    resolved = []
    for key, pin in meta["cases"].items():
        info, tape, hands, seals = records.receive(current.ROOT, key, pin)
        assert [s["receiver"] for s in seals] == [0, 79]
        row = obj["cases"][key]
        if row is None:
            assert current.window(info, tape["lab"]) is None
            continue
        D, q = paths(info, tape["lab"], hands, row)
        y = (tape["lo"] + tape["hi"])[row["i"] : row["j"] + 1] / 2
        q0 = np.asarray(info["initial_loads"]) - 1
        scores, stat = projections(D, q0, q, y)
        np.testing.assert_allclose(stat, row["flux"]["residual"])
        tests = []
        for k, (precision, score) in scores.items():
            joint[k] += [precision, score]
            z = score / np.sqrt(precision)
            result = row["flux"][k]
            np.testing.assert_allclose(
                [z, score / precision, score - precision / 2],
                [result["z"], result["gain"], result["advantage"]],
                atol=1.0e-9,
                rtol=0,
            )
            if k in current.SIGNS:
                tests.append(z > cutoff)
        if all(tests):
            resolved.append(key.split("/")[1])
        # A static detector has no motion score. An arbitrary time-varying
        # other-track amplitude must also leave the isolated sign score zero.
        signal = current.statistics(D, q0, q, np.tile(y.mean(0), (len(y), 1)))
        assert abs(signal["motion"][1]) < 1.0e-10
    for k, (precision, score) in joint.items():
        pooled = obj["pooled"][k]
        np.testing.assert_allclose(
            [pooled["gain"], pooled["z"]],
            [score / precision, score / np.sqrt(precision)],
        )
    pooled = obj["pooled"]
    np.testing.assert_allclose(
        pooled["two_sided"], 2 * chi2.cdf(pooled["residual"], 79 * 1130)
    )
    assert resolved == ["L1-910082", "L1-910326", "L1-910332"]
    assert obj["both"] == 3
    joint_check = obj["joint_check"]
    assert [k.split("/")[1] for k in joint_check["cases"]] == ["L1-910326", "L1-910332"]
    rest = json.loads((current.HERE / "result.json").read_bytes())
    for k, lower in joint_check["cases"].items():
        for name, bound in lower.items():
            work = rest["cases"][k]["selected"][name]["joint"]
            assert bound > 0
            p = norm.sf((work["value"] - bound) / work["se"])
            np.testing.assert_allclose(2 * p * 262, 0.01)


def test_nuisance_invariance():
    # Pure calibration test. Include a rank-deficient other path.
    rng = np.random.default_rng(9018)
    target, other = rng.normal(size=(2, 25, 79))
    for nuisance in [other, np.tile(other[0], (25, 1))]:
        perturbation = rng.normal(size=(1, 79)) + rng.normal(size=(25, 1)) * nuisance
        result = current.remove_other(target + perturbation, nuisance)
        np.testing.assert_allclose(
            result, partial(target, nuisance), atol=1.0e-10, rtol=0
        )
        assert abs((result * perturbation).sum()) < 1.0e-10
