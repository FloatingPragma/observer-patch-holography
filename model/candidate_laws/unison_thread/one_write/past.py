"""Compare the history of 397 before two routes, and their fresh conditional odds."""

import json
import sys
from fractions import Fraction
from pathlib import Path
import numpy as np

from . import settle as s, read, ordinary as o, outcomes, large, fork

A = 397
T = 54


def odds(pairs, ballot, loads, close):
    """Only inputs available in the combined record through close 54."""
    i, j = pairs.T
    delta = loads[i] - loads[j]
    score = delta * close - abs(delta) / 2
    low, high = np.sort(ballot[pairs], axis=1).T
    order = np.lexsort((-low, -high, -score)).tolist()
    visits = [[] for _ in loads]
    for e in order:
        visits[i[e]].append(int(j[e]))
        visits[j[e]].append(int(i[e]))
    if visits[A][1] != 394:
        raise ValueError("different tested contact")
    past = {A, 394}
    cut = order.index(pairs.tolist().index([394, A]))
    parents = []
    for e in reversed(order[:cut]):
        if i[e] in past or j[e] in past:
            past.update((int(i[e]), int(j[e])))
            parents.append(e)
    if [(k, int(loads[k])) for k in past if loads[k] != 1] != [(441, 0)]:
        raise ValueError("additional source")
    # Exact expectation on this finite acyclic past. For one vacancy,
    # each independent fair split averages the two marginals.
    p = {k: Fraction(int(k == 441)) for k in past}
    trace = []
    for e in reversed(parents):
        a, b = map(int, pairs[e])
        p[a] = p[b] = (p[a] + p[b]) / 2
        trace.append([a, b, str(p[a])])
    assert sum(p.values()) == 1
    return visits, dict(
        inputs=sorted(past), upstream=trace, prior394=str(p[394]), hit=str(p[394] / 2)
    )


def snapshot(root, key, row):
    sample = o.load(root, key, row)
    info, tape, y, seal = read.delivered(sample, A)
    other, meters, signs, far = read.delivered(sample, 440)
    if info != other or seal["active_sha256"] != far["active_sha256"]:
        raise ValueError("different delivery")
    for k, v in meters.items():
        np.testing.assert_array_equal(v, tape[k])
    np.testing.assert_array_equal(y, signs)
    roots = np.array(s.law.audit(*sample)[: T + 3])
    table = o.contacts(info, tape)
    w = table[0]
    mesh = read.reader.layout(info)
    pairs = mesh.pair
    assert tuple(pairs[fork.EDGE]) == fork.PAIR
    after = w[T - 1, :, -1] // 3 % 3
    computed, probs = odds(
        pairs, np.array(info["ballots"]), after, tape["close"][T - 1]
    )
    np.testing.assert_array_equal(computed, tape["lab"][T])
    path = o.first(T - 1, A, 0, table)
    slots = s.memory.chart(info)[2][A]
    answer = dict(
        seals=[seal, far],
        probability=probs,
        meter=float(tape["close"][T - 1, fork.EDGE]),
        root54=roots[T, A].tobytes().hex(),
        root55=roots[T + 1, A].tobytes().hex(),
        root56=roots[T + 2, A].tobytes().hex(),
        origin_394_55=roots[T + 1, 394].tobytes().hex(),
        next_394=w[T, 394].tolist(),
        incoming55=[roots[T, i].tobytes().hex() for i in info["neighbors"][A]],
        incoming56=[roots[T + 1, i].tobytes().hex() for i in info["neighbors"][A]],
        next_397=dict(
            words=w[T + 1, A].tolist(),
            partners=tape["lab"][T + 1, A].tolist(),
            lo=tape["lo"][T + 1, slots].tolist(),
            hi=tape["hi"][T + 1, slots].tolist(),
            rates=tape["rate"][T + 1, info["faces"][A]].tolist(),
            close=tape["close"][T + 1, slots].tolist(),
            sign=int(y[T + 1, A]),
            flag=info["stop_flags"][T + 2],
        ),
        words=w[T, A].tolist(),
        partners=tape["lab"][T, A].tolist(),
        lab394=computed[394],
        lab441=computed[441],
        hand=int(y[T, A]),
        first_return=path[0] if path else None,
        contacts=path[1] if path else None,
    )
    local = dict(
        offers=tape["lo"][T, slots].tolist() + tape["hi"][T, slots].tolist(),
        rate=tape["rate"][T, info["faces"][A]].tolist(),
        close=tape["close"][T, slots].tolist(),
        words=answer["words"],
        partners=answer["partners"],
        hand=answer["hand"],
        flag=info["stop_flags"][T + 1],
    )
    answer["private55"] = local
    return (
        answer,
        local,
        roots,
        w[:T].copy(),
        {k: v[: T + 1].copy() for k, v in tape.items()},
        y[:T].copy(),
        pairs,
    )


def report(first, second):
    base = outcomes.manifest(first, "large.json")["cases"][large.KEY]
    altered = outcomes.manifest(second, "fork.json")
    if list(altered["cases"]) != list(fork.ARMS) or any(
        altered[k] != v for k, v in fork.pin().items()
    ):
        raise ValueError("wrong runs")
    orig, view, old, w, tape, y, pairs = snapshot(first, large.KEY, base)
    out = {"original": orig}
    for key, row in altered["cases"].items():
        ans, local, roots, x, sig, z, _ = snapshot(second, key, row)
        agree = np.testing.assert_array_equal
        agree(old[:T], roots[:T])
        agree(x, w)
        agree(y, z)
        changed = np.flatnonzero(np.any(old[T] != roots[T], axis=1)).tolist()
        if changed != list(fork.PAIR):
            raise ValueError("unexpected version change")
        for k in ("lab", "lo", "hi", "rate"):
            agree(tape[k][:T], sig[k][:T])
        agree(tape["close"][: T - 1], sig["close"][: T - 1])
        predicted = tape["close"][T - 1].copy()
        before, after = row["standard_errors"]
        predicted[fork.EDGE] += (after - before) * np.sqrt(3)
        np.testing.assert_allclose(predicted, sig["close"][T - 1], rtol=0, atol=1e-12)
        agree(tape["rate"][T], sig["rate"][T])
        if row["swaps"] != fork.ARMS[key][1]:
            raise ValueError("different intervention")
        for k, h in (("lo", "hi"), ("hi", "lo")):
            v = tape[k][T].copy()
            for label, i, j in row["swaps"]:
                assert label == T + 1
                e = pairs.tolist().index([min(i, j), max(i, j)])
                v[e] = tape[h][T, e]
            agree(v, sig[k][T])
        ans.update(
            changed_at_54=changed,
            equal_fresh_at_397={k: v == view[k] for k, v in local.items()},
            changed_imports=[
                i for i in orig["partners"] if np.any(roots[T, i] != old[T, i])
            ],
        )
        out[key.split("-")[-1]] = ans
    return out


if __name__ == "__main__":
    print(json.dumps(report(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
