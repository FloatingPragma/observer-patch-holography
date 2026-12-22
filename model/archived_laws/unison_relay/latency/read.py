"""A terminal contact reads its partner. Rebuild fields independently after receipt."""

from collections import Counter
import json
import numpy as np
from ...unison_loom import balance
from ...unison_reply import front, packet
from ..local_reply import journal
from . import runs

T = 5


def local(code, incoming):
    """One local contact. The second digit is the partner's entering load."""
    if not 0 <= code <= 80 or incoming not in (0, 2):
        raise ValueError("invalid word")
    return int(code // 9 % 3 == incoming)


def receive(arm, path):
    i, t, _ = arm
    a, b = path[-2:]
    j = list(t["lab"][1, b]).index(a)
    code = int(front._words(i)[1, b, j])
    return dict(
        home=b,
        peer=a,
        edge=runs.edge(a, b),
        slot=j + 1,
        code=code,
        gain=code // 3 % 3 - code // 27,
    )


def predict(c, launch):
    """Full turns, zero gains except at the second write. Use no meter data."""
    e = np.zeros(c.shape[0])
    z = np.zeros_like(e)
    values = []
    loops = []
    for k in range(T):
        v = z @ c
        loops.append(
            np.stack(
                (
                    3 * np.cos(v / 3),
                    3 * np.sin(v / 3),
                    2 * np.cos(v / 2),
                    -2 * np.sin(v / 2),
                ),
                axis=1,
            )
        )
        e = e - 0.48 * c @ (np.sin(v / 3) + np.sin(v / 2))
        if k == 1:
            e = e + launch
        z = z + e / 3
        values.append(e)
    return dict(rate=np.array(loops), close=np.array(values))


def onset(v):
    bins = []
    for eps in (1e-11, 1e-9, 1e-7):
        found = np.flatnonzero(abs(v) > eps)
        bins.append(int(found[0]) if found.size else None)
    if len(set(bins)) != 1:
        raise ValueError("threshold-sensitive onset")
    return bins[0]


def incident(path):
    return runs.edge(*path[-2:])


def change(x, y):
    """Single changed offer and no appointment change on the launch write."""
    i, t, _ = x
    j, u, _ = y
    if i["initial_loads"] != j["initial_loads"] or i["ballots"] != j["ballots"]:
        raise ValueError("preparation")
    np.testing.assert_array_equal(t["lab"][:2], u["lab"][:2])
    diff = np.stack([t[k][1] - u[k][1] for k in ("lo", "hi")])
    return sorted((int(e), int(runs.PAIRS[e][q])) for q, e in zip(*np.nonzero(diff)))


def gains(arm):
    i, t, _ = arm
    w = front._words(i)
    f = front._gains(front.field.layout(i), w[:T], t["lab"][:T])
    if len(w) < T or np.any(f[[0, 2, 3, 4]]):
        raise ValueError("hold failed")
    return f[1].astype(int)


def verify(arm, meta, base):
    i, t, h = arm
    if len(h) < T or i["stop_flags"][: T + 1] != [3] * (T + 1):
        raise ValueError("active stop leak")
    roots = list(journal.roots(i, t, h, T))
    if [[x.hex() for x in row] for row in roots[1:]] != meta["live"]:
        raise ValueError("late record")
    if meta["live"][0] != base["live"][0]:
        raise ValueError("early intervention")
    np.testing.assert_allclose(
        abs(t["lo"][0] - t["hi"][0]), 2 * np.pi * np.sqrt(12), rtol=0, atol=1e-11
    )
    return balance.loops(i, balance.design(i)[0]).astype(int)


def silent(c, gain):
    """Exact invariant subspace of the nonlinear recurrence on simultaneous sends."""
    B = np.zeros((12, 3), int)
    B[[0, 3, 9, 10], 0] = [-1, 1, 1, 1]
    B[[4, 11], 1] = 1
    B[[7, 8], 2] = [-1, 1]
    M = np.array([[4, 1, 1], [2, 6, 0], [2, 0, 6]])
    np.testing.assert_array_equal(c.T @ c @ B, B @ M)
    np.testing.assert_array_equal(c.T @ gain, B @ [2, 2, 0])
    np.testing.assert_array_equal(B[[1, 2, 5, 6]], np.zeros((4, 3)))
    if np.any((c @ B)[[5, 11]]) or np.any(gain[[5, 11]]):
        raise ValueError("nonzero feed")
    return dict(B=B.tolist(), M=M.tolist(), curl=(c.T @ gain).tolist())


def key(mode, bits, g, receivers):
    return mode + "-" + "".join(map(str, (*bits, g, *receivers)))


def report():
    meta = json.loads(runs.BOOK.read_bytes())["cases"]
    arms = dict(runs.load())
    table = {}
    score = Counter()
    error = {"close": 0.0, "rate": 0.0}
    for name, mode, bits, g, receivers in runs.cases():
        arm = arms[name]
        i, t, h = arm
        paths = runs.ROUTES[mode]
        ref = key(mode, (0, 0), 0, (1, 1))
        c = verify(arm, meta[name], meta[ref])
        f = gains(arm)
        estimate = predict(c, f)
        for label, p in estimate.items():
            delta = t[label][:T] - arms[ref][1][label][:T]
            base = predict(c, np.zeros(30))[label]
            error[label] = max(error[label], float(np.max(abs(delta - (p - base)))))
        readings = []
        for j, path in enumerate(paths):
            r = receive(arm, path)
            r["bit"] = local(r["code"], 2 * j)
            score["open" if g else "blocked"] += 1
            if r["bit"] != bits[j] * g:
                score["errors"] += 1
            other = list(bits)
            other[j] = 1 - other[j]
            alt = arms[key(mode, other, g, receivers)]
            if change(arm, alt) != [(runs.edge(*path[:2]), path[0])]:
                raise ValueError("sender locality")
            if mode == "radar":
                opp = list(receivers)
                opp[j] = 1 - opp[j]
                alt_receiver = arms[key(mode, bits, g, opp)]
                if change(arm, alt_receiver) != [(r["edge"], path[-1])]:
                    raise ValueError("receiver locality")
                if receive(alt_receiver, path)["code"] // 9 % 3 != r["code"] // 9 % 3:
                    raise ValueError("receiver altered arrival")
            # Subtract the arm with the same other bit and switches.
            e = (t["close"][1:T] - alt[1]["close"][1:T]) * (2 * bits[j] - 1)
            r["shift"] = e[:, r["edge"]].tolist()
            r["lag"] = onset(e[:, r["edge"]])
            r["near"] = onset(e[:, incident(paths[1 - j])])
            readings.append(r)
        table[name] = dict(writes=len(h), gain=f.tolist(), readings=readings)

    # Retrospective cancellation comparison. Both bits changed together.
    both, no = arms["two-11111"], arms["two-00111"]
    c = balance.loops(both[0], balance.design(both[0])[0]).astype(int)
    control = silent(c, gains(both))
    for label, ids in (("close", [5, 11]), ("rate", [1, 2, 5, 6])):
        x = both[1][label][:T, ids] - no[1][label][:T, ids]
        control[label] = float(abs(x).max())
    if max(error.values()) > 1e-11:
        raise ValueError("forecast")
    return dict(
        receipts=packet.digest(runs.BOOK),
        runs=len(arms),
        writes=sum(r["writes"] for r in table.values()),
        score=dict(score),
        error=error,
        joint=control,
        cases=table,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
