"""Bound the price of the actual receiver needed for a hidden weak split."""

from pathlib import Path
from hashlib import sha256
from collections import defaultdict
import json
import sys
import numpy as np

from ....electric import swap_term, CHARGE_THIRDS as Q
from ..stock_price import study as prev
from ..partner_reference.study import rnd

from ...check_readings import check

TOL = 2e-10


HERE = Path(__file__).resolve().parent
SITES = (34, 35, 73, 53)
EDGES = ((34, 35), (34, 73), (53, 73))
PASS = ((34, 73), (73, 53), (34, 73))
Z = 0.18


def archive(mounted):
    t, m, D, _, digest = prev.prior.chart(mounted)
    r = prev.prior.src.prior.loc.src.native.RUNS
    runs = json.loads((r / "manifest.json").read_bytes())["runs"]
    run = next(x for x in runs if x["archive_sha256"] == digest)
    with np.load(r / run["archive"], allow_pickle=False) as f:
        row = f["primary_rows"][34]
        assert list(row[[22, 23, 24, 25, 26, 29, 47]]) == [1, 1, 38, 3, 0, 75, 1]
        assert f["neighbors"][34, row[23]] == 35
        assert f["neighbors"][35, 1] == 34
    return digest, D[list(SITES)][:, [t.seams.index(e) for e in EDGES]], ledger(t, m, D)


def ledger(t, m, D):
    seam = t.seams.index(EDGES[0])
    rows = []
    for k, key in enumerate(("LL", "LU", "UL", "UU")):
        cols, low = prev.mobile.cfg(prev.mobile.FINISH, k)
        q = np.zeros(80, object)
        q[list(cols)] = 1
        q[list(low)] = -3
        assert 35 not in (*cols, *low) and (34 in low) == (key[0] == "L")
        i = int(34 in low)
        original = ((4 + i, 0, 1, 5 - i), (0, 0, 0))
        e = prev.prior.gradient(D, m, q)
        d = turn(original, 1 - i)[1][0]
        assert d == 3 * (2 * i - 1)
        after = e.copy()
        after[seam] += d
        bill = (after @ after - e @ e) / 18
        assert bill == (2 * d * e[seam] + d * d) / 18
        q[34] += d
        assert (D @ after - q == np.eye(80, dtype=int)[35] * (-d)).all()
        rows.append(
            dict(word=key, voltage=rnd(e[seam]), write=d, work=rnd(bill), missing=-d)
        )
    return rows


def settings():
    charts, pulses = prev.audit.operator_state_tables()
    c = charts[38]
    raw = pulses @ c

    def rates(x):
        q = abs(x[:, 3, 4]) ** 2
        assert np.max(abs(q - abs(x[:, 4, 3]) ** 2)) < 1e-12
        return q

    a, b = rates(raw), rates(c.conj().T @ raw)
    ids = [int(i) for i in range(1, 25) if a[i] > 0.5]
    assert ids == [10, 15] and a[0] < 0.5 and b.max() < 0.5
    return raw[10, 3:, 3:], dict(
        chart=38,
        issued=75,
        single_wins=ids,
        corrected_max=rnd(b.max()),
        raw_wins=int(sum(a > 0.5)),
        trials=[[i, rnd(a[i]), rnd(b[i])] for i in (0, 75, 10, 15, 64)],
    )


def swap(state, path):
    word, h = state
    word = list(word)
    h = list(h)
    for u, v in path:
        a, b = SITES.index(u), SITES.index(v)
        gate = swap_term(word[a], word[b])
        word[a], word[b] = gate.left, gate.right
        h[EDGES.index(tuple(sorted((u, v))))] += gate.flux * (1 if u < v else -1)
    return tuple(word), tuple(h)


def turn(state, out):
    # Stage the single at 35. The pulse acts between the two exchanges.
    before, flux = swap(state, [EDGES[0]])
    assert before[0] == 0 and before[1] in (4, 5)
    after = list(before)
    after[1] = 4 + out
    return swap((tuple(after), flux), [EDGES[0]])


def pair(D, W, i, colour=1, mode="shared", mask=0):
    j = 1 - i
    original = ((4 + i, 0, colour, 4 + j), (0, 0, 0))
    output = defaultdict(complex)
    for k in range(2):
        first = turn(original, k)
        shift = k - i
        q0 = np.array([Q[x] for x in original[0]])
        dq = np.array([Q[x] for x in first[0]]) - q0
        assert (D @ first[1] - dq == [0, 3 * shift, 0, 0]).all()
        for m in range(2):
            last = swap(turn(swap(first, PASS), m), PASS)
            dq = np.array([Q[x] for x in last[0]]) - q0
            net = shift + m - j
            assert (D @ last[1] - dq == [0, 3 * net, 0, 0]).all()
            assert last[0] == (4 + k, 0, colour, 4 + m) and abs(net) <= 1
            if k != m:
                assert last == (original if k == i else swap(original, PASS))
            # Ignore a fresh hidden charge record only after the signed comparison.
            tag = (
                (shift, m - j)
                if mode == "fresh"
                else (net,)
                if mode == "shared"
                else ()
            )
            output[last, tag] += W[k, i] * W[m, j] * np.exp(1j * mask * k)
    assert abs(sum(abs(v) ** 2 for v in output.values()) - 1) < 1e-12
    p = s = 0
    for (last, tag), v in output.items():
        if last[0][0] == last[0][-1]:
            continue
        p += abs(v) ** 2
        s += (np.conj(v) * output.get((swap(last, PASS), tag), 0)).real
    return np.array([(p + s) / 2, (p - s) / 2, 1 - p])


def bank(U, z):
    # The initial charge-zero bank has price one. Visit every level occupied.
    lifted = np.eye(6, dtype=complex)
    for h in (0, 1):
        group = [h, h + 4]
        lifted[np.ix_(group, group)] = U
    charge = np.array([b - i for i in range(2) for b in (-1, 0, 1)])
    bill = 2 + z * charge
    assert np.linalg.norm(lifted @ np.diag(bill) - np.diag(bill) @ lifted) < 1e-12
    assert np.linalg.norm(lifted.conj().T @ lifted - np.eye(6)) < 1e-12
    return [
        [rnd(x) for x in np.sum(abs(lifted[:, j].reshape(2, 3)) ** 2, axis=0)]
        for j in (1, 4)
    ]


def bound(t, gap):
    radius = 0.15
    miss = 0.05
    budget = 0.005
    tv = 0.04
    read = 0.01
    margin = 2 * (t - read - miss) - 1 - tv
    assert margin > 0
    return dict(
        radius=radius,
        miss=miss,
        budget=budget,
        tv=tv,
        read=read,
        margin=rnd(margin),
        split=rnd(radius + budget),
        remaining=rnd(gap - radius - budget),
        width_to_tie=rnd(2 * gap),
    )


def run(mounted=False):
    raw = (prev.HERE / "result.json").read_bytes()
    old = json.loads(raw)
    digest, D, ledger_rows = archive(mounted)
    assert (
        digest == old["archive_sha256"]
        and old["manifest_sha256"] == prev.prior.src.prior.loc.src.PINS[0]
    )
    gap = old["readings"][0]["restored_gap"]
    W, menu = settings()
    t = abs(W[1, 0]) ** 2
    checks = {}
    for name, mode, mask in (
        ("bare", "bare", 0),
        ("same", "shared", 0),
        ("replaced", "fresh", 0),
        ("inverted", "shared", np.pi),
    ):
        panel = [pair(D, W, i, c, mode, mask) for i in (0, 1) for c in (1, 2, 3)]
        assert np.max(abs(panel - panel[0])) < 1e-12
        checks[name] = [rnd(v) for v in panel[0]]
    assert checks["bare"] == checks["same"]
    assert (
        t > 0.6 and abs(checks["same"][1] - checks["same"][0] - 2 * t * (1 - t)) < 1e-10
    )
    return dict(
        release=old["release"],
        archive_sha256=digest,
        seed=old["seed"],
        manifest_sha256=old["manifest_sha256"],
        prior_sha256=sha256(raw).hexdigest(),
        sites=list(SITES),
        edges=[list(e) for e in EDGES],
        menu=menu,
        field=ledger_rows,
        capacity=bound(t, gap),
        alternative=dict(
            slope=Z, span=rnd(2 * Z), remaining=rnd(gap - Z), charge_rates=bank(W, Z)
        ),
        parity=checks,
    )


if __name__ == "__main__":
    path = HERE / "result.json"
    serial = json.dumps(run("--mounted" in sys.argv), indent=2) + "\n"
    if "--write" in sys.argv:
        path.write_text(serial)
    check(json.loads(serial), json.loads(path.read_bytes()), {}, floats=TOL)
    print("Replayed receiver and support bounds.")
