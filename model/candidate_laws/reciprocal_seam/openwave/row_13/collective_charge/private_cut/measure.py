"""Phase-labelled openings and a terminal cut, without work assumptions."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys
import networkx as nx
import numpy as np
from ....check_readings import check
from .. import measure as base

HERE = Path(__file__).parent
T = base.old.TIPS
CONTACTS = base.old.BIRTH
BITS = np.array(list(product(range(2), repeat=2)))
SINGLE = [0, 3, 4, 8, 9, 12, 18, 20]  # 24ths of a turn, beta = 7 alpha
SIGNS = np.array([[1, 1], [1, -1]])
EPS = 0.01


def masks(single):
    if single:
        m = np.array([[k, 7 * k % 24] for k in SINGLE])
        w = np.zeros((2, 8), complex)
        for h, sign in enumerate([1, -1]):
            idx = np.where((m[:, 0] - sign * m[:, 1]) % 24 == 0)[0]
            assert len(idx) == 5
            z = np.exp(2j * np.pi * m[idx, 0] / 24)
            for j, x in enumerate(z):
                w[h, idx[j]] = x * x / np.prod(x - np.delete(z, j))
    else:
        m = np.array(list(product([0, 8, 16], repeat=2)))
        w = np.exp(-2j * np.pi * SIGNS @ m.T / 24) / 9
    modes = np.array(list(product(range(-1, 2), repeat=2)))
    bank = np.exp(2j * np.pi * m @ modes.T / 24)
    assert np.max(abs(w @ bank - np.all(SIGNS[:, None] == modes, axis=2))) < 1e-12
    return m, w


def signs(y):
    a, b = y
    return np.array([(a + b).real, (a - b).imag, (a + b).imag, (b - a).real]) / 2


def recover(raw):
    a, b, c, d = raw.T
    return np.column_stack([a - d + 1j * (c + b), a + d + 1j * (c - b)])


def challenge(signal, single):
    m, w = masks(single)
    nominal = recover(np.array([signal["products"]]))[0]
    direct = np.exp(2j * np.pi * m @ SIGNS.T / 24) * nominal
    raw = np.array([signs(z) for z in direct])
    decoded = np.einsum("ij,ji->i", w, recover(raw))
    assert max(abs(decoded - nominal)) < 1e-12
    replay = np.tile(signal["products"], (len(m), 1))
    assert max(abs(np.einsum("ij,ji->i", w, recover(replay)))) < 1e-12
    return raw.tolist(), np.abs(decoded).tolist()


def boundary(g):
    cuts = []
    for a, b in BITS:
        sites = set(T)
        if a:
            sites.update(CONTACTS[0])
        if b:
            sites.update(CONTACTS[1])
        cut = sorted([i, j] for i in sites for j in g[i] if j not in sites)
        cuts.append(
            dict(
                pairs=[int(a), int(b)],
                target=int(6 - 3 * (a + b)),
                seams=len(cut),
                external=len({j for _, j in cut}),
            )
        )
    return cuts, cut


def settings(cases, single):
    m, w = masks(single)
    gain = abs(w).sum(axis=1)
    penalty = 2 * np.sqrt(2) * EPS * gain
    bound = np.array([c["fringe"] for c in cases]) - penalty
    return dict(
        masks=m.tolist(),
        gain=gain.tolist(),
        error=penalty.tolist(),
        settings=4 * len(m),
        individual=(bound**2).tolist(),
        bell=bound.tolist(),
    )


def verify_inputs(t, g, D, cut):
    q, stocks = base.old.strict(g, CONTACTS, T)
    pick = np.zeros(len(t.seams), int)
    for i, j in cut:
        pick[t.seams.index((min(i, j), max(i, j)))] = 1 if i < j else -1
    sites = T + base.old.WEAK
    assert np.array_equal(pick, D[sites].sum(axis=0))
    Q = base.old.src.Q
    assert {i for i, h in enumerate(Q) if h == 1} == {1, 2, 3} and max(Q) == 1

    def valid(x):
        return all({x[i], x[j]} == {4, 5} for i, j in CONTACTS)

    def value(x):
        return sum(Q[x[i]] for i in sites)

    for x in stocks.values():
        assert valid(x) and not value(x)
        move = base.old.p.exchange(x, [(46, 64)])
        assert valid(move) and value(move) == -1
        # Move both uppers to fixed exterior vacancies, without marking either bit.
        y = x.copy()
        for k, (i, j) in enumerate(CONTACTS):
            a = i if x[i] == 4 else j
            y[a], y[k] = y[k], y[a]
            assert (
                base.old.src.swap_term(y[i], y[j]).flux
                == base.old.src.swap_term(x[i], x[j]).flux
            )
        assert not valid(y) and not value(y)
        assert base.old.p.readings(y) == base.old.p.readings(x)
        # Extra balanced material stays invisible to this cut.
        z = x.copy()
        z[0] = 5
        z[42] = z[58] = z[61] = 1
        assert valid(z) and not value(z) and not sum(base.old.p.readings(z))
        assert len(base.assignments(g, sorted([42 if i == 41 else i for i in T]))) > 0
    return q


def run(mounted=False):
    raw = (base.HERE / "result.json").read_bytes()
    prev = json.loads(raw)
    src = base.old.p.old.source
    t, C, A, D, _, sha = src.chart(1, mounted)
    assert sha == prev["archive_sha256"] and prev["manifest_sha256"] == src.PINS[0]
    g = nx.Graph(t.seams)
    cuts, cut = boundary(g)
    D = D.toarray().astype(int)
    q = verify_inputs(t, g, D, cut)
    m = base.old.src.Meter(g)
    f = base.old.src.loc.Field(C.toarray(), A, t.seams, 1)
    idx = [t.seams.index(k) for k in CONTACTS]
    P = np.asarray((D[:, idx].T @ m.exact @ D[:, idx]) / m.den, float)
    E = np.asarray((D[:, idx].T @ m.exact @ q) / m.den, float)
    records = []
    for row in prev["signals"]:
        signal = base.readings(f, idx, P, E, row["count"])
        check(signal, row, {}, floats=1e-9)
        bank, moduli = challenge(signal, True)
        _, grid = challenge(signal, False)
        assert np.max(np.abs(np.subtract(moduli, grid))) < 1e-12
        data = dict(
            count=signal["count"], moduli=moduli, individual=[x * x for x in moduli]
        )
        if data["count"] == 131:
            data["raw"] = bank
        records.append(data)
    return dict(
        **{
            k: prev[k] for k in ("archive_sha256", "manifest_sha256", "release", "seed")
        },
        prior_sha256=sha256(raw).hexdigest(),
        source=prev["source"],
        contacts=prev["contacts"],
        tips=sorted(T),
        groups=prev["assignments"][0],
        cuts=cuts,
        boundary=cut,
        turns=24,
        epsilon=EPS,
        eight=settings(prev["cases"], True),
        nine=settings(prev["cases"], False),
        records=records,
        controls=dict(
            replay=[0, 0],
            moved=[46, 64],
            moved_sum=-1,
            uppers_to=[0, 1],
            extra=[0, 42, 58, 61],
            parity_retained=True,
        ),
    )


if __name__ == "__main__":
    file = HERE / "result.json"
    r = run("--mounted" in sys.argv)
    if "--write" in sys.argv:
        file.write_text(json.dumps(r, indent=2) + "\n")
    check(r, json.loads(file.read_bytes()), {}, floats=1e-9)
    print(r["eight"], r["nine"], r["records"][2])
