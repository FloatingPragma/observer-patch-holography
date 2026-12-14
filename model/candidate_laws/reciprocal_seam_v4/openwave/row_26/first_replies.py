"""Recover five local conserved scores from two-contact first replies."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import source_transport as st
from ..consensus import volume_response as v

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
# Rows are left, right at ages 0 to 4. Columns run from 291 through 480.
COEFF = np.array(
    [
        [0, 4, 0, -2, 0],
        [0, 2, -2, -2, 2],
        [2, 3, -1, -1, 0],
        [0, 0, 2, 2, 0],
        [0, -2, 2, 2, 0],
        [0, -2, 2, 4, 0],
        [0, -4, 2, 2, 0],
        [0, 0, 0, 0, 0],
        [0, 0, 0, 0, 0],
        [0, 2, -2, -2, 0],
    ]
)
# Columns are the same five sites. Use all three paths, ages zero to two.
EARLY = np.array(
    [
        [0, 0, 2, 0, 0],
        [0, 2, 0, 0, 0],
        [0, 0, -2, -2, 2],
        [2, 1, 0, 0, 0],
        [0, 0, 2, 2, 0],
        [0, 0, 0, 0, 0],
        [0, 0, 0, 0, 0],
        [0, 0, 0, 0, 0],
        [0, 0, 1, 3, 0],
    ]
)
# All three two-hop paths. Left, middle, right at each age.
WEIGHTS = np.array([[8, 0, 0], [6, 6, 6], [0, 4, 9]])


def probes(rho, layers, ages=5):
    """Only the unmarked source advances between launch ages."""
    o = st.src.o
    gate = np.eye(9) - (1 + 1j) * o.patch.a.ODD
    direct = np.kron(gate, np.eye(3))
    after = np.kron(np.eye(3), gate)
    total = after @ direct
    rows = []
    for n in range(ages):
        row = []
        for j in range(3):
            # Put the sender at the left of a temporary triple. Replace it
            # after tracing it out. Retain the remote contact on the receiver.
            axis = j + (j + n) % 2
            link = 2 * j + 1 - axis
            remote = 2 * link - axis
            sample = rho
            if 0 <= remote < 4:
                u = np.kron(np.eye(3**remote), np.kron(gate, np.eye(3 ** (3 - remote))))
                sample = u @ rho @ u.conj().T
            pair = o.region(sample, link, 2)
            if axis > link:
                rev = np.arange(9).reshape(3, 3).T.ravel()
                pair = pair[np.ix_(rev, rev)]
            ans = np.zeros(2)
            for x in v.settings():
                effect = total.conj().T @ np.kron(np.eye(9), x) @ total
                for k, t in enumerate((v.MIXED, x)):
                    ans[k] += np.vdot(effect, np.kron(t, pair)).real / 12
            row.append(ans)
        rows.append(row)
        u = layers[n % 2]
        rho = u @ rho @ u.conj().T
    return np.array(rows)


def decode(table):
    p = 4 * (table[:, :, 1] - table[:, :, 0]) - 1 / 3
    q = p[:3].ravel() @ EARLY
    if len(table) == 5:
        assert abs(q - p[:, ::2].ravel() @ COEFF).max() < 1e-8
    pooled = np.sum(p[:3] * WEIGHTS) / 3
    return q, pooled


def price(rho):
    return st.snapshot(rho, 0, st.src.repeat_effect(False))[0]


def pack(values):
    return np.rint(UNIT * np.asarray(values)).astype(int).tolist()


def sign_basis():
    # Resolve the six even and three odd channels in a fixed common basis.
    bases = np.eye(9).reshape(3, 3, 9)
    syms = [bases[i, i] for i in range(3)]
    odds = []
    for i in range(3):
        for j in range(i + 1, 3):
            syms.append((bases[i, j] + bases[j, i]) / np.sqrt(2))
            odds.append((bases[i, j] - bases[j, i]) / np.sqrt(2))
    return np.array(syms + odds)


def conditional_record(rho, layers):
    basis = sign_basis()
    entropy = p = 0.0
    hist = []
    for n, weights in enumerate(st.WINDOW):
        links = [0, 2] if n % 2 == 0 else [3, 1]
        for link, w in zip(links, weights, strict=True):
            if not w:
                continue
            pair = st.src.o.region(rho, link, 2)
            v9 = (basis @ pair @ basis.T).diagonal().real
            assert v9.min() > -1.0e-12 and abs(v9.sum() - 1) < 1e-12
            hist.append(pack(v9))
            active = v9[v9 > 1e-14]
            entropy -= w * (active @ np.log(active)) / 13
            p += w * v9[-3:].sum() / 13
        u = layers[n % 2]
        rho = u @ rho @ u.conj().T
    return entropy, p, hist


def short_direct(rho, layers, link, sender):
    # The active contact touches both sites. Other gates can be traced out.
    if link % 2:
        rho = layers[0] @ rho @ layers[0].conj().T
    target = st.src.o.region(rho, link + 1 - sender, 1)
    gate = np.eye(9) - (1 + 1j) * st.src.o.patch.a.ODD
    rates = np.zeros(2)

    def join(u, w):
        return np.kron(u, w) if not sender else np.kron(w, u)

    for x in v.settings():
        effect = gate.conj().T @ join(np.eye(3), x) @ gate
        for j, t in enumerate((v.MIXED, x)):
            rates[j] += np.vdot(effect, join(t, target)).real / 12
    return rates


def journey(table, rho, layers):
    """Fresh trials for probes and repeats. Reserve visit five as an algebraic check."""
    q = []
    repeat = []
    meter = st.src.repeat_effect(False)
    for t in range(5):
        step = (-1) ** t
        local, total = decode(table[t : t + 5, ::step])
        local = local[::step]
        measured, _, _, rates = st.snapshot(rho, t % 2, meter)
        assert abs(local - measured).max() < 1e-11
        assert abs(total - local.sum()) < 1e-11
        q.append(local)
        repeat.append(rates)
        layer = layers[t % 2]
        rho = layer @ rho @ layer.conj().T
    # Cut flux follows from the change in score on its left.
    flux = -np.diff(np.cumsum(q, axis=1)[:, :-1], axis=0)
    # Predict from arrivals through count four and the earlier repeat rates.
    early = 4 * (table[:3, :, 1] - table[:3, :, 0]) - 1 / 3
    score = np.sum(early * WEIGHTS) / 3
    first = np.sum(st.WINDOW[:4] * (3 - 4 * np.array(repeat[:4])))
    predicted = (3 - (score - first) / 2) / 4
    assert abs(predicted - repeat[4][0]) < 1e-12
    return dict(
        local=pack(q),
        flux=pack(flux),
        repeat=pack(repeat),
        predicted_repeat=pack(predicted),
        later_probes=pack(table[5:]),
    )


def read():
    states, layers = st.src.inputs()
    rows = {}
    ref = states["reference"]
    h0, p0, _ = conditional_record(ref, layers)
    s = np.log((1 - p0) / (2 * p0))
    assert abs(s - st.src.o.patch.prepare()[0]) < 1.0e-11
    gain = s * (1 + 3 * p0) ** 2 / 24
    launches = st.arrivals()
    travel = {}
    for name, rho in {**states, **launches}.items():
        if name in launches:
            full = probes(rho, layers, ages=9)
            travel[name] = journey(full, rho, layers)
            table = full[:5]
        else:
            table = probes(rho, layers)
        q, pooled = decode(table)
        assert np.max(abs(table[:, :, 0] - 1 / 3)) < 1e-12
        assert np.max(abs(q - price(rho))) < 1e-11
        assert abs(q.sum() - pooled) < 1e-11
        c = 1.5 * (table[:, :, 1] - table[:, :, 0])
        h, p, hist = conditional_record(rho, layers)
        C = np.sum(c[:3] * WEIGHTS) / WEIGHTS.sum()
        assert abs(8 * C - 1 - 3 * p) < 1e-11
        residual = h - h0 + gain * (1 / C - 8 / (1 + 3 * p0))
        assert residual <= -(2 - 3 * s) * (p - p0) ** 2 + 1e-12
        direct = np.array(
            [[short_direct(rho, layers, j, a) for a in (0, 1)] for j in range(4)]
        )
        assert abs(direct - [1 / 3, 2 / 3]).max() < 1e-12
        rows[name] = dict(
            conditional=hist,
            entropy=pack(h),
            odd=pack(p),
            contrast=pack(C),
            balance=pack(residual),
            direct=pack(direct),
            blank_tag=pack(table),
            local=pack(q),
            total=pack(pooled),
            left_cycle=pack(c[0, 0] / c[1, 0]),
            right_cycle=pack(c[1, 2] / c[0, 2]),
        )
    return dict(
        chart=st.src.shared_relays.preparation(4),
        inputs={
            p.name: sha256(p.read_bytes()).hexdigest() for p in (st.src.OUT, st.OUT)
        },
        scale=UNIT,
        conversion=pack(gain),
        decoder=COEFF.tolist(),
        early=EARLY.tolist(),
        positive=WEIGHTS.tolist(),
        cases=rows,
        travel=travel,
        proper_area=None,
        proper_time=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
