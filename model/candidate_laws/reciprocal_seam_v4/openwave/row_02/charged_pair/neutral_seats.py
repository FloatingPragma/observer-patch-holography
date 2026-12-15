"""What can stay invisible in the charge history of the weighed line?"""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import send_line

m = send_line.m
STOPS = 64
DIM = 51
SCALE = 10**7
WORDS = [(i, u) for i in range(8)
         for u in combinations([j for j in range(8) if i != j], 3)]
INDEX = {x: j for j, x in enumerate(WORDS)}


def counts(u):
    return tuple(sum(i//2 == j for i in u) for j in range(4))


LABELS = sorted({counts(u) for i, u in WORDS if i == 0})


def carriers():
    """Columns at either sharp start, symmetric in each pair of neutral seats."""
    x = np.zeros((2, len(WORDS), len(LABELS)))
    for r, (i, u) in enumerate(WORDS):
        if i < 2:
            x[i, r, LABELS.index(counts(u))] = 1
    return x/np.linalg.norm(x, axis=1, keepdims=True)


def launch(row):
    """The measured calendar and its finite age mixture from the sharp start."""
    f = row["field"]
    _, layer = m.flight(f, -3-f, [list(range(0, 15, 2))])
    a = layer(0, 1)[1:3, 1:3]
    idle = layer(0, 0)[1:3, 1:3]
    unit = send_line.controller(a, idle, row["waits"])
    v = unit[:, row["lower_start"]]
    return send_line.age(a, np.outer(v, v.conj()))


def turn(f, j, neutral, index=INDEX):
    """Two-order orbits in word order. Upper addresses beyond the arm stay parked."""
    _, fields = m.preparation(f, -3-f)
    columns = []
    for i, u in index:
        def label(k):
            return 5 if i == k else 4 if k in u else 0

        def flip(k):
            return 2*j+1-k if j <= k <= j+1 else k

        e = fields[1+i][8+j]
        t = m.swap_term(label(j), label(j+1), e)
        dest = index[(flip(i), tuple(sorted(map(flip, u))))]
        assert t.flux == fields[1+flip(i)][8+j]
        rate = m.RATE if neutral or i != flip(i) else 0.
        d = (t.flux**2-e**2)/(2*m.PHASE_DENOMINATOR)
        w = np.hypot(rate, d)
        s = 1 if not w else np.sin(w)/w
        z = np.exp(-1j*(rate+d))
        columns.append((dest, z*(np.cos(w)+1j*d*s), z*1j*rate*s))
    dest, stay, hop = zip(*columns, strict=True)
    return list(dest), np.array(stay)[:, None], np.array(hop)[:, None]


def effects(row, neutral=True):
    """Propagate the two sharp columns for each input, tracing out every upper."""
    f = row["field"]
    rho = launch(row)
    v = np.hstack(carriers()).astype(complex)
    layers = [[turn(f, j, neutral) for j in range(p, 7, 2)] for p in (0, 1)]
    fields = m.preparation(f, -3-f)[1]
    prices = np.array([sum(e*e for e in fields[1+i]) for i, _ in WORDS])
    wait = np.exp(-1j*prices[:, None]/m.PHASE_DENOMINATOR)
    result = []
    for _ in range(STOPS):
        for layer in layers:
            # Prepay all links. The hopping column uses its own incoming phase.
            v *= wait
            for dest, stay, hop in layer:
                v = stay*v+(hop*v)[dest]
        hit = v[:35].reshape(35, 2, len(LABELS))
        result.append(np.einsum("aji,akl,kj->il", hit.conj(), hit, rho))
    return np.array(result)


def frequencies(e):
    """Sharp inputs followed by equal pairs with relative phase 1 and i."""
    p = e.diagonal(axis1=1, axis2=2).real
    i, j = np.triu_indices(len(LABELS), 1)
    mean = (p[:, i]+p[:, j])/2
    rates = np.column_stack((p, mean+e[:, i, j].real, mean-e[:, i, j].imag))
    return np.rint(SCALE*rates).astype(np.int64)


def certify(bank):
    """Recover the effects from charge probabilities alone and check a rank witness."""
    n = len(LABELS)
    if bank.shape != (STOPS, n*n) or np.any((bank < 0) | (bank > SCALE)):
        raise ValueError("Invalid charge records")
    p, x, y = np.split(bank/SCALE, [n, n*(n+1)//2], axis=1)
    i, j = np.triu_indices(n, 1)
    mean = (p[:, i]+p[:, j])/2
    # Real isometry from Hermitian matrices in Frobenius norm.
    table = np.column_stack((p, np.sqrt(2)*(x-mean), np.sqrt(2)*(mean-y)))
    u, s, vt = np.linalg.svd(table, full_matrices=False)
    left, right = u[:, :DIM], vt[:DIM].T
    if max(np.linalg.norm(z.T @ z-np.eye(DIM)) for z in (left, right)) > 1e-10:
        raise ValueError("Lost orthogonality")
    if np.linalg.norm(table @ right-left*s[:DIM]) > 1e-10 or s[DIM-1] < .0141:
        raise ValueError("Incomplete separation")
    return round(float(s[DIM-1]), 8)


def read(mounted=False):
    data = Path(send_line.__file__).with_suffix(".json").read_bytes().replace(b"\r\n", b"\n")
    receipt = json.loads(data)
    assert receipt["manifest_sha256"] == m.step.PIN
    assert receipt["archive_sha256"] == m.step.DIGEST
    layers = m.visits(m.waves.wiring(mounted))
    assert [sorted(i for i in layer if i > 7) for layer in layers] == [
        [8, 10, 12, 14], [9, 11, 13]]
    panels = []
    for row in receipt["panels"]:
        bank = frequencies(effects(row))
        control = frequencies(effects(row, neutral=False))
        assert np.max(np.ptp(control, axis=1)) <= 1
        panels.append(dict(field=row["field"], singular=certify(bank),
                           rate_sha256=sha256(bank.astype("<i8").tobytes()).hexdigest(),
                           first_setting=bank[:, 0].tolist(),
                           parked_neutrals=control[:, 0].tolist()))
    return dict(manifest_sha256=m.step.PIN, launch_sha256=sha256(data).hexdigest(),
                observer=m.PATH[8], stops=STOPS, scale=SCALE, labels=list(map(list, LABELS)),
                panels=panels, electron_rest_energy=None)


if __name__ == "__main__":
    m.cli(read, __file__)
