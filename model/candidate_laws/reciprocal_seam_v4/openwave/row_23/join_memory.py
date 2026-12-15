"""Two encounters on the Level 4 transfer arms, with a pole read from delays."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import join_vertex as j

OUT = Path(__file__).with_suffix(".json")
SCALE = j.SCALE
X = np.exp(1j * np.arange(8) * np.pi / 4)
DELAYS = (0, 1, 2, 3, 4, 7)
HOLD = (np.pi / 4, np.pi / 2)


def sector(f):
    """The omitted eleven labels and all cuts outside this window stay fixed."""
    word, flux = j.m.preparation(f, -3 - f)
    labels = dict(zip(j.m.PATH[5:10], word[0][5:10], strict=True))
    return j.gap.Sector(j.m.EDGES[5:9], labels, flux[0][5:9])


def pulse(s, edge=None, subtract=0.0):
    """Keep electric costs even during the parked count."""
    h = s._generator([] if edge is None else [edge])
    if subtract:
        # Counterfactual during motion only, when both changes crossed 1949–1951.
        both = np.array(s.fluxes)[:, 1] == s.fluxes[0][1] + 6
        h -= np.diag(subtract * both)
    return expm(-1j * (h - s.electric[0] * np.eye(len(h))))


def route(s, r):
    """Supplied reversible routing of the two changes including their writes."""
    ix = np.arange(len(s.words))
    for edge in ([1] if r == 1 else [1, 0, 1]) + [3]:
        ix = s.swaps[edge, ix]
    return np.eye(len(ix))[ix]


def panel(f, double, *, subtract=0.0, marked=False):
    s = sector(f)
    join = pulse(s, 2)
    active = join if double else np.eye(len(join))
    sweep = pulse(s, 0, subtract) @ pulse(s, 1, subtract)
    routes = [route(s, r) for r in ((2, 1) if double else (1, 2))]
    hit = np.array(s.words)[:, s.owners.index(1950)] == 5
    tag = np.where(hit, X[:, None], 1)
    src = tag * (join @ s.launch())
    arm = np.stack([src @ u.T for u in routes], axis=-1)
    mid = active @ arm
    if double:
        mid *= tag[:, :, None]
    row = join[s.swaps[2, 0]]

    def rates(u, terminal=1):
        end = active @ u @ mid
        gate = tag * np.where(hit, terminal, 1)

        def success(keep):
            out = np.stack([(row * gate * keep) @ w for w in routes], axis=1)
            return abs(out @ end) ** 2

        p = success(hit) + success(~hit) if marked else success(1)
        return np.rint(SCALE * p.transpose(1, 2, 0)).astype(np.int64).tolist()

    def delay(n, w=0):
        return rates(np.linalg.matrix_power(sweep, n), np.exp(1j * n * w))

    data = dict(
        field=f,
        delays=[delay(n) for n in DELAYS],
        pitched=[delay(7, w) for w in HOLD],
    )
    if double:
        data["park"] = rates(pulse(s))[1][1]
    return data


def report():
    src = json.loads(j.v.GAPS.read_bytes())
    assert tuple(src["holders"]) == j.m.PATH
    assert all(t["bridge"] == -3 - t["field"] for t in src["panels"])
    return dict(
        release=src["release"],
        manifest_sha256=src["manifest_sha256"],
        preparation_sha256=sha256(j.v.GAPS.read_bytes()).hexdigest(),
        scale=SCALE,
        stops=list(DELAYS),
        pitch_pi=[0.25, 0.5],
        active=[panel(t["field"], True) for t in src["panels"]],
        pilot=[panel(t["field"], False) for t in src["panels"]],
    )


def read(data):
    """Use only the rates. The parked count fixes the common price phase."""
    order = 3 if "park" in data else 2

    def harmonic(a):
        return np.array(a) @ (X.conj() ** order) / (SCALE * len(X))

    h = harmonic(data["delays"])
    gain = np.diag(h[0])[:, None]
    rho = harmonic(data["park"]) / gain[1, 0] if order == 3 else 1
    rho /= abs(rho)
    returns = h / gain / rho ** (2 * np.array(DELAYS)[:, None, None])
    pitched = harmonic(data["pitched"]) / gain / rho**14
    return returns, pitched, rho


def memory(r):
    one, two, three = r[1:4]
    second = two - one @ one
    third = three - one @ two - second @ one
    pole = third[0, 0] / second[0, 0]
    return one, second, pole


def predict(r, n):
    one, second, pole = memory(r)
    out = [np.eye(2)]
    for i in range(1, n + 1):
        cur = one @ out[-1]
        for k in range(2, i + 1):
            cur += pole ** (k - 2) * second @ out[i - k]
        out.append(cur)
    return out[-1]


def response(r, omega):
    one, second, pole = memory(r)
    z = np.exp(1j * omega)
    return one + z * second / (1 - z * pole)


def contrast(r, pilot, omega):
    def ratio(w):
        return np.linalg.det(response(pilot, w)) / np.linalg.det(response(r, w))

    return np.angle(ratio(omega) / ratio(0))


if __name__ == "__main__":
    receipt = report()
    OUT.write_text(json.dumps(receipt, separators=(",", ":")) + "\n")
    pilots = {row["field"]: read(row)[0] for row in receipt["pilot"]}
    for row in receipt["active"]:
        f = row["field"]
        r = read(row)[0]
        print(f, *[contrast(r, pilots[-3 - f], w) for w in HOLD])
