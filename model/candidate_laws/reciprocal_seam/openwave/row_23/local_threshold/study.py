"""Two local clocks, five charge echoes, and a threshold crossed in both orientations."""

from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
import json
import numpy as np

from ....electric import swap_term
from ..delayed_work import study as old

HERE = Path(__file__).parent
FILE = HERE / "result.json"
ECHO = HERE.parents[1] / "row_04/two_returns/result.json"
local = old.transfer.receiver.local
src = local.src
pp = old.pp
U = old.UNIT
PILOTS = ((11, 9, 6), (6, 9, 11), (6, 9, 37), (9, 37, 78), (9, 78, 37))


def field_clock(f, e):
    base, pair, shift = local.pulse_bank(f, e)

    def gram(t):
        a = abs(t)
        return (
            -16 * np.log(pair[a]) + 32 * np.log(base) + 2j * np.sign(t) * shift[a]
        ).round(13)

    lags = local.SLOTS[:, None] - local.SLOTS
    v, B = np.linalg.eigh(gram(lags))
    ok = v > 1e-6
    assert ok.sum() == 26 and v[ok].min() > 0.023
    W = B[:, ok] / np.sqrt(v[ok])
    z = np.linalg.eigvals(W.conj().T @ gram(lags + 1) @ W)
    assert max(abs(abs(z) - 1)) < 1e-10
    # Fix the precision of the separately read angles for long predictions.
    angles = np.sort(-np.angle(z))
    assert max(abs(angles + np.angle(f.phase))) < 1e-10
    return angles.round(10)


def echoes(t, D, f):
    signs = []
    for k, x, y in PILOTS:
        J = np.zeros(len(t.seams))
        J[t.seams.index(tuple(sorted((x, y))))] = np.sign(y - x) * swap_term(1, 4).flux
        q = -D @ D[k]
        if x == 78:
            q -= D @ J
        assert q[x] == 1 and q[y] == 0
        E = np.linalg.lstsq(D, q, rcond=None)[0]
        F = np.linalg.lstsq(D, q + D @ J, rcond=None)[0]
        z = np.exp(-1j * (F @ F - E @ E) / 108 + abs(f.write @ J) ** 2 @ (f.phase - 1))
        signs.append(pp([z.real, z.imag]))
    u, v = np.array(signs).T / U
    ticks = -np.angle(u + 1j * v)
    return signs, ticks[:3].sum() + (ticks[3] - ticks[4]) / 2


def phase_check(angles, V, b):
    p = V[:, 1:] / V[:, :1]
    C = (p[2] - p[3]) / 4
    L = -2 * C @ np.sin(angles)
    bad = -2 * C @ angles
    err = []
    for row in b["rows"]:
        n, s = row["age"], row["sign"]
        a, h = np.array(row["echo"]) / b["unit"]
        x, y = a + 1j * h
        forecast = np.exp(-1j * s * (n * L + 2 * C @ np.sin(n * angles)))
        err.extend(abs(y / x - forecast))
    assert max(err) < 2e-6
    assert round(np.pi / L) == b["half"] and round(2 * np.pi / L) == b["full"]
    assert round(np.pi / bad) != b["half"]
    assert abs(C).sum() < 0.019 and V[:, 0].min() > 0.93 and p.max() < 0.012
    return L, dict(
        slope=pp(L),
        half=round(np.pi / L),
        full=round(2 * np.pi / L),
        wrong_half=round(np.pi / bad),
        comparisons=len(err),
        max_error_bound=pp(2e-6),
    )


def channels(d):
    # Vacuum overlaps of translated input and output lines in different modes.
    p = abs(d) ** 2
    weights = np.exp(-p.sum(axis=-1))
    return np.einsum("shi,shj,sh->sij", p, p, weights) / 4


def run(mounted=False):
    t, c, A, D, _, archive = src.chart(1, mounted)
    m, b = [json.loads(path.read_bytes()) for path in (old.FILE, ECHO)]
    for item in (m, b):
        assert (
            item["manifest_sha256"] == src.PINS[0] and item["archive_sha256"] == archive
        )
    assert all(m[key] == b[key] for key in ("release", "receiver", "contacts"))
    f = local.Field(c.toarray(), A, t.seams, 1)
    angles = field_clock(f, t.seams.index(tuple(m["receiver"])))
    w = np.sin(angles)
    assert max(abs(6 * w - np.array(m["work"]) / U)) < 1e-9
    signs, T = echoes(t, D.toarray(), f)
    assert abs(6 * T - float(Fraction(m["active"]))) < 1e-10
    V = np.array(m["empty"]) / U
    L, phase = phase_check(angles, V, b)
    gap = w[:, None] - w
    pairs = np.tril_indices(26, -1)
    margin = min(abs(gap[pairs] - T))
    above = gap[pairs] > T
    wrong = (angles[:, None] - angles)[pairs] > T
    assert margin > 0.00072 and L / 2 < 0.000076
    # Isolation of the terminal work window on any movement word.
    assert 3 * w[0] > w[-1] + 0.1 and min(np.diff(w)) > 0.001
    assert np.min(abs(gap[:, :, None] - w)) > 0.00054
    forecast = []
    for i in (2, 3):
        z = V[[0, 1, i]]
        forecast.append(z[:, 1:].T @ (z[:, 1:] / z[:, :1]) / 4)
    d = (
        3
        * f.write[:, [t.seams.index(tuple(x)) for x in m["contacts"]]].T
        * f.phase ** m["age"]
    )
    actual = channels(old.words(*d))
    pick = (slice(None), *pairs)
    assert np.max(abs(actual - np.asarray(forecast))[pick]) < 1e-14
    rows = []
    for i in (20, 21):
        j = 15
        rate = actual[:, i, j]
        control = rate * (0.5 if gap[i, j] > T else 1)
        split = (w[j + 1] - w[j]) / (w[j + 1] - w[j - 1])
        assert abs(split * w[j - 1] + (1 - split) * w[j + 1] - w[j]) < 1e-12
        rows.append(
            dict(
                source=i + 1,
                out=j + 1,
                drop=pp(gap[i, j]),
                beat=pp(angles[i] - angles[j]),
                predicted=pp(np.array(forecast)[:, i, j]),
                observed=pp(rate),
                routed=pp(control),
            )
        )
    return dict(
        release=src.native.RELEASE,
        manifest_sha256=src.PINS[0],
        archive_sha256=archive,
        prior_sha256=src.digest(old.FILE),
        echo_sha256=src.digest(ECHO),
        seed=m["seed"],
        unit=U,
        age=m["age"],
        contacts=m["contacts"],
        receiver=m["receiver"],
        pilots=[list(p) for p in PILOTS],
        contrasts=signs,
        threshold=pp(T),
        angles=pp(angles),
        phase=phase,
        windows=len(above),
        above=int(above.sum()),
        misplaced=int(sum(wrong != above)),
        margin=pp(margin),
        split=pp(split),
        rows=rows,
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--mounted", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    out = run(args.mounted)
    if args.write:
        FILE.write_text(json.dumps(out, indent=2) + "\n")
    assert out == json.loads(FILE.read_bytes())
    print(out["phase"], out["rows"])
