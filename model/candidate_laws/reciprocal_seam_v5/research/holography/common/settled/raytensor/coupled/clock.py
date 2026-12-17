"""Free H charge returns on TH,HY after an odd or even exchange source."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from math import pi, prod, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh, expm

from ...scatter import echo, path, radii
from .. import experiment, panel
from ..clockpath import probe
from ..matter import equal

HERE = Path(__file__).parent
N = 1 << 48
SEED = 202612171638
ERROR = sqrt(32 / (2 * N)) + 1e-12
PIN = "3e62533403fc0d9843b689e635e8bdf687ebff718eb36d11bddda8184a40d613"
D, B, A, C, X, Z, U, T = path.HOMES
H, Y, V, L = path.H, path.Y, path.V, path.p.L
RAIL = (D, B, A, C, U, T, H, Y)
CLOCK = ((T, H), (H, Y))
K = pi / 4
Sector = path.p.law.Sector


def close(x, y):
    np.testing.assert_allclose(x, y, atol=3e-11, rtol=0)


def clear(reg, colours):
    """All charged transfers are heralded before the clock starts."""
    links = reg["rank_field"]

    def entrance(a, b):
        if f"{a}-{b}" in links:
            return links[f"{a}-{b}"][1]
        return -links[f"{b}-{a}"][1]

    sites = {i: 4 * j[0] for i, j in reg["load_charge"].items()}
    sites[T], sites[U] = colours
    field = {}
    rows = []

    def swap(i, j):
        a, b = sites[i], sites[j]
        assert a != b
        sec = Sector([(i, j)], {i: a, j: b}, [field.get((i, j), entrance(i, j))])
        assert dict(zip(sec.owners, sec.words[1], strict=True)) == {i: b, j: a}
        sites[i], sites[j] = b, a
        steps = sec.evolve(2)
        value = field[i, j] = sec.fluxes[1][0]
        field[j, i] = -value
        rows.append([i, j, value, float(abs(steps[1]) ** 2)])

    for i, j in (
        *path.STOCK,
        (V, L),
        (H, V),
        *pairwise((H, T, U, C, X, Z)),
        *pairwise((Y, H, T, U, C, X)),
    ):
        swap(i, j)
    assert [sites[i] for i in RAIL] == [4] + [0] * 7
    assert (
        sites[X] == sites[Z] == 4 and sites[L] == colours[0] and sites[V] == colours[1]
    )
    flux = [field.get((i, j), entrance(i, j)) for i, j in pairwise(RAIL)]
    assert flux == [0, 0, 0, 0, -1, -2, 0]
    swap(V, H)
    assert sites[H] == colours[1] and rows[-1][2] == 1
    return rows, flux


def prepare():
    reg = path.p.registration()
    assert [reg["rank_field"][f"{i}-{j}"][0] for i, j in CLOCK] == [12, 31]
    log, flux = clear(reg, (1, 1))
    for pair in product((1, 2, 3), repeat=2):
        assert clear(reg, pair) == (log, flux)
    sec = Sector(tuple(pairwise(RAIL)), {i: 4 * int(i == D) for i in RAIL}, flux)
    indices = [
        next(j for j, w in enumerate(sec.words) if w[sec.owners.index(i)] == 4)
        for i in RAIL
    ]

    def gen(j):
        return sec._generator([j])[np.ix_(indices, indices)]

    gates = [expm(-1j * gen(j)) for j in range(7)]

    def apply(x, seq):
        for j in seq:
            x = gates[j] @ x
        return x

    d = np.eye(8)[:, 0]
    x = np.column_stack([d, apply(d, (0, 0))])
    for seq in ((0, 1), (0, 0, 1, 1, 1, 0, 0)):
        x = apply(x, seq)
        x[2:] = 0
    close(x.conj().T @ x, 0.5 * np.eye(2))
    x = x * sqrt(2)
    price = x.conj().T @ (gen(0) - 5 / 108 * np.eye(8)) @ x
    close(price, np.diag([0, 2 * K]))
    word, _yes, no = path.sky.analysis(0, "X")
    response = apply(x, word)
    close(np.sum(abs(response[no]) ** 2, axis=0), [0, 1])
    # Mode B moves out first, then D. Both follow fixed permutations.
    guide = [j for a, b in ((1, 7), (0, 5)) for i in range(a, b) for j in (i, i)]
    arrival = apply(x, [0, *guide])
    for col, parity in enumerate((1, -1)):
        goal = (np.eye(8)[:, 5] + parity * np.eye(8)[:, 7]) / sqrt(2)
        close(abs(goal @ arrival[:, col]), 1)
        close(abs(goal @ apply(x[:, col], guide)), 1)
    return {
        "transfers": log,
        "rail_flux": flux,
        "route": guide,
        "success": prod(r[3] for r in log) / 2,
        "selected_price": np.diag(price).real.tolist(),
    }


def model(colour=1):
    sec = Sector(CLOCK, {T: 4, H: colour, Y: 0}, [-2, 0])
    assert sec.layers == ((0,), (1,)) and sec.owners == (T, H, Y)
    select = np.array([w[1] == colour for w in sec.words])
    frames = []
    for parity in (1, -1):
        m = np.zeros((6, 3))
        for i, w in enumerate(sec.words):
            m[i, w.index(colour)] = (1 if w.index(4) < w.index(0) else parity) / sqrt(2)
        frames.append(m)
    close(np.hstack(frames).T @ np.hstack(frames), np.eye(6))
    return sec, frames, select


def reduce(edge, parity, field=1):
    g = field * np.diag([1.0, 4.0, 5.0]) / 108
    g[edge : edge + 2, edge : edge + 2] += K * np.array([[1, -1], [-1, 1]])
    g[2 * (1 - edge), 2 * (1 - edge)] += K * (1 - parity)
    return g


def cycle(parity, field=1):
    return expm(-1j * reduce(1, parity, field)) @ expm(-1j * reduce(0, parity, field))


def native():
    sec, frames, select = model()
    for j in range(2):
        for par, m in zip((1, -1), frames, strict=True):
            close(sec._generator([j]) @ m, m @ reduce(j, par))
    x = np.stack([m[:, 1] for m in frames], axis=1).astype(complex)
    p = []
    for n in range(129):
        # H alone asks whether it carries a positive label.
        effect = x[select].conj().T @ x[select]
        close(effect, np.diag(np.diag(effect)))
        p.append(np.diag(effect).real)
        for j in range(2):
            x[:, j] = sec.evolve(2, x[:, j])
    z = np.diag([1, -1, 1])
    for field in (0, 1):
        close(cycle(-1, field), -z @ cycle(1, -field).conj() @ z)
    return np.asarray(p).T


def band(nhits):
    """Principal frequencies from six returns and a rank-three next-value forecast."""
    p = np.r_[1.0, np.array(nhits[:6]) / N]
    s = p[:6] - (p[[1, 0, 1, 2, 3, 4]] + p[1:]) / 2
    x = np.arange(3)
    i, j = x[:, None], x[None, :]
    b = (s[i + j] + s[abs(i - j)]) / 2
    u = (s[[1, 0, 1, 2, 3]] + s[1:]) / 2
    c = (u[i + j] + u[abs(i - j)]) / 2
    low = np.linalg.eigvalsh(b)[0] - 6 * ERROR
    assert low > 0
    roots = eigvalsh(c, b)[::-1]
    delta = 12 * ERROR / low
    assert abs(roots).max() + delta < 1
    arcs = np.stack([np.arccos(roots + delta), np.arccos(roots - delta)], axis=1)
    t = (s[3 + x] + s[3 - x]) / 2
    y = np.linalg.solve(b, t)
    norm = np.linalg.norm(y)
    a = 2 * sqrt(3) * ERROR
    err = 2 * a * norm + 6 * ERROR * norm**2 + (a + 6 * ERROR * norm) ** 2 / low
    next_p = 2 * p[6] - p[5] - 4 * t @ y + 2 * s[0]
    return {
        "angles": arcs.tolist(),
        "low": low,
        "forecast7": [next_p, 7 * ERROR + 4 * err],
        "held7": [nhits[6] / N, ERROR],
    }


def original_effect(n):
    """Unaltered 8-home source, clock charge initially at H. Exact 360-word calculation."""
    sec, indices = probe.apparatus()
    init = radii.register("centre")[0]
    t = abs(init[7]) ** 2
    close(t, [1 / 8, 1 / 8, 0])
    # The full release keeps both the field and the frozen source positions.
    live = np.zeros((len(sec.words), 3), complex)
    live[indices[::2]] = init
    relevant = set(indices[::2])
    while True:
        new = relevant.union(*(set(sec.swaps[j, list(relevant)]) for j in (7, 8)))
        if new == relevant:
            break
        relevant = new
    ix = sorted(relevant)
    is_h = np.array([sec.words[i][sec.owners.index(H)] == 1 for i in ix])

    def gate(j):
        return expm(-1j * sec._generator([j])[np.ix_(ix, ix)])

    out = np.linalg.matrix_power(gate(8) @ gate(7), n) @ live[ix]
    return out[is_h].conj().T @ out[is_h]


def coherent(rng, effect, signals):
    """Change coherence within active code. Include transport and exposure prices."""
    seq = radii.BALANCED["centre"]
    code = echo.basis(echo.COMPLEMENT)
    budget, out = echo.budget(echo.packed(seq) + [echo.LEFT, echo.RIGHT], code)
    close(abs(out), abs(radii.register("centre")[0]))
    sx = np.array([[0.0, 1.0], [1.0, 0.0]])
    sy = np.array([[0.0, -1j], [1j, 0.0]])
    close(budget[:2, :2], 19 * np.eye(2) + sx - sy)
    spin = code[:, :2]
    y = echo.strip(path.move(0, 1)) @ spin
    x = echo.strip(path.phase(1)) @ y

    even, odd = signals
    base = (even + odd) / 2
    controls = []
    for j, sgn in enumerate((1, -1)):
        r = spin.conj().T @ np.column_stack([x[:, j], y[:, j]])
        rho = r @ r.conj().T / 2
        close(rho, np.eye(2) / 2 + sgn * (sx + sy) / 4)
        close(np.trace(rho @ budget[:2, :2]), 19.0)
        measured = float(np.trace(rho @ effect[:2, :2]).real)
        marked = float(np.trace(np.diag(np.diag(rho)) @ effect[:2, :2]).real)
        close(measured, base + (even - odd) * (1 - sgn / 2) / 16)
        close(marked, base + (even - odd) / 16)
        controls.append(
            {
                "sign": sgn,
                "price_in_k": 19,
                "hits": rng.binomial(N, round(measured, 14)),
                "marked": rng.binomial(N, round(marked, 14)),
            }
        )
    return controls


def transfer(rng, n, signals, counts):
    source = (HERE.parent / "matter/equal.json").read_bytes()
    assert sha256(source).hexdigest() == PIN
    tables = json.loads(source)
    assert tables["n"] == equal.N
    actual = np.diag(original_effect(n)).real
    even, odd = signals
    close(actual, [(9 * even + 7 * odd) / 16] * 2 + [(even + odd) / 2])
    results = {}
    for case, j in (("sharp", 0), ("sharp", 10), ("independent", 0)):
        row = tables["banks"][case]["frames"][j]
        f = panel.settings()[j]
        passed, values = panel.observe(f, case == "independent")
        d = float(F(row["keep"]))
        assert abs(d * float(f.gain) - float(equal.D)) < 1e-15
        assert 0 < passed <= 1
        # Stationary reference score on fresh scoring copies. Local pilot 0.
        mu = d * d * (values @ values) / 54
        p = 0.5 + np.array([1.0, -1.0]) * mu / 4
        a, err = row["raw"]
        forecast = counts[1] / N - counts[0] / N
        result = {"prior_incidence": [a, err]}
        for mode, pr, scale in (
            ("parity", even + (odd - even) * p, 1),
            ("original", actual[2] + (actual[:2].mean() - actual[2]) * p, -1 / 16),
        ):
            expected = a * scale * forecast
            radius = abs(scale) * (err + 2 * ERROR * abs(a))
            draw = rng.binomial(N, np.round(pr, 14))
            result[mode] = {
                "forecast": [expected, radius],
                "counts": draw.tolist(),
                "held": [int(draw[0] - draw[1]) / N, 2 * ERROR],
            }
        results[f"{case}_{j}"] = result
    return results


def run():
    registration = probe.registration()
    setup = prepare()
    rates = native()
    n = 1 + int(np.argmax(abs(rates[0, 1:] - rates[1, 1:])))
    rng = np.random.default_rng(SEED)
    data = {}
    stops = [1, 2, 3, 4, 5, 6, 7, n]
    for name, row in zip(("even", "odd"), rates, strict=True):
        draws = rng.binomial(N, np.round(row[stops], 14)).tolist()
        data[name] = {"hits": draws, **band(draws)}
    counts = [data[k]["hits"][-1] for k in ("even", "odd")]
    estimates = transfer(rng, n, rates[:, n], counts)
    sec, frames, select = model()
    u = expm(-1j * sec._generator([1]))
    law = []
    for m in frames:
        disconnected = np.linalg.matrix_power(u, n) @ m[:, 1]
        law.append((abs(disconnected[select]) ** 2).sum())
    close(law[0], law[1])
    return {
        "registration": registration,
        "source_receipt": PIN,
        "preparation": setup,
        "seed": SEED,
        "trials": N,
        "error": ERROR,
        "stops": stops,
        "clock": data,
        "equal": estimates,
        "energy_control": coherent(
            np.random.default_rng(SEED + 1), original_effect(n), rates[:, n]
        ),
        "controls": {
            "closed_TH": rng.binomial(N, law).tolist(),
            "erased": rng.binomial(N, [rates[:, n].mean()] * 2).tolist(),
            "selector_failures": rng.negative_binomial(
                N, setup["success"], size=2
            ).tolist(),
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    output = run()
    target = HERE / "receipt.json"
    if args.write:
        target.write_text(json.dumps(output, indent=2) + "\n")
    else:
        experiment.replay(output, json.loads(target.read_text()))
    print(output["stops"], output["clock"], output["equal"])
