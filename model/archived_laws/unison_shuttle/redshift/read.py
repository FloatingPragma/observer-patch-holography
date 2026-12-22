"""A clock comparison at each owner on the fixed terminal detector profiles."""

from pathlib import Path
import json
from hashlib import sha256
import numpy as np
from scipy.spatial.distance import cdist
from scipy.special import logsumexp, rel_entr
from ..fringe import journal
from ..fringe.read import COEFF
from ..current.read import chart
from ...unison_loom import reader
from ...unison_spindle import law as spindle
from ...unison_weave.law import PLUS
from ...chime import ports, sphere
from ...unison import versions

HERE = Path(__file__).parent
DIMS = (1.0, 0.5)
THETA = np.pi / 6
RATIO = spindle.RATIO
LIMIT = np.log(2 / 0.01)
GRID = np.linspace(-0.10, 0.10, 1001)


def normalized(x):
    return x / np.linalg.norm(x, axis=1)[:, None]


def build(info, tape, counts):
    """Forecast the three interfering amplitudes without accessing any hand outcomes."""
    geo = chart(info["faces"])
    mesh = reader.layout(info)
    n = mesh.n
    face = np.array(info["faces"])
    homes = normalized(geo.xyz[face].sum(axis=1))
    source = np.vstack((normalized(geo.xyz[geo.edges].sum(axis=1)), geo.xyz))
    weights = (
        np.r_[
            counts["misses"][-1] @ COEFF,
            counts["dark"][-1] * 12.0 / np.bincount(face.ravel()),
        ]
        / journal.N
    )
    potential = np.column_stack(
        [(1 / cdist(homes, r * source)) @ weights for r in DIMS]
    )
    assert np.isfinite(potential).all()

    # Reconstruct only stationary hands. At a changed home the end-of-write
    # preparation is always PLUS, whatever sign or incoming hand was read.
    state = np.tile(PLUS, (n, 1))
    peer = np.full((n, n), -1)
    lo, hi = mesh.pair.T
    peer[lo, hi] = peer[hi, lo] = np.arange(len(lo))
    code = sphere._codes(info).reshape(n, -1, 3)
    z = (tape["lo"] - tape["hi"]) / np.sqrt(12.0)
    for words, partners, angles in zip(
        code.transpose(1, 0, 2), tape["lab"], z, strict=True
    ):
        ask = versions.changes(words)
        a = words // 27
        b = words // 9 % 3
        swap = ((a + b) % 2 == 1) & (a != words // 3 % 3)
        if (swap[~ask]).any():
            raise ValueError("unread exchange")
        idle = np.flatnonzero(~ask)
        state[ask] = PLUS
        v = state[idle] @ spindle.STEP.T
        for p in partners[idle].T:
            idx = peer[idle, p]
            if (idx < 0).any():
                raise ValueError("unpaired turn")
            turn = reader.pulses(
                ports.H[mesh.port[idx]], angles[idx] * np.where(idle < p, 1, -1)
            )
            v = (turn @ v[..., None])[..., 0]
        state[idle] = v
    # G has eigenvalues 0,1 on the triplet, and RATIO on the doublet.
    tangent = spindle.G[:3, :3]
    moving = state[:, :3] @ tangent[0]
    fixed = state[:, 0] - moving
    fast = state[:, 3] * np.where(np.arange(n) % 2, -1j, 1)
    return np.stack([fixed, moving, fast], 1) / np.sqrt(2), potential


def probability(coefficients, delay, rates):
    a, b, c = coefficients.T
    t = -1j * THETA * delay * rates
    return abs(a + b * np.exp(t) + c * np.exp(RATIO * t)) ** 2


def disclose(key, active):
    """Read one sign per owner. Verify its exact local disclosure."""
    base = journal.ORIGINAL / key
    log = json.loads((base / "home.json").read_bytes())
    T = log["passes"]
    with np.load(base / "versions.npz") as book:
        owners = np.arange(len(log["faces"]))
        seals = book["seal"]
        sign = book["hand"][seals - 1, owners]
        if (
            not (abs(sign) == 1).all()
            or sha256(book["active_root"].tobytes()).hexdigest() != active["native"]
        ):
            raise ValueError("invalid owner measurement")
        local = [dict(home=i, neighbors=row) for i, row in enumerate(log["neighbors"])]
        for i in owners:
            _, routes = journal.delivery.receive(log, local, int(i))
            assert active["receivers"][str(i)][0] == seals[i] == T + routes[-1][1] + 1
            versions.check_seal(
                routes,
                T,
                i,
                book["active_root"][i],
                active["native"],
                sign[i],
                book["local_root"][i],
            )
        return seals - T, sign


def panel():
    access = json.loads((journal.ROOT / "receipts.json").read_bytes())
    data = {}
    for key, info, tape, counts in journal.cases():
        a, u = build(info, tape, counts)
        data[key] = dict(
            coefficients=np.stack((a.real, a.imag), -1).tolist(), potential=u.tolist()
        )
    for key, row in data.items():
        delay, sign = disclose(key, access[key])
        row.update(delay=delay.tolist(), sign=sign.tolist())
    return data


def blocks(mask):
    runs = np.diff(np.r_[0, mask, 0].astype(int))
    return [
        [float(GRID[i]), float(GRID[j])]
        for i, j in zip(
            np.flatnonzero(runs == 1), np.flatnonzero(runs == -1), strict=True
        )
    ]


def evaluate(coef, delay, sign, z):
    # The two arms share a source of random bits. Their geometric mean
    # has expectation at most one by Cauchy-Schwarz.
    def score(p):
        return np.where(sign > 0, p, 1 - p)

    nominal = probability(coef, delay, 1)
    y0 = score(nominal)
    if min(y0) <= 0 or max(y0) >= 1:
        raise ValueError("degenerate reading")
    weighted = np.log(y0)

    def contrast(p):
        return np.sum(weighted - np.log(score(p)), axis=-1) / 2

    a, b, c = coef.T
    v = THETA * delay * z
    # Bound the absolute second derivative of either outcome probability.
    bound = (
        2 * v**2 * (abs(a * b) + RATIO**2 * abs(a * c) + (RATIO - 1) ** 2 * abs(b * c))
    )
    L = []
    bins = []
    for i in range(0, 1000, 100):
        edge = GRID[i : i + 100, None]
        L.extend(contrast(probability(coef, delay, 1 - edge * z)))
        # log p(x+t) <= log p(x)+[p'(x)t+B t^2/2]/p(x).
        radius = 0.00010000000001
        mid = (GRID[i : i + 100] + GRID[i + 1 : i + 101])[:, None] / 2
        angle = -1j * THETA * delay * (1 - mid * z)
        slow = b * np.exp(angle)
        fast = c * np.exp(RATIO * angle)
        amp = a + slow + fast
        p = abs(amp) ** 2
        dp = 2 * sign * np.real(amp.conj() * 1j * v * (slow + RATIO * fast))
        y = score(p)
        if y.min() <= 1e-13:
            raise ValueError("unresolved interval near zero")
        ub = abs((dp / y).sum(1)) * radius + (bound / y).sum(1) * radius**2 / 2
        bins.extend(contrast(p) - ub / 2 - 1e-7)
    L.append(float(contrast(probability(coef, delay, 1 - GRID[-1] * z))))
    special = {}
    for g in (-0.10, -0.05, -0.01, 0.01, 0.05, 0.10):
        p = probability(coef, delay, 1 - g * z)
        special[str(g)] = dict(
            observed=contrast(p),
            expected=np.sum(rel_entr(nominal, p) + rel_entr(1 - nominal, 1 - p)) / 2,
            expected_reverse=np.sum(rel_entr(p, nominal) + rel_entr(1 - p, 1 - nominal))
            / 2,
        )
    return dict(
        intervals=blocks(np.array(bins) <= LIMIT),
        points=L,
        bin_lower=bins,
        checks=special,
        rms=np.sqrt(np.mean(z * z)),
        stopped=contrast(probability(coef, delay, 0)),
    )


def run():
    data = panel()
    a = np.vstack([r["coefficients"] for r in data.values()])
    coef = a[:, :, 0] + 1j * a[:, :, 1]
    delay = np.concatenate([r["delay"] for r in data.values()])
    sign = np.concatenate([r["sign"] for r in data.values()])
    maps = np.array([r["potential"] for r in data.values()])
    maps -= maps.mean(1, keepdims=True)
    scale = np.max(abs(maps), axis=(0, 1))
    z = maps.reshape(-1, 2) / scale
    p = probability(coef, delay, 1)
    tests = {str(r): evaluate(coef, delay, sign, z[:, j]) for j, r in enumerate(DIMS)}
    values = np.hstack([np.delete(row["points"], 500) for row in tests.values()])
    rates = dict(
        n=len(sign),
        plus=int((sign > 0).sum()),
        expected=p.sum(),
        # An upper variance limit for arbitrary dependence across each pair.
        sd_upper=np.sqrt(2 * (p * (1 - p)).sum()),
        delay=sorted(set(delay.tolist())),
    )
    return dict(
        manifest=journal.MANIFEST,
        plan=journal.digest(HERE / "PLAN.md"),
        cases=data,
        nominal=rates,
        source_scale=scale.tolist(),
        correlation=np.corrcoef(z.T)[0, 1],
        threshold=LIMIT,
        grid=GRID.tolist(),
        profiles=tests,
        log_against_zero=logsumexp(-values) - np.log(len(values)),
    )


if __name__ == "__main__":
    data = run()
    (HERE / "results.json").write_text(
        json.dumps(data, indent=1, allow_nan=False) + "\n"
    )
    print(
        data["nominal"],
        data["source_scale"],
        data["correlation"],
        data["log_against_zero"],
    )
    for k, row in data["profiles"].items():
        print(k, row["intervals"], row["rms"], row["stopped"])
        for x, v in row["checks"].items():
            print(x, *(round(n, 3) for n in v.values()))
