"""Six-word exchange test with a closed field reference, independent of echo ports."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
from subprocess import check_output

import numpy as np

HERE = Path(__file__).resolve().parent
identity = np.eye(3)
j = np.arange(3)
kets = np.exp(-2j * np.pi * np.outer(j, j) / 3) / np.sqrt(3)
Q = (3 * identity - np.ones((3, 3))) / 2
P = np.kron((np.eye(2) * 2 - np.ones((2, 2))) / 2, identity)
U = np.kron(np.eye(2), np.roll(identity, 1, axis=0))
base = (115 - 3 * np.sqrt(145)) / 72


def check(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-12)


def odd(angles):
    v = kets * np.exp(-1j * angles[:, None])
    probs = abs(v - np.roll(v, -1, axis=0)) ** 2 / 2
    check(probs.sum(axis=0), np.diag(v.conj().T @ Q @ v).real)
    check(probs.sum(axis=0), 1.5 - abs(v.sum(axis=0)) ** 2 / 2)
    return probs


def work(squares, angles):
    # Read work after the switch. On the input this is the pulled-back meter.
    z = np.diag(np.exp(-1j * angles))
    H = np.diag(squares / 36) + P + np.kron(np.eye(2), Q)
    M = z.conj().T @ H @ z
    check(np.linalg.eigvalsh(M), np.linalg.eigvalsh(H))
    avg = (M + U.T @ M @ U + U @ M @ U.T) / 3
    check(avg @ U, U @ avg)
    check(np.trace(avg), np.trace(H))
    W = odd(angles[:3])
    check(odd(angles[3:]), W)
    low, leak, gains = [], [], []
    for v in kets.T:
        L = np.kron(np.eye(2), v[:, None])
        block = L.conj().T @ M @ L
        check(avg @ L, L @ block)
        e, V = np.linalg.eigh(block)
        low.append(e[0])
        x = L @ V[:, 0]
        leak.append(float(np.linalg.norm(M @ x - e[0] * x) ** 2))
        # A common phase on the receiver applied after optimizing placement.
        y = x.copy()
        y[3:] *= np.exp(1j * np.pi / 3)
        gains.append((y.conj() @ M @ y).real - e[0])
    check(low, base + W.sum(axis=0))
    check(gains, np.repeat(gains[0], 3))
    assert min(leak) > 0
    u, v, w = sorted(low)
    return dict(
        odd_by_pair=W.tolist(),
        odd_sum=W.sum(axis=0).tolist(),
        constrained_minima=low,
        middle_fraction=(v - u) / (w - u),
        original_tag_return=abs((np.trace(z[:3, :3]) / 3)) ** 2,
        unconstrained_variance=leak,
        common_pi_over_three_gain=gains,
    )


def run(args):
    src = (args.echo_dir / "tours.json").read_bytes()
    d = json.loads(src)
    assert d["release"] == "20261203-electric-seams-v1"
    if args.manifest:
        assert sha256(args.manifest.read_bytes()).hexdigest() == d["manifest_sha256"]
    replay = json.loads(
        check_output(
            ["node", HERE / "hand.mjs", args.collider, args.echo_dir / "tours.json"]
        )
    )
    arm = replay["arms"]["charged"]
    E, a = np.array(arm["fields"]), np.array(arm["loop"])
    s = (E * E).sum(axis=1)
    assert s.tolist() == [32, 32, 50, 23, 41, 59]
    check(E @ a, [-9, 9, 27, 0, 18, 36])

    # c4. The echo cancels the magnetic factor. Compare its electric phases
    # also with a nonzero common background and a linear nuisance phase.
    def phase(x, linear=0):
        return (x * x).sum(axis=1) / 108 + (x * linear).sum(axis=1)

    g = phase(E + a) - phase(E)
    check(g, (2 * (E @ a) + a @ a) / 108)
    extra = E + np.array(d["checks"]["charged"][0]["changes"]["B"][0])
    b = np.arange(len(a)) / 19
    alt = phase(extra + a, b) - phase(extra, b)
    check(alt - alt[0], g - g[0])
    check(np.diff(g.reshape(2, 3), axis=1), 1 / 3)
    check(g[3:] - g[:3], 1 / 6)
    forward, reverse, off = [work(s, phase(E + t * a) - phase(E)) for t in [1, -1, 0]]
    check(
        reverse["constrained_minima"],
        np.array(forward["constrained_minima"])[[0, 2, 1]],
    )
    w = np.array(forward["odd_sum"])
    check(w, 1.5 - (1 + 2 * np.cos(1 / 3 + 2 * np.pi * j / 3)) ** 2 / 6)
    assert min(np.diff(np.sort(forward["odd_by_pair"][0]))) > 0.18
    assert 0.98457 < forward["middle_fraction"] < 0.98458
    assert off["middle_fraction"] > 0.99999
    # A single forward comparison precedes an unconditioned joint exchange.
    direct = {}
    for sign in [0, -1]:
        f = phase(E + sign * a)
        r = np.array([odd(x).sum(axis=0) for x in f.reshape(2, 3)])
        direct["blank" if not sign else "inverse_A"] = r.tolist()
    check(direct["blank"][0][1], direct["blank"][0][2])
    check(direct["blank"][1], np.array(direct["inverse_A"][1])[[0, 2, 1]])
    assert direct["blank"][1][1] - direct["blank"][1][2] > 0.00265
    neutral = replay["arms"]["neutral"]
    n, b = np.array(neutral["fields"]), np.array(neutral["loop"])
    neutral_sum = odd((phase(n + b) - phase(n))[:3]).sum(axis=0)
    check(neutral_sum, [0, 1.5, 1.5])
    return dict(
        manifest_sha256=d["manifest_sha256"],
        tours_sha256=sha256(src).hexdigest(),
        source=d["holders"],
        receiver=d["owners"][1:6:2],
        native=replay,
        charged_squares=s.tolist(),
        loop_products=(E @ a).tolist(),
        forward=forward,
        reverse=reverse,
        off=off,
        neutral=neutral_sum.tolist(),
        direct_odd_sums=direct,
        absolute_ratio_bound=(base + 1.5) / base,
    )


def tidy(x):
    if isinstance(x, dict):
        return {k: tidy(v) for k, v in x.items()}
    if isinstance(x, list):
        return list(map(tidy, x))
    return round(float(x), 10) if isinstance(x, (float, np.floating)) else x


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("collider", type=Path)
    ap.add_argument("--echo-dir", type=Path, default=HERE)
    ap.add_argument("--manifest", type=Path)
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    result = tidy(run(args))
    if args.verify:
        assert result == json.loads((HERE / "hand.json").read_text())
        print(
            "Exchange replay, circulation reversal, one-step and recoil controls verified"
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
