"""Use the complete magnetic traces and exact c2 pilots at both ports."""

from fractions import Fraction as Q
import json
from pathlib import Path

from ..measure import Detector, Survey, receipt, PORTS

HERE = Path(__file__).resolve().parent


def pilot(det, start, n):
    # B and E are integers in units of 45^(-t). h/A is 5/15 or 6/15.
    C = det.ch.C.tocoo()
    plus = [(int(i), int(j)) for i, j, v in zip(C.row, C.col, C.data) if v == 1]
    minus = [(int(i), int(j)) for i, j, v in zip(C.row, C.col, C.data) if v == -1]
    assert len(plus) + len(minus) == C.nnz
    weights = [round(5 / a) for a in det.ch.area("corners")]
    assert all(
        w in (5, 6) and abs(w * a - 5) < 1e-12
        for w, a in zip(weights, det.ch.area("corners"))
    )
    e = list(map(int, start))
    b = [0] * len(weights)
    out = [[], []]
    for t in range(n):
        for seq, p in zip(out, PORTS):
            seq.append(Q(b[det.faces[p]], 45**t))
        curl = [0] * len(b)
        for i, j in plus:
            curl[j] += e[i]
        for i, j in minus:
            curl[j] -= e[i]
        b3 = [15 * u - w * k for u, w, k in zip(b, weights, curl)]
        b = [3 * u for u in b3]
        e = [45 * u for u in e]
        for i, j in plus:
            e[i] += b3[j]
        for i, j in minus:
            e[i] -= b3[j]
    return out


def conv(x, y):
    return [sum(x[i] * y[k - i] for i in range(k + 1)) for k in range(len(x))]


def solve(x, y, error):
    # Fixed late samples. The first 21 would not see the second interaction
    # in both filtered channels. Use no samples before record 22 in the solve.
    i, j = 32, 39
    D = x[i] * x[j - 1] - x[j] * x[i - 1]
    assert D
    a = (y[i] * x[j - 1] - y[j] * x[i - 1]) / D
    b = (y[j] * x[i] - y[i] * x[j]) / D
    gain = max(abs(x[i - 1]) + abs(x[j - 1]), abs(x[i]) + abs(x[j])) / abs(D)
    assert 2 * error * gain < 1
    rad = error * gain * (1 + 2 * max(abs(a), abs(b))) / (1 - 2 * error * gain)
    lag = [0] + x[:-1]
    held = max(abs(yy - a * xx - b * z) for xx, yy, z in zip(x, y, lag))
    return dict(
        samples=[i, j], a=float(a), b=float(b), radius=float(rad), held=float(held)
    )


def all_lags(x, y, error):
    """Causal inverse of the reference with its four structural zeros removed."""
    assert not any(x[:4] + y[:4]) and x[4]
    X = x[4:]
    H = [1 / X[0]]
    for k in range(1, len(X)):
        H.append(-sum(X[k - i] * H[i] for i in range(k)) / X[0])
    impulse = [1] + [0] * (len(X) - 1)
    assert conv(H, X) == impulse
    gain = sum(map(abs, H))
    eps = len(X) * error * gain
    assert eps < 1

    def check(z, target):
        deviation = max(abs(i - j) for i, j in zip(conv(H, z[4:]), target))
        bound = (deviation + gain * error * (1 + sum(map(abs, target)))) / (1 - eps)
        assert bound < Q(3, 10**8)
        return float(bound)

    last = [0] * (len(X) - 1) + [1]
    known = [(3 * i + j) / 4 for i, j in zip(impulse, last)]
    # A delayed component at the last identifiable lag, then one beyond it.
    injected = conv(known + [0] * 4, y)
    assert conv([0] * len(X) + [1, 0, 0, 0], y) == [0] * len(x)
    return dict(
        last=len(X) - 1,
        gain=float(gain),
        native=check(y, impulse),
        last_control=check(injected, known),
    )


def survey():
    d = json.loads((HERE.parent / "readings.json").read_text())
    det = Detector(Survey(4))
    run = receipt(det.s)
    assert run["manifest_sha256"] == d["run"]["manifest_sha256"]
    assert det.digests == d["ldc"] and d["receiver"] == list(PORTS)
    kick = [0] * det.ch.S
    kick[det.idx[(0, 256)]] = 1
    free = det.ch.C[:, det.faces[5]].toarray().ravel()
    n = d["final"] + 1
    g, h = pilot(det, kick, n)
    u, v = pilot(det, free, n)
    for exact, saved in zip((g, h, u, v), d["pilot"] + d["blank"]):
        assert max(abs(float(p) - q) for p, q in zip(exact, saved)) < 5e-10
    error = max(sum(map(abs, g)), sum(map(abs, h))) / (2 * d["scale"])
    offset = [i - j for i, j in zip(conv(g, v), conv(h, u))]
    results = {}
    for reading, block in d["records"]["(8, 16)"].items():
        for name, pair in zip(d["order"], block["bins"]):
            s, t = ([Q(i, d["scale"]) for i in port] for port in pair)
            x = [i + j for i, j in zip(conv(h, s), offset)]
            y = conv(g, t)
            residual = max(abs(i - j) for i, j in zip(x, y))
            assert residual <= 2 * error
            raw = solve(x, y, error)
            # A supplied change at the far port on the entire pulse.
            delayed = [(3 * i + j) / 4 for i, j in zip(t, [0] + t[:-1])]
            changed = solve(x, conv(g, delayed), error)
            for result, b in ((raw, 0), (changed, 0.25)):
                assert (
                    max(abs(result["a"] - (1 - b)), abs(result["b"] - b))
                    < result["radius"]
                )
            results[reading + "_" + name] = dict(
                disagreement=float(residual),
                ordinary=raw,
                control=changed,
                lags=all_lags(x, y, error),
            )
    return dict(manifest=run["manifest_sha256"], error=float(error), rows=results)


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
