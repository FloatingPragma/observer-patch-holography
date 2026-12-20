"""Read each incoming message from one site's own noisy trace."""

from functools import lru_cache
from itertools import product
import json
import numpy as np
from scipy.stats import binom

from ...unison_reply import front, packet
from . import runs, read, mail_runs

CODES = tuple(product((0, 1), repeat=2))
HOMES = (1, 11)
START = 5
END = mail_runs.END


def schedule(bits):
    f = np.zeros(END)
    if bits is not None:
        for gate, bit in zip((5, 101), bits, strict=True):
            j = gate + bit - 1 + np.arange(4) * 4
            f[j] = 1
            f[j + 1] = -1
    return f


def sent(words, site):
    # Local gain can be read without appointment labels.
    changes = (words // 3 % 3 - words // 27).sum(1) * (1 if site == 1 else -1)
    code = tuple(int(not changes[g - 1]) for g in (5, 101))
    np.testing.assert_array_equal(changes, schedule(code))
    return code


def ports(site):
    d, c = read.radar.calibration()
    e = np.flatnonzero(d[site])
    return e, np.flatnonzero(abs(c[e]).sum(0))


def local(t, site):
    edges, rings = ports(site)
    rate = t["rate"][START - 1 : END, rings]
    e = t["close"][START - 1 : END, edges]
    m = (t["lo"][START : END + 1, edges] + t["hi"][START : END + 1, edges]) / 2
    return np.column_stack((rate[:, :, 1], rate[:, :, 3], e, m))


@lru_cache(maxsize=None)
def prediction(site, own, other, model="joint"):
    if model == "sum":
        return prediction(site, own, None) + prediction(site, None, other)
    _, c = read.radar.calibration()
    a, b = (own, other) if site == 1 else (other, own)
    f = np.zeros((END, 30))
    f[:, 0] = schedule(a)
    f[:, 9] = -schedule(b)
    edge, ring = ports(site)
    # The common gradient lies outside the measured edges and cancels on all loops.
    # This is a prediction. No predicted record substitutes for a trial.
    state = np.zeros(30)
    v = np.zeros(12)
    out = []
    for j in range(END):
        kick = 0.4 * v if model == "linear" else 0.48 * (np.sin(v / 3) + np.sin(v / 2))
        state += f[j] - c @ kick
        if j >= START - 1:
            out.append(
                np.r_[
                    3 * np.sin(v[ring] / 3),
                    -2 * np.sin(v[ring] / 2),
                    state[edge],
                    state[edge],
                ]
            )
        v += state @ c / 3
    return np.array(out)


def decide(site, own, trace):
    def score(bits, model="joint", count=None):
        delta = (trace - prediction(site, own, bits, model))[:count]
        return float(-np.sum(delta * delta) / 6)

    scored = {m: [score(z, m) for z in CODES] for m in ("joint", "sum", "linear")}

    def bit(count):
        return int(score((1, 0), count=count) > score((0, 0), count=count))

    # Unknown clock offset in writes. Keep ties, including identical pulse times.
    values = [
        (score(tuple(x + offset for x in z)), z, offset)
        for z in CODES
        for offset in (-1, 0, 1)
    ]
    best = max(v for v, _, _ in values)
    return dict(
        choice=list(CODES[int(np.argmax(scored["joint"]))]),
        early=bit(64),
        short=bit(16),
        before=bit(1),
        candidates=[[list(z), offset] for v, z, offset in values if best - v < 1e-9],
        scores=scored,
    )


def audit(i, t, words, draws, q):
    expected = np.zeros((END, 30))
    expected[0] = q * runs.W
    expected[:, 0] = schedule(draws[0])
    expected[:, 9] = -schedule(draws[1])
    f = front._gains(front.field.layout(i), words, t["lab"])
    np.testing.assert_array_equal(f[:END], expected)


def summary(rows, site):
    values = [row[str(site)] for row in rows]
    exact = sum(x["choice"] == x["actual"] for x in values)
    same = [x for x in values if x["actual"][0] == x["actual"][1]]
    gain = {}
    for m in ("sum", "linear"):
        delta = []
        for x in values:
            idx = CODES.index(tuple(x["actual"]))
            delta.append(x["scores"]["joint"][idx] - x["scores"][m][idx])
        gain[m] = dict(log_gain=sum(delta), wins=sum(y > 0 for y in delta))
    return dict(
        exact=exact,
        tail=float(binom.sf(exact - 1, len(rows), 0.25)),
        **{
            k: sum(x[k] == x["actual"][0] for x in values)
            for k in ("early", "short", "before")
        },
        second=sum(x["choice"][1] == x["actual"][1] for x in values),
        equal_bits=len(same),
        offset_included=sum([x["actual"], 0] in x["candidates"] for x in values),
        offset_unique=sum([[x["actual"], 0]] == x["candidates"] for x in values),
        by_q=[
            sum(
                x[str(site)]["choice"] == x[str(site)]["actual"]
                for x in rows
                if x["q"] == q
            )
            for q in runs.POL
        ],
        controls=gain,
    )


def report():
    rows = []
    count = 0
    for (key, n, q), (name, (i, t, h)) in zip(
        mail_runs.cases(), mail_runs.load(), strict=True
    ):
        if key != name:
            raise ValueError("inventory")
        w = front._words(i)
        decoded = {}
        inputs = {}
        for site in HOMES:
            own = sent(w[:END, site], site)
            inputs[site] = own
            decoded[str(site)] = decide(site, own, local(t, site))
        # Reveal labels and verify all operations only after both choices are frozen.
        draws = runs.stream(n, 2).integers(2, size=(2, 2)).tolist()
        audit(i, t, w, draws, q)
        for site in HOMES:
            decoded[str(site)]["actual"] = list(inputs[12 - site])
        count += len(h)
        rows.append(dict(name=name, q=q, **decoded))
    return dict(
        receipt=packet.digest(mail_runs.BOOK),
        arms=len(rows),
        writes=count,
        seals=20 * len(rows),
        by_site={str(site): summary(rows, site) for site in HOMES},
        both=sum(
            all(x[str(site)]["choice"] == x[str(site)]["actual"] for site in HOMES)
            for x in rows
        ),
        rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
