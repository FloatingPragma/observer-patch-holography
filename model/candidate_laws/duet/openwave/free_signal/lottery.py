"""Native lottery to first two-home approval involving 6 or 15. Keep every shot."""

import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch
from model.candidate_laws.duet.openwave.face_signal.rates import settings
from model.candidate_laws.duet.receipts import same
from . import detector, start

OUT = Path(__file__).with_suffix(".json")
N = 524288
SEED = 202612220318
BATCH = 16384
# The last column in price tables belongs to a dummy padded home.
P = np.exp(-law.BETA * (3 + np.arange(9)[:, None] / 2 - np.array([0, law.GAMMA])))
P = np.vstack((P, [1.0, 1.0]))


def tables(sim):
    book = settings()
    groups = [sim.actors(op) for op in book]
    homes = np.array([list(g) + [20] * (5 - len(g)) for g in groups])
    slot = np.array([g.index(15) if 15 in g else 5 for g in groups])
    faces = np.full(len(book), -1, int)
    load = np.zeros(len(book), int)
    from_home = np.full(len(book), 20, int)
    to_home = from_home.copy()
    for j, (op, g) in enumerate(zip(book, groups, strict=True)):
        if op.kind == "face":
            faces[j] = op.index
            to_home[j] = g[op.choice]
        if op.kind == "reserve":
            from_home[j], to_home[j] = g[op.choice], g[1 - op.choice]
        if op.kind == "load" and (6 in g or 15 in g):
            load[j] = op.choice + 1 if g == (6, 15) else -1
    assert sum(load != 0) == 130 and sum(load > 0) == 26
    return book, homes, slot, faces, load, from_home, to_home


def terminal(bit, s, k, delivered, ticks, mass):
    """Sum native work labels on the strict pair. 6's partner input is upper."""
    # The probe hand on 15 is filtered through final readiness, before
    # the terminal turn. The strict minus sign acts on its upper part.
    ray = np.zeros((len(bit), 5), complex)
    ray[:, 0] = np.sqrt(mass[:, 0])
    ray[:, 3] = (
        -(1j**k) * np.sqrt(mass[:, 1]) * np.exp(-1j * law.BETA * law.GAMMA * ticks)
    )
    # Unary minus on i**k implements the joint sign.
    ray /= np.linalg.norm(ray, axis=1)[:, None]
    turning = np.einsum("nij,nj->ni", np.array(detector.TURNS)[bit], ray)
    links = -s * delivered
    phase = np.exp(
        -1j * links[:, None] * np.array([1 / 3, 1 / 3, 1 / 3, -0.5, -0.5]) / 3
    )

    def tags(v):
        p = np.zeros((len(v), 5))
        for w in law.LEVELS:
            weight = (1 - law.STRENGTH) / 3 + law.STRENGTH * (law.GROUP == w)
            p += np.abs((v * np.sqrt(weight)) @ law.basis(6).conj()) ** 2
        np.testing.assert_allclose(p.sum(axis=1), 1, rtol=0, atol=2e-12)
        return p

    return tags(turning * phase), tags(turning)


def batch(rng, sim, tab, trace=False):
    book, homes, slot, faces, load, from_home, to_home = tab
    s = rng.choice([-1, 1], BATCH)
    k = rng.integers(4, size=BATCH)
    upper = rng.integers(2, size=BATCH)
    stage = np.zeros(BATCH, int)
    heard = stage.copy()
    clean = np.ones(BATCH, bool)
    kept = clean.copy()
    ticks = stage.copy()
    questions = stage.copy()
    bit = np.full(BATCH, -1, int)
    prices = np.zeros((BATCH, 21), int)
    prices[:, :20] = sim.reserve2 - 6
    prices[:, 20] = 9
    mass = np.ones((BATCH, 2))
    offers = []
    live = np.arange(BATCH)
    while len(live):
        # The only supplied common question is a stable marker.
        if not questions.any():
            ix = np.full(len(live), book.index(start.MARK))
        else:
            ix = rng.integers(len(book), size=len(live))
        persons = homes[ix]
        h = prices[live[:, None], persons]
        ok = rng.random(h.shape) < P[h, np.where(persons == 15, upper[live, None], 1)]
        if trace:
            masks = (~ok) @ (1 << np.arange(5))
            offers.append((live, ix, masks))
        approved = ok.all(axis=1)
        j = np.flatnonzero(slot[ix] < 5)
        ids = live[j]
        yes = ok[j, slot[ix[j]]]
        ticks[ids] += yes
        questions[ids] += 1
        ready = P[prices[ids, 15]]
        mass[ids] *= np.where(yes[:, None], ready, 1 - ready)

        f = faces[ix]
        heard[live[(f == 5) & (heard[live] == 1)]] = 2
        heard[live[(f == 9) & (heard[live] == 0)]] = 1
        fire = approved & (f == np.array([9, 5, -2])[stage[live]])
        stage[live[fire]] += 1
        prices[live[fire], to_home[ix[fire]]] += 2
        give = from_home[ix]
        paid = approved & (give != 20) & (prices[live, give] > 0)
        clean[live[paid]] = False
        kept[live[paid & ((give == 6) | (give == 15))]] = False
        prices[live[paid], give[paid]] -= 1
        prices[live[paid], to_home[ix[paid]]] += 1

        stop = approved & (load[ix] != 0)
        eligible = (
            stop & (load[ix] > 0) & (prices[live, 6] > 0) & (prices[live, 15] > 0)
        )
        assert not np.any(kept[live] & stop & (load[ix] > 0) & ~eligible)
        bit[live[eligible]] = load[ix[eligible]] - 1
        live = live[~stop]
    assert np.array_equal(prices[:, :20].sum(axis=1), 4 + 2 * stage)
    assert prices.min() >= 0 and (mass > 0).all()
    hit = bit >= 0
    arrived = stage == 2
    assert not (arrived & (heard != 2)).any()
    p, p0 = terminal(bit[hit], s[hit], k[hit], arrived[hit], ticks[hit], mass[hit])
    # The random tag at 6 is drawn from the native response above. The
    # forecast and rotation below are not used to generate the tags.
    draws = rng.random((2, len(p), 1))
    tag = (draws[0] > np.cumsum(p, axis=1)).sum(axis=1)
    off = (draws[1] > np.cumsum(p0, axis=1)).sum(axis=1)
    assert tag.max() < 5 and off.max() < 5
    A = detector.visibility(ticks[hit], mass[hit, 0], mass[hit, 1], bit[hit])
    np.testing.assert_allclose(
        p[:, 0] - p[:, 3],
        detector.mean(A, k[hit], -s[hit] * arrived[hit]),
        atol=2e-12,
        rtol=0,
    )
    np.testing.assert_allclose(
        p0[:, 0] - p0[:, 3], detector.mean(A, k[hit], 0), atol=2e-12, rtol=0
    )
    records = []
    if trace:
        for level in range(3):
            for sign in (-1, 1):
                matches = np.flatnonzero(hit & (stage == level) & (s == sign))
                for idx in matches[:2]:
                    history = []
                    for ids, ix, mask in offers:
                        i = int(np.searchsorted(ids, idx))
                        if i == len(ids) or ids[i] != idx:
                            break
                        history.append((book[ix[i]], int(mask[i])))
                    t = start.calibrated(sign, 1)
                    t.hands[15] = np.array([1, 0, 0, 1j ** int(k[idx]), 0]) / sqrt(2)
                    mark = []
                    for op, m in history[:-1]:
                        actors = t.actors(op)
                        if 15 in actors:
                            mark.append(
                                [int(t.reserve2[15]), 1 - ((m >> actors.index(15)) & 1)]
                            )
                        r, _ = t.compare(
                            op, Branch(tuple((m >> u) & 1 for u in range(len(actors))))
                        )
                        if op.kind == "load" and (15 in actors or 6 in actors):
                            assert r["outcome"] == "waiting"
                    np.testing.assert_array_equal(prices[idx, :20] + 6, t.reserve2)
                    assert history[-1][1] == 0 and t.actors(history[-1][0]) == (6, 15)
                    mark.append([int(t.reserve2[15]), 1])
                    n, pt, pd = detector.factors(mark)
                    assert n == ticks[idx] and len(mark) == questions[idx]
                    np.testing.assert_allclose([pt, pd], mass[idx], atol=0, rtol=1e-12)
                    check, _ = detector.terminal(
                        t, int(bit[idx]), -sign * int(level == 2)
                    )
                    row = int(hit[:idx].sum())
                    np.testing.assert_allclose(
                        check, np.stack([p[row], p0[row]], axis=1), atol=2e-12, rtol=0
                    )
                    records.append([int(idx), sign, level, len(history), len(mark), n])
    z = detector.score(A, k[hit], tag)
    alt = detector.score(A, k[hit], off)
    return dict(
        tag=tag,
        k=k[hit],
        bit=bit[hit],
        kept=kept[hit],
        clean=clean[hit],
        s=s[hit],
        ticks=ticks[hit],
        questions=questions[hit],
        stage=stage[hit],
        heard=heard[hit],
        weight=np.abs(A) ** 2,
        real=z.real,
        imag=s[hit] * z.imag,
        null=s[hit] * alt.imag,
        raw=s[hit] * z.imag / np.abs(A),
        variance=2 * np.abs(A) ** 2 * (p[:, 0] + p[:, 3]),
    ), records


def summarize(data, mask, total):
    w = data["weight"][mask]
    n = len(w)
    delivered = data["stage"][mask] == 2
    sin = np.sin(5 / 18)
    cos = np.cos(5 / 18)
    a = w.sum()
    b = w[delivered].sum()
    im = data["imag"][mask]
    re = data["real"][mask]
    off = data["null"][mask]
    variance = data["variance"][mask]
    return dict(
        count=n,
        delivered=int(delivered.sum()),
        ticks=float(np.mean(data["ticks"][mask])),
        questions=float(np.mean(data["questions"][mask])),
        real=float(re.sum() / a),
        expected_real=float(1 - (1 - cos) * b / a),
        signed=float(im.sum() / a),
        expected=float(sin * b / a),
        se=float(np.sqrt(variance.sum() - sin**2 * (w[delivered] ** 2).sum()) / a),
        no_link=float(off.sum() / a),
        no_link_se=float(np.sqrt(variance.sum()) / a),
        per_opening=float(im.sum() / total),
        phase=float(np.arctan2(im.sum(), re.sum())),
        phase_no_prices=float(
            np.arctan2(data["raw"][mask].sum(), (re / np.sqrt(w)).sum())
        ),
    )


def sample(seed=SEED):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    sim = start.calibrated(1, 1)
    assert N % BATCH == 0
    tab = tables(sim)
    rng = np.random.Generator(np.random.Philox(seed))
    draws = [batch(rng, sim, tab, i == 0) for i in range(N // BATCH)]
    data = {k: np.concatenate([d[k] for d, _ in draws]) for k in draws[0][0]}
    return data, draws[0][1]


def collect(sampled=None):
    data, rows = sample() if sampled is None else sampled
    stage = data["stage"]
    heard = data["heard"]
    masks = dict(
        all=stage >= 0,
        before=stage == 0,
        one=stage == 1,
        late=stage == 2,
        addresses=heard == 2,
        other=heard < 2,
    )
    for level in range(3):
        masks[f"clean_{level}"] = data["clean"] & (stage == level)
    for s in (-1, 1):
        arm = data["s"] == s
        masks[f"late_{s}"] = arm & (stage == 2)
        masks[f"early_{s}"] = arm & (stage < 2)
    return dict(
        seed=SEED,
        shots=N,
        misses=N - len(stage),
        replay=rows,
        comparisons={k: summarize(data, mask, N) for k, mask in masks.items()},
    )


def verify(sampled=None):
    data = collect(sampled)
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = collect()
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        result = verify()
    print(result["comparisons"]["late"])
