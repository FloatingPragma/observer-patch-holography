"""A separate receiver of the balanced comparison, including every miss."""

import json
from itertools import product
from math import log
from pathlib import Path

import numpy as np

from ..echoport import echo
from ..ports import channel
from ..skytime import clock
from . import balls, sky

# C, U, R, H0, V in path order, from the same 111 World receipts.
C, U, R, H0, V = 731, 729, 550, 556, 545
PREPARE = ((R, H0), (H0, V), (U, R), (R, H0))
N = 1 << 25
SEED = 202612171215
BANK = ("01", 0.5)


def ready(colours):
    labels = {U: colours[0], R: colours[1], H0: 4, V: 0}
    fields = {}
    path = []
    for a, b in PREPARE:
        g = channel.law.Sector(
            [(a, b)], {a: labels[a], b: labels[b]}, [fields.get((a, b), 0)]
        )
        swap = g.evolve(2)[1]
        final = dict(zip(g.owners, g.words[1], strict=True))
        assert (final[a], final[b]) == (labels[b], labels[a])
        labels.update(final)
        fields[a, b] = int(g.fluxes[1][0])
        path.append([a, b, fields[a, b], float(abs(swap) ** 2)])
    assert (labels[U], labels[R]) == (4, 0)
    return path


def send(code):
    # C is empty after the earlier sharp launch has been routed to A.
    # Controller bits are supplied from the compared reports.
    v = channel.ket([0, 1, 0])
    out = []
    for bit in code:
        if not bit:
            v = channel.apply(v, (0, 1), 2)
        for j in range(2):
            v = channel.apply(v, (1, 2), 2, field=-1)
            hit = channel.position(v, 2)
            assert abs(hit - (bit if j == 0 else 0)) < 1e-12
            out.append(round(hit))
        if not bit:
            v = channel.apply(v, (0, 1), 2)
        assert abs(channel.position(v, 1) - 1) < 1e-12
    return tuple(out)


def native(word, q):
    _meter, success, inside, _marked = echo.trial(word)
    # A miss on an AC primary leaves the letter in the complement.
    # On a BD primary use the bypass and preserve the terminal split.
    p = np.zeros((2, 2, 2))
    fair = abs(sky.pulses()[2][2:4, 2]) ** 2
    assert np.max(abs(fair - 0.5)) < 1e-13
    for letters, exposure in ((success, q), (inside, 1 - q)):
        for origin in (0, 1):
            for i, r in enumerate(letters[:, origin]):
                p[int(i < 2), origin] += r * exposure / 2 * fair
    assert abs(p.sum() - 1) < 1e-12
    return p


def report(word, q):
    # The frozen bank interchanges the two meanings of the flag.
    live = native(word, q)
    frozen = native(*BANK)
    branches = np.stack((live, frozen[::-1])) / 2
    merged = branches.sum(axis=0)
    assert abs(merged - merged.mean(axis=(1, 2), keepdims=True)).max() < 1e-12
    probs = np.r_[merged[1].sum(), merged[0].ravel()]
    return probs, branches


def run():
    record = json.loads(Path(__file__).with_name("balls.json").read_text())
    echoes = {
        row["word"]: row["return_count"] / record["trials"]
        for row in record["trials_by_radius"]
    }
    receipt = channel.registration()
    assert record["source"] == receipt["manifest"]
    for a, b in (*PREPARE, (C, U)):
        assert (
            receipt["rank_field"].get(
                f"{a}-{b}", receipt["rank_field"].get(f"{b}-{a}")
            )[1]
            == 0
        )
    path = ready((1, 1))
    assert all(ready(c) == path for c in product((1, 2), repeat=2))
    transcripts = [
        send(v) for v in [(0, 0, 0), *[(1, b, c) for b, c in product((0, 1), repeat=2)]]
    ]
    assert len(set(transcripts)) == 5
    rng = np.random.default_rng(SEED)
    results = []
    for word in balls.WORDS:
        r = float(echo.exact(word)[0])
        q = balls.matched(r)
        probs, joint = report(word, q)
        seen = rng.multinomial(N, probs)
        assert abs(seen / N - probs).max() < 0.0008
        x0 = 0.5 * balls.REF**2
        a = q * r * r
        assert abs((2 * probs[0] - 1 + x0) - a) < 1e-12
        S = -probs @ np.log(probs)
        Cext = log(4) * probs[0]
        assert abs(Cext - (1 + a - x0) * log(2)) < 1e-12
        assert S + Cext < log(8) + 1e-12
        # Neither the written counter nor the comparator uses the setting
        # as a time. The counter gets just the generated binary reports.
        t = clock.experiment(rng, q, r)
        nu = t["per_primary"]
        forecast = q - 8 * nu**2 / q
        observed = echoes[word]
        inferred = (observed + np.sqrt(observed**2 + 32 * nu**2)) / 2
        assert abs(forecast - a) < 0.01
        # Control. Run both echoes despite the primary BD inputs.
        seq = tuple(e for ch in word for e in (1 - int(ch), 3 + int(ch)))
        undo = tuple(e for k in reversed(seq) for e in (k,) * 3)
        gate = sky.product(seq + (1, 1, 3, 3) + undo + sky.ROUTE)
        extra = (1 - q) * np.sum(abs(gate[:2, :2]) ** 2) / 2
        results.append(
            {
                "word": word,
                "r": r,
                "exterior": q,
                "native_return": a,
                "ungated_return": float(a + extra),
                "tag_probabilities": joint.sum(axis=(2, 3)).tolist(),
                "receiver": probs.tolist(),
                "counts": seen.tolist(),
                "entropy": float(S),
                "exterior_nats": float(Cext),
                "deficit": float(log(8) - S - Cext),
                "clock": t,
                "clock_prediction": forecast,
                "observed_return": observed,
                "inferred_exterior": inferred,
            }
        )
    return {
        "manifest": receipt["manifest"],
        "receiver": sky.s.SHORT + R,
        "preparation": path,
        "ready_probability": float(np.prod([item[-1] for item in path])),
        "transcripts": transcripts,
        "seed": SEED,
        "trials": N,
        "records": results,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
