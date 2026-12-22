"""Audit the fixed detector comparison on the fresh 192 unsteered releases."""

import gzip
from hashlib import sha256
import json

from flint import acb, acb_mat, arb, ctx

from . import conjugates as reader
from . import fresh, registration, tetrahedron

DIGEST = "c6c3bf748497aaf7574605170c58067ab8c1bb11b0af1e2e540f1843bcc725e8"


def pulses():
    """Direct doublet matrices from the defining axes, outside the fitted basis."""
    g = (1 - arb(5).sqrt()) / 2
    d = (1 + g * g).sqrt()
    eye = acb_mat([[1, 0], [0, 1]])
    out = {}
    for k, (x, y, z) in enumerate(((1, g, 0), (g, 0, 1), (0, 1, g))):
        q = acb_mat([[1 + z / d, acb(x, -y) / d], [acb(x, y) / d, 1 - z / d]]) * arb(
            "0.5"
        )
        for s in (1, -1):
            out[k, s] = eye + q * (acb(arb(3).sqrt(), -s) / 2 - 1)
    return out


def rates(word, final, types, turns, sign):
    hand = acb_mat([[0], [1]])
    for h, j, m in word:
        hand = turns[types[h, j], sign * (1 - 2 * m)] * hand
    return [abs((turns[final, t] * hand)[1, 0]) ** 2 for t in (1, -1)]


def audit(prefix, types, turns, table, factors):
    # The last offer gives opposite local settings to the two hands.
    words, end = prefix
    for i, s in enumerate((1, -1)):
        u = rates(words[0], types[end], types, turns, s)
        for j, t in enumerate((1, -1)):
            v = rates(words[1], types[end[::-1]], types, turns, t)[::-1]
            both = (u[0] * v[0] + u[1] * v[1]) / 2
            a, b = sum(u) / 2, sum(v) / 2
            probabilities = [1 - a - b + both, b - both, a - both, both]
            nominal = [arb(float(r)) for r in table[i, j]]
            assert all(
                abs(x - y) < arb("1e-10")
                for x, y in zip(probabilities, nominal, strict=True)
            )
            if i == j:
                bound = sum(
                    (p + arb("1e-8")) * f for p, f in zip(nominal, factors, strict=True)
                )
                assert bound < 1


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    data = gzip.decompress(fresh.OUT.read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    trials = json.loads(data)
    assert len(trials) == fresh.N == 192 and fresh.START == 144
    cal = registration.frame()
    types = reader.dictionary(cal)
    summary = reader.score(trials, types, cal)
    with ctx.workprec(160):
        turns = pulses()
        total = arb(1)
        for _, rows, _ in trials:
            prefix, cell = reader.redact(rows)
            table, _ = reader.models(prefix, types, cal)
            opp = (table[0, 1] + table[1, 0]) / 2
            common = (table[0, 0] + table[1, 1]) / 2
            for axis in (0, 1):
                tetrahedron.check(
                    opp.reshape(2, 2).sum(axis), common.reshape(2, 2).sum(axis)
                )
            scores = [arb(f) for f in reader.factors(opp, table[0, 0], table[1, 1])]
            audit(prefix, types, turns, table, scores)
            total *= scores[cell]
        assert abs(total.log() - summary["log_factors"][0]) < arb("1e-10")
        assert total > 200
        summary["factor"] = float(total)
    return summary


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
