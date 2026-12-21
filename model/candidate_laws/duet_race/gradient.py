"""Check the larger source and score two predeclared odds on funded payments."""

import gzip
from hashlib import sha256
import json
from math import exp, log
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from . import reader, star
from .release import PAIR, launch

REPORT = Path(__file__).with_name("gradient.json")


def forecast(p, factor=2):
    return p**factor / (p**factor + (1 - p) ** factor)


def profiles():
    """Calculate the posted differences without the forward exchange."""
    mesh = launch.apparatus()[0][0]
    a = np.zeros((20, 20))
    for i, j in mesh.pair:
        a[i, j] = a[j, i] = 1
    weights = sum(np.linalg.matrix_power(a, n) / 4 ** (n + 1) for n in range(5))
    delta = reader.profile()[0] - reader.profile()[6]
    out = []
    for h, k, u, v in map(star.addresses, (0, 1)):
        across = weights[h] - weights[k]
        np.testing.assert_allclose(
            [across[h] + across[j] for j in (k, u, v)], [0, delta, delta], rtol=0, atol=1e-14
        )
        out.append((3 * weights[:, h] + weights[:, [k, u, v]].sum(1))[PAIR])
    return np.array(out), delta


def role_scores(counts, memory):
    """Local ready marks only. Compare the specified rule with one fixed bias per home."""
    out = []
    for home in range(2):
        receive, donate = counts[:, home].T
        p = 1 / (1 + np.exp(memory[:, home] / 32))
        total = int(receive.sum() + donate.sum())
        common = float(donate.sum() / total)
        expected = donate @ np.log(2 * p) + receive @ np.log(2 * (1 - p))
        fitted = donate.sum() * log(2 * common) + receive.sum() * log(2 * (1 - common))
        out.append(
            dict(
                home=PAIR[home],
                reference=receive.tolist(),
                donor=donate.tolist(),
                predicted=p.tolist(),
                fixed=common,
                versus_fair=float(expected),
                versus_fixed=float(expected - fitted),
            )
        )
    return out


def bill(first, i, contacts):
    """From the preparation reports alone recover the starting reserves."""
    h, k, u, v = star.addresses(i)
    q = [6] * 20
    s = [0] * 20
    sign = 1 - 2 * ((i // 2) % 2)
    for home, half, charge in zip(
        (h, k, u, v), (10, 16, 12, 15), (sign, -sign, -sign, sign), strict=True
    ):
        q[home], s[home] = half, charge
    edges = [(h, u), (v, h), (h, k)]
    count = 0
    for rec, answers in first:
        a, b = contacts[rec["index"]]
        assert [a, b] == sorted(edges[count])
        assert rec["before"] == dict(load=[1 + s[a], 1 + s[b]], reserve2=[q[a], q[b]], electric=[0])
        if "wait" in answers[:2]:
            assert rec["outcome"] == "waiting" and rec["before"] == rec["after"]
            continue
        if count == 1:
            assert rec["outcome"] == "odd" and len(answers) == 5
            split = answers[-1]
            assert split in (-1, 0, 1)
            q[h], q[v] = q[v] - 1 - split, q[h] - 1 + split
            s[h], s[v] = s[v], 0
        else:
            assert rec["outcome"] == "strict" and len(answers) == 6
            q[a], q[b] = q[b] + 1, q[a] + 1
            s[a] = s[b] = 0
        written = s[a] - (rec["before"]["load"][0] - 1)
        assert abs(written) == 1
        assert rec["after"] == dict(
            load=[1 + s[a], 1 + s[b]], reserve2=[q[a], q[b]], electric=[written]
        )
        count += 1
    assert count == 3 and not any(s)
    return [q[a] for a in PAIR]


def evaluate():
    raw = gzip.decompress(star.ARCHIVE.read_bytes())
    rows = json.loads(raw)
    assert len(rows) == star.COUNT
    contacts = launch.apparatus()[0][0].pair.tolist()
    directions = np.zeros((8, 2), int)
    marks = np.zeros((2, 2, 2), int)
    both = np.zeros_like(directions)
    empty = np.zeros_like(directions)
    for i, (first, tape) in enumerate(rows):
        charges = bill(first, i, contacts)
        served = 0
        for bit, mask, a, b, x, y in tape:
            assert bit in (0, 1) and mask in range(4) and charges == [a, b]
            for h in range(2):
                marks[i % 2, h, int(h == bit)] += (mask >> h) & 1
            if mask == 3:
                served += 1
                toward = int(bit != i % 2)
                directions[i % 8, toward] += 1
                if min(a, b) > 6:
                    both[i % 8, toward] += 1
                if charges[bit] > 6:
                    charges[bit] -= 1
                    charges[1 - bit] += 1
                else:
                    empty[i % 8, toward] += 1
            assert charges == [x, y]
        assert served == star.SERVICES and mask == 3
    measured = json.loads(reader.REPORT.read_text(encoding="utf-8"))["predicted"]
    memory, delta = profiles()
    model = 1 / (1 + exp((memory[0, 1] - memory[0, 0]) / 32))
    away, near = map(int, both.sum(0))
    # Keep the home address fixed when the source changes sides.
    to_zero = int(both[::2, 1].sum() + both[1::2, 0].sum())
    fixed = to_zero / (near + away)
    best_address = to_zero * log(2 * fixed) + (near + away - to_zero) * log(2 - 2 * fixed)

    def gain(p):
        return near * log(2 * p) + away * log(2 * (1 - p))

    def margin(p):
        return gain(p) - gain(model) + log(100)

    centre = near / (near + away)
    return dict(
        sha256=sha256(raw).hexdigest(),
        questions=sum(len(t) for _, t in rows),
        directions=directions.tolist(),
        roles=role_scores(marks, memory),
        both=both.tolist(),
        empty=empty.tolist(),
        toward=near,
        away=away,
        rate=centre,
        model=model,
        predicted=forecast(measured),
        clock_gain=gain(forecast(measured)),
        model_gain=gain(model),
        to_zero=to_zero,
        versus_address=gain(model) - best_address,
        triple_gain=gain(1 / (1 + exp(-3 * delta / 32))),
        interval=[float(brentq(margin, 1e-8, centre)), float(brentq(margin, centre, 1 - 1e-8))],
    )


if __name__ == "__main__":
    data = evaluate()
    REPORT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(data))
