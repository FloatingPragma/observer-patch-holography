"""First-visit constraints on the isolated two-word sector with a stationary channel."""

import argparse
from hashlib import sha256
import json
from math import sqrt

import numpy as np

from . import pair
from ...dynamics import Sector
from ...runner import check

HERE = pair.HERE


def floor(p2):
    return (1 - sqrt(1 - p2)) / 2


def controls(source):
    a, b = source["owners"]
    e = source["electric"][0][source["primary"][0][3]]
    s = Sector([(a, b)], {a: 4 if e else 5, b: 5 if e else 4}, [e])
    x, u, v, w = [s.evolve(n) for n in range(4)]
    before = np.column_stack((u, v))
    after = np.column_stack((v, w))
    c = np.vdot(u, v)
    assert 0 < abs(c) < 1 and abs(c - np.vdot(v, w)) < 1e-13
    # A channel agreeing on the two pure transitions must use a common environment.
    operator = after @ np.linalg.inv(before)
    np.testing.assert_allclose(operator.conj().T @ operator, np.eye(2), atol=1e-13)
    prediction = operator @ x
    np.testing.assert_allclose(prediction, u, rtol=0, atol=1e-13)
    # One transition alone admits a replacement channel outputting v for every input.
    p1, p2 = [float(abs(z[1]) ** 2) for z in (u, v)]
    assert p2 - p1 > 0.49
    return dict(
        overlap=float(abs(c)),
        span=float(abs(np.linalg.det(before))),
        predicted=float(abs(prediction[1]) ** 2),
        one_transition_control=p2,
    )


def result():
    raw = (HERE / "pair.json").read_bytes()
    saved = json.loads(raw)
    check(pair.result(saved["source"]), saved)
    cases = [controls(row) for row in saved["source"]["pairs"]]
    for case in cases:
        check(case, cases[0])
    p = [d["changed"] for d in saved["aligned"]]
    # Independent fair start coin on every still-parked count. Remember activation thereafter.
    history = [sum(p[n - k] * 2.0 ** (-k - 1) for k in range(n)) for n in range(1, 5)]
    assert history[0] > floor(history[1])
    return dict(
        source_sha256=sha256(raw).hexdigest(),
        components=len(cases),
        active=cases[0],
        first_lower=floor(p[2]),
        first_lower_with_error=floor(p[2] - 0.0001),
        fair_coin=history,
        one_wait=[0.0, p[1]],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    saved = result()
    path = HERE / "first.json"
    if args.write:
        path.write_text(json.dumps(saved, indent=2, allow_nan=False) + "\n")
    check(saved, json.loads(path.read_bytes()))
    print(saved)
