"""Cross the two-bank source and a first D opportunity with the same H,Y phase clock."""

import argparse
from hashlib import sha256
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from . import contacts
from ..clockpath import probe

OUTPUT = contacts.HERE / "duration.json"
SEED = 202612171812
N = 2**46
ERROR = sqrt(32 / (2*N)) + 1e-11


def request():
    report = probe.registration()
    assert report["manifest"] == contacts.reference.SHA
    return dict(delivery=probe.radii.BALANCED["centre"], plans=probe.STOPS, fields=report["fields"])


def predictions():
    """OPH's ten-home comparison. Insert the first splitter after delivery on source runs."""
    eye = np.eye(2)
    pulse = probe.pulse((8,))
    state = np.eye(16)[:, 0]
    split = pulse @ state
    active = probe.pulse((0,)) @ split

    def prob(v):
        return float(np.sum(abs(v[1::2])**2))

    observed = pulse @ active
    read = dict(pulse=prob(split), zero=prob(pulse @ split), first=prob(observed),
                yes=float(abs(observed[1])**2), hit=float(np.sum(abs(active[:2])**2)),
                copied=sum(prob(pulse @ (active * (np.arange(16) % 2 == i))) for i in (0, 1)))
    code = probe.echo.basis(probe.echo.COMPLEMENT)
    delivered = np.kron(probe.echo.strip(request()["delivery"]) @ code, eye[:, :1])
    for name, plan in probe.STOPS.items():
        v = pulse @ delivered
        for turn in plan:
            v = probe.pulse(turn) @ v
        v = pulse @ v
        # The whole effect on the arrived code, not just its three diagonal entries.
        effect = v[1::2].conj().T @ v[1::2]
        probe.close(effect, effect[0, 0].real * np.eye(3))
        read[name] = np.diag(effect).real.tolist()
    return read


def experiment(root=None):
    estimates = predictions()
    if root is not None:
        measured = contacts.run(root, contacts.programs() | dict(clock=request()))
        for key in estimates:
            probe.close(measured[key], estimates[key])
        estimates = measured
    rng = np.random.default_rng(SEED)
    recorded = {k: rng.binomial(N, round(estimates[k], 11))
                for k in ("pulse", "zero", "copied")}
    a, b, d = (estimates[k] for k in ("yes", "hit", "first"))
    table = [a, b-a, d-a, 1-b-d+a]
    recorded["service"] = rng.multinomial(N, np.round(table, 11)).tolist()
    for k in probe.STOPS:
        recorded[k] = rng.binomial(N, np.round(estimates[k], 11)).tolist()
    return dict(manifest=contacts.reference.SHA, seed=SEED, trials=N, counts=recorded)


def read(document):
    """Only occupations and the splitter calibration. The phase branch is externally checked."""
    if document["trials"] != N:
        raise ValueError("Check error budget")
    raw = document["counts"]
    joint, d_only, y_only, neither = raw["service"]
    if min(joint, d_only, y_only, neither) < 0 or joint + d_only + y_only + neither != N:
        raise ValueError("Missing service result")
    pulse = raw["pulse"] / N

    def angle(k):
        return np.array(probe.interval(k/N, pulse, ERROR))

    zero = angle(raw["zero"])

    def advance(k):
        return angle(k) - zero[::-1]

    first = advance(joint + y_only)
    report = np.array([advance(k) for k in raw["both"]])
    if first[0] <= 0:
        raise ValueError("The first opportunity is unresolved")
    # Any later retries have nonnegative duration on the proposed running clock.
    bound = log(2) * np.max(report[:, 1]) / first[0]
    return first, report, {k: np.array([advance(v) for v in raw[k]])
                           for k in ("parallel", "reverse", "padded")}, bound


def including_delivery(document):
    """Re-score the earlier charge clock with its first splitter before the long delivery."""
    data = (probe.HERE / "receipt.json").read_bytes().replace(b"\r\n", b"\n")
    if sha256(data).hexdigest() != "fac3010bea381485d34be2aff24a41100f512ba8b9f8841ab46cd11c042c5682":
        raise ValueError("Check the H,Y input")
    old = json.loads(data)
    if old["registration"]["manifest"] != document["manifest"]:
        raise ValueError("Different opening")
    count = old["N"]
    long = np.array(probe.interval(old["records"]["both"]["Y"]/count,
                                   old["first_Y"]/count, old["tolerance"]))
    raw = document["counts"]
    zero = np.array(probe.interval(raw["zero"]/N, raw["pulse"]/N, ERROR))
    angle = long - zero[::-1]
    ratio = log(2) * angle / read(document)[0][::-1]
    return angle, ratio / 2, ratio / 4


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("collider", type=Path)
    cmd.add_argument("--write", action="store_true")
    args = cmd.parse_args()
    record = experiment(args.collider)
    if args.write:
        OUTPUT.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8", newline="\n")
    elif record != json.loads(OUTPUT.read_bytes()):
        raise ValueError("H,Y phase counts differ")
    print(read(record))
    print("Including delivery", including_delivery(record))
    print("Proposed report duration", pi*pi/log(2))
