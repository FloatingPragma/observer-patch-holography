"""Source-model forecast for a further two-mode filter on heralded copies."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .. import acquire as source

OUT = Path(__file__).with_name("prediction.json")
PIN = "51e299602c480acfa15326444e2b8c3bb5eda1a517088ad8f37460961f5fde08"
CAP = 0.08569
MOVES = 3 / 8


def inputs():
    raw = source.RECORD.read_bytes()
    source.require(sha256(raw).hexdigest() == PIN, "source receipt")
    data = json.loads(raw)
    chart, d, angle, meta = source.source(None)
    source.require(
        meta["manifest_sha256"] == data["manifest_sha256"]
        and data["inputs"]["listener"] == [52, 56]
        and Fraction(data["source_filter"]) == MOVES,
        "release",
    )
    c = chart.field[82] / np.linalg.norm(chart.field[82])
    D = np.array(data["prediction"]) @ [1, 1j] / data["unit"]
    A = D.conj() * c
    return data, chart, d, angle, A


def forecast(d, A, L, marked=False):
    """Trace out all other modes, including cases with spectator quanta."""
    M, _, Z = source.prepare(d, L, marked)
    y = A @ d
    G = A @ A.conj().T
    P = y.conj().T @ np.linalg.solve(G, y)
    K = M * np.exp(-P)

    def average(X):
        return float(np.trace(L.conj().T @ (K * X) @ L).real / Z)

    vacuum = average(1)
    one = average(P)
    s1 = average(y.conj().T @ y)
    u = np.sum(L * y.T, axis=1)
    t1 = float(np.vdot(u, K @ u).real / Z)
    success = s1 / CAP
    bell = t1 / (2 * s1)
    source.require(
        0 < success <= one <= 1 - vacuum <= 1 and 0 < bell <= 1, "filter normalization"
    )
    # Projecting onto the Bell state is a separate possible measurement
    # of the retained output, not an additional condition on acceptance.
    probabilities = dict(
        nonempty=1 - vacuum,
        one=one,
        filter_success=success,
        filter_and_bell=success * bell,
    )
    herald = Z / 16
    joint = MOVES * herald

    def scaled(factor):
        return {k: round(float(factor * v), 12) for k, v in probabilities.items()}

    return dict(
        blank_given_one_moved=round(herald, 12),
        release_per_triple=round(joint, 12),
        s1=round(s1, 12),
        t1=round(t1, 12),
        given_release=scaled(1),
        per_prepared_triple=scaled(joint),
        bell_given_filter_success=round(bell, 12),
    )


def run():
    data, _, d, angle, A = inputs()
    lo, hi = np.linalg.eigvalsh(A @ A.conj().T)
    source.require(
        0.06430 <= lo <= 0.06431 and 0.08568 <= hi <= CAP, "collector calibration"
    )
    q = source.Q
    banks = {}
    for k, L in [
        ("compensated", q),
        ("uncompensated", q * np.exp(-1j * angle[:, None])),
        ("marked", q),
    ]:
        row = forecast(d, A, L, k == "marked")
        blank = data["preparations"][k]["blank"] / data["unit"]
        source.require(abs(row["blank_given_one_moved"] - blank) < 1e-11, "same herald")
        banks[k] = row
    return dict(
        source_sha256=PIN,
        release=data["release"],
        level=data["level"],
        manifest_sha256=data["manifest_sha256"],
        listener=data["inputs"]["listener"],
        one_moved=data["source_filter"],
        cap=CAP,
        gram_eigenvalues=[round(float(v), 12) for v in (lo, hi)],
        results=banks,
    )


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--create", action="store_true")
    opt = arg.parse_args()
    data = run()
    text = json.dumps(data, indent=2) + "\n"
    if opt.create:
        with OUT.open("x") as f:
            f.write(text)
    else:
        source.require(OUT.read_text() == text, "prediction changed")
    for k, v in data["results"].items():
        print(k, v["given_release"], v["bell_given_filter_success"])
