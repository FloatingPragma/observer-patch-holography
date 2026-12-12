"""Reacquire the sealed circuit records used by all observer groups."""

from hashlib import sha256
import json
from pathlib import Path
from ...experiments.loop_caps import pulses as p

HERE = Path(__file__).resolve().parent
PIN = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
COV = "d237218344192843d211d71486eb4328d77cc662d17fd7e4323a41adec6c7d45"


def preparation():
    s, meta = p.survey()
    ref = json.loads((p.HERE / "readings.json").read_text())
    p.require(
        meta["manifest_sha256"] == PIN and ref["digest"] == COV, "Changed calibration"
    )
    for k, v in meta.items():
        p.require(ref[k] == v, "Changed preparation")
    return s, ref


def records():
    s, ref = preparation()
    labels, X, P, proof = p.covariance(s)
    p.require(labels == ref["labels"] and proof["digest"] == COV, "Change in transfer")
    return [X.tolist(), P.tolist()]


def verify(data):
    p.require(
        sha256(json.dumps(data).encode()).hexdigest() == COV,
        "Different circuit returns",
    )
    return data


if __name__ == "__main__":
    print(json.dumps(verify(records())))
