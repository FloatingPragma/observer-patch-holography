"""A fixed receiver identifies one of two trained histories from new measurements."""

import json

import numpy as np

from . import fresh, packet
from .run import BASE, CASES, HERE, s

TEST = HERE / "detector"


def features(row, prefix):
    # No contact columns, close reports or stopping labels in the feature vector.
    lo, hi, rings = [row[prefix + k] for k in ("lo", "hi", "rate")]
    return np.column_stack([(lo + hi) / 2, rings.reshape(len(lo), 12)])


def score(templates, observations):
    a, b = templates
    d = b - a
    n = float(np.linalg.norm(d))
    if n < 1.0e-9:
        return dict(distance=n, resolved=False)
    z = [float(np.sum((y - (a + b) / 2) * d) / (np.sqrt(6) * n)) for y in observations]
    return dict(
        distance=n,
        expected=float(n / (2 * np.sqrt(6))),
        scores=z,
        resolved=z[0] < -5 and z[1] > 5,
    )


def windows(a, b, write, deadline):
    m = 443
    changed = np.flatnonzero(
        (a["alab"][:m] != b["alab"][:m]).any(1)
        | (a["aword"][:m] != b["aword"][:m]).any(1)
    )
    return {str(d): deadline + d for d in (0, 24, 64, 128, 256)} | dict(
        final=m, before_contacts=int(changed[0]) if len(changed) else m
    )


def read(test=TEST, view=packet.VIEW):
    data, cases = packet.load(view)
    manifest = test / "manifest.json"
    meta = json.loads(manifest.read_bytes())
    if any(meta[k] != v for k, v in fresh.meta(view).items() if k != "numpy") or set(
        meta["cases"]
    ) != set(fresh.design(None, None)):
        raise ValueError("detector settings changed")
    result = dict(manifest=s.digest(manifest), training=s.digest(view / "hashes.json"))
    for k, (write, stream) in fresh.SETTINGS.items():
        train = [data["base"], data[k]]
        observations = []
        for i in range(2):
            name = f"{k}-{i}"
            path = test / (name + ".npz")
            case = meta["cases"][name]
            training = BASE + ("-" + k if i else "")
            seals = case["seals"]
            if (
                (case["stream"], case["write"], case["file"], case["training"])
                != (stream + i, write, s.digest(path), training)
                or [r["receiver"] for r in seals] != [0, 1279]
                or seals[0]["active_sha256"] != seals[1]["active_sha256"]
                or case["writes"] != len(train[i]["alo"])
            ):
                raise ValueError("unverified detector sample")
            with np.load(path) as a:
                obs = features(a, "")
            if len(obs) != case["writes"] - write:
                raise ValueError("wrong detector window")
            observations.append(obs)
        templates = [features(z, "a")[write:] for z in train]
        result[k] = {}
        for label, end in windows(*train, write, CASES[k][-1]).items():
            if not write <= end <= 443:
                raise ValueError("bad stop")
            n = end - write
            result[k][label] = dict(
                last=end,
                **score([y[:n] for y in templates], [y[:n] for y in observations]),
            )
    return result


if __name__ == "__main__":
    print(json.dumps(read(), indent=1))
