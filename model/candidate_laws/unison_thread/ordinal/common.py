"""After the frozen comparison, exclude any common quintet by exact order inequalities."""

import json
import numpy as np
from . import flat, projection, transfer

HERE = transfer.HERE


def report():
    base = json.loads((HERE / "flat.json").read_bytes())["cases"]
    actual = np.load(HERE / "times.npy", allow_pickle=False)
    homes = np.setdiff1d(np.arange(1280), transfer.TARGETS)
    checks = []
    for (name, t), data in zip(transfer.CHOICES, actual, strict=True):
        (case,) = [v for v in base if v["table"] == name and v["label"] == t]
        if case["centers"] != transfer.TARGETS or data.min() < 0:
            raise ValueError("different targets or missing time")
        earlier = case["witnesses"]
        addresses = [("phase", x["source"]) for x in earlier] + [
            ("confirm", int(i)) for i in homes
        ]
        rows = np.vstack(([x["readings"] for x in earlier], data))
        index = np.arange(len(rows))
        mixed = projection.exclusions(rows, index)
        if mixed is None:
            raise ValueError("no complete certificate")
        direct = flat.splits(rows, index)
        for w in direct + [c for e in mixed for c in e["checks"]]:
            w["opening"], w["source"] = addresses[w["source"]]
        checks.append(dict(table=name, label=t, direct=direct, mixed=mixed))
    return dict(
        base=transfer.read.run.booking.digest(HERE / "flat.json"),
        transfer=transfer.read.run.booking.digest(HERE / "times.json"),
        checks=checks,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
