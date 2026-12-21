"""Compare actual simultaneous brackets against the precomputed certificate."""

import gzip
import json
import numpy as np

from ....unison_reply import packet
from . import collect, geometry, predict

OUT = predict.HERE / "score.json"


def report():
    pins = json.loads(predict.FILE.read_bytes())
    forecast = json.loads(json.dumps(predict.report()))
    expected = np.array(pins.pop("thresholds"))
    calculated = np.array(forecast.pop("thresholds"))
    if (
        pins != forecast
        or calculated.shape != expected.shape
        or not np.allclose(expected, calculated, rtol=0, atol=1e-12)
    ):
        raise ValueError("forecast changed")
    limits = collect.read()
    lo, hi = limits.transpose(2, 0, 1)
    if (
        np.any(expected < lo - 1e-9)
        or np.any(expected > hi + 1e-9)
        or np.any(lo[1:] <= hi[0] + 2e-9)
    ):
        raise ValueError("forecast or sensitivity failed")
    slack = hi[0] + 2**-collect.STEPS + 2e-9 - expected[0]
    maximum = slack / predict.SLOPE
    if not np.all(maximum < geometry.EPS):
        raise ValueError("weak bound")
    cases = json.loads(gzip.decompress(collect.BOOK.read_bytes()))["cases"]
    return dict(
        receipt=packet.digest(collect.BOOK),
        cases=len(cases),
        writes=sum(r["info"]["passes"] for r in cases),
        receivers=sum(len(r["seals"]) for r in cases),
        distinct=len({r["full"] for r in cases}),
        measured=limits.tolist(),
        forecast=expected.tolist(),
        upper_on_short_arm=maximum.tolist(),
        geometry=geometry.report(),
    )


if __name__ == "__main__":
    r = report()
    print({k: v for k, v in r.items() if k != "geometry"})
    OUT.write_text(json.dumps(r, indent=2, allow_nan=False) + "\n")
