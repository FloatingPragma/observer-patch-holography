"""Calculate the charge record panel and the independent stationary work readings."""

import argparse
import json

import numpy as np

from .....openwave.row_27 import visitor_balance
from . import geometry, native, reader, scale


def run(audit=False):
    lower, colour = native.launch(5), native.launch(1)
    sheet = native.guide.registration()["1235"]
    balance = visitor_balance.report()
    path = balance["entries"]["1235"]["3"]
    if path["visitor"] != sheet[1][3, 0][0] or path["price_numerator"] != 14:
        raise ValueError("Check matched exterior")
    results = dict(manifest=balance["manifest"], priority=balance["priority"],
                   holders=sheet[0], exterior=path,
                   early={v.stock: native.early(v) for v in (lower, colour)},
                   stationary={v.stock: native.lowest(v) for v in (lower, colour)},
                   timing=reader.experiment(lower, colour), scale=scale.compare(lower),
                   geometry=geometry.report(balance))
    if audit:
        from . import certificate
        results["audit"] = certificate.audit()
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true", help="repeat the interval calculations")
    args = parser.parse_args()
    print(json.dumps(run(args.audit), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
