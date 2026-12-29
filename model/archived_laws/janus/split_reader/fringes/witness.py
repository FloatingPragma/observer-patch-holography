"""What the ordinary author's repeat outcomes limit in a random-interval alternative."""

import json
from math import asin, cos, expm1, log, sqrt

from .read import HERE, report

A = log((5+sqrt(5))/2)
B = log((3+sqrt(5))/2)
ALIAS = 19.558


def limits(data):
    for sector, rate in ((2, A), (4, B)):
        same = sum(n for i, _, k, _, n in data["rows"] if i == sector and k == 0)
        flipped = sum(n for i, _, k, _, n in data["rows"] if i == sector and k == 6)
        if flipped or not same:
            raise ValueError(f"Zero-error interval inapplicable at {sector}: {same=}, {flipped=}")
        deficit = -2.5*expm1(-log(40)/same)
        yield same, deficit, 2*asin(sqrt(deficit/2))/rate, 1-cos(ALIAS*rate)


if __name__ == "__main__":
    for row in report(json.loads((HERE/"results.json").read_text())):
        print(*row)
    repeats = list(limits(json.loads((HERE/"repeat.json").read_text())))
    for row in repeats:
        print(*row)
    print("Band probability at most", 32/21*sum(row[1] for row in repeats))
