"""Test the held circuit with each seller starting its assay on its own notebook."""

import gzip
import json
from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
FORECAST = json.loads((HERE / "forecast.json").read_text())


def local_triggers():
    prediction = LAB["F"]
    mesh, source, buyer = prediction["opening"](202)
    _, stock, hands, _ = prediction["loading"](mesh, source, buyer, 653)
    path = prediction["prediction"](mesh, buyer, stock, hands)
    count = Counter()
    triggers = []
    for u, v in pairwise(path):
        count[u] += 1
        count[v] += 1
        if v == 419:
            triggers.append([count[seller] for seller in FORECAST["faces"][0]])
    return triggers


def run():
    data = json.loads(gzip.decompress((HERE / "sales.json.gz").read_bytes()))
    cuts = data["cases"]["653"]["cuts"]
    for i, counts in enumerate(local_triggers(), 1):
        for seller, entries in zip(FORECAST["faces"][0], counts, strict=True):
            bank, _, _ = LAB["prepared"](202, 653)
            start = int(bank.debit[seller] + bank.credit[seller])
            while int(bank.debit[seller] + bank.credit[seller]) - start < entries:
                assert not bank.settled
                bank.advance(limit=1)
            assert int(bank.debit[seller] + bank.credit[seller]) - start == entries
            bid = LAB["buy"](bank, seller, 6)
            assert bid == cuts[f"receipt_{i}"]["sales"][str(seller)]
        print(
            "419 receipt", i, "six local entry counts", counts, "all sale books agree"
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
