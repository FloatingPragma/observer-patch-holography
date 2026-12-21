"""Check the first flight, matched returns and an independent phase comparison."""

import json
from math import log

from ...receipts import same


def verify():
    from . import audit, axial, bias, bound, gradient, read, word

    if not __debug__:
        raise RuntimeError("Use assertions")
    for module, fn in (
        (bound, bound.run),
        (read, read.run),
        (audit, audit.run),
        (axial, axial.collect),
        (gradient, gradient.collect),
    ):
        record = fn()
        assert same(record, json.loads(module.RECEIPT.read_text()))
        if module is read:
            high = record["high"]
            counts = {(a["q2"], a["st"]): a["totals"] for a in record["arms"]}
            assert counts[7, 1].get("to_1", 0) == 0 < counts[7, -1]["to_1"]
            assert high["log_gain"] > log(100)
            assert high["tail"] < 0.01
        elif module is bound:
            limit = record["total"]
            assert 10 * limit < record["tilted_lower"]
    choices = bias.verify()["pooled"]
    returns = word.verify()
    assert choices["log_gain"]["1"] > log(100)
    return dict(limit=limit, high=high, choices=choices, returns=returns)
