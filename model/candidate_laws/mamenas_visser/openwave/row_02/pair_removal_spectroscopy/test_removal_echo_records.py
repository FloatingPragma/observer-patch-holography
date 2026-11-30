"""Independently reconstruct the loaded-minus-blank removal phases from counts."""

import cmath
import gzip
import json
from math import isclose
from pathlib import Path

RECEIPT = Path(__file__).with_name("records.json.gz")


def rate(records, time, meter, orbital=None):
    def sign(context, delay):
        if orbital is None:
            x, y = records[str(context)][str(delay)][meter]
        else:
            x, y = [
                basis[orbital] for basis in records[str(context)][str(delay)][meter]
            ]
        return complex(*((pos - neg) / (pos + neg) for pos, neg in (x, y)))

    observed = sign(1, time) * sign(0, time).conjugate()
    intercept = sign(1, 0) * sign(0, 0).conjugate()
    return cmath.phase(observed * intercept.conjugate()) / time


def test_contexts_and_drift_controls():
    report = json.loads(gzip.decompress(RECEIPT.read_bytes()))
    n = report["starts_per_basis"]
    assert report["native_controls"]["changes_of_total_marked_occupation"] == 0
    assert report["native_controls"]["bright_pointer_from_dark"] == 0
    for station in report["stations"]:
        for port in station["active_station"].values():
            for arm, contexts in port["counts"].items():
                physical, _, private = report["mode_parameters"][arm]
                for context in contexts.values():
                    for bank in context.values():
                        assert all(sum(basis) == n for basis in bank["reference"])
                        for meter in ("material", "echo"):
                            assert all(
                                sum(sum(rungs) for rungs in basis) == n
                                for basis in bank[meter]
                            )
                for outcome in port["derived"][arm]:
                    t, j = outcome["dwell"], outcome["orbital"]
                    reading = rate(contexts, t, "material", j)
                    for key, meter, orbital, expected in (
                        (
                            "independent_reference",
                            "reference",
                            None,
                            physical + private,
                        ),
                        ("same_source_echo", "echo", j, physical),
                    ):
                        result = reading - rate(contexts, t, meter, orbital)
                        lo, hi = outcome[key]
                        assert isclose(result, (lo + hi) / 2, abs_tol=5e-15)
                        assert lo <= expected <= hi
