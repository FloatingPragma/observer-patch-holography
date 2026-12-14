"""Check inferred spectra, support, first derivatives and controls on both launches."""

import json
from math import pi, sqrt, log
import numpy as np
from . import opposite as o

DATA = json.loads(o.OUT.read_text())


def test_check_columns():
    assert DATA == o.read()


def test_no_universal_gain_on_conserved_record():
    for row, reference, signed in zip(
        DATA["cases"], (0.30859132521, 0.45092983109), (-1, 1), strict=True
    ):
        u = DATA["unit"]
        p = row["yes"] / u
        v = p * (1 - p)
        d = sqrt(1 - 3 * v)
        assert abs(v / d * log((1 + d) / (1 - d)) - reference) < 1e-10
        sharp = row["variations"][0]["trials"][0]["sharp"]
        for spec in row["variations"]:
            trials = spec["trials"]
            sign = spec["direction"]
            for x, test in zip(DATA["t"], trials, strict=True):
                assert max(abs(np.array(sharp) - test["sharp"])) <= 1
                spectrum = []
                for r in (0.5 + x, 0.5 + sign * x):
                    disc = sqrt(1 - 4 * v * r * (2 - r))
                    spectrum.extend([(1 + disc) / 4, (1 - disc) / 4])
                assert min(spectrum) > 0.02
                assert (
                    max(
                        abs(
                            np.array(sorted(spectrum))
                            - np.array(test["eigenvalues"]) / u
                        )
                    )
                    < 2e-12
                )
                assert (
                    abs(sum(y * log(y) for y in spectrum) + test["entropy"] / u) < 4e-12
                )
                odd = 0.25 + v * (0.75 - x * x + (x if sign == 1 else 0)) / 2
                assert abs(odd - test["mutual_odd"] / u) < 2e-12
            minus, centre, plus = trials
            slope = pi * (plus["odd"] - minus["odd"]) / u
            assert abs(slope - spec["work_slope"] / u) < 5e-12
            assert abs(plus["odd"] + minus["odd"] - 2 * centre["odd"]) <= 2
            if sign == -1:
                assert minus["eigenvalues"] == plus["eigenvalues"]
                assert slope * signed > 0.097
            else:
                assert plus["mutual_odd"] - minus["mutual_odd"] > 0.027 * u
                assert slope > 0.005
