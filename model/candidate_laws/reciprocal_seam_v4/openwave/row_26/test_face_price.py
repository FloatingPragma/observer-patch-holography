import json
from fractions import Fraction as F

from . import face_price as f


def test_gain_cancellation_and_missing_sign():
    data = f.report()
    assert data == json.loads(f.OUT.read_text())
    assert data["entries"] == 910 and data["joint"] == 80
    assert data["reserved"] == {"CD": "1/2", "DL": "-8/9"}
    # A different gain and offset on each charged contact. Subtract the
    # corresponding blank or immediately preceding report before fitting.
    observed = {}
    for i, (s, (d, z)) in enumerate(data["calibration"].items()):

        def meter(value, index=i):
            return (index - 7) * value + (index + 1) ** 2

        observed[s] = meter(d) - meter(0), meter(F(z)) - meter(0)
    cols = f.incidence()
    first = f.infer(cols, observed)
    assert list(map(str, first)) == data["coefficients"]
    # A wrong relative sign leaves all self calibrations alone.
    cols["BK"] = [-x for x in cols["BK"]]
    assert f.infer(cols, observed) == first
    assert f.direct()["BK DL"]["BK"] == F(-4, 9)
    wrong = -4 * sum(
        r * (r + v) * w for r, v, w in zip(cols["BK"], cols["DL"], first, strict=True)
    )
    assert wrong == F(-4, 3)
