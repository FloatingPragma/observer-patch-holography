from fractions import Fraction as Q
import json
from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.rates.contact.paired import (
    read as m,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.rates.contact.test_contact import (
    paths,
)


def test_paired():
    result = m.run()
    assert result == json.loads((m.HERE / "readings.json").read_bytes())
    assert len(result["face_77340"]["positive_exchanges"]) == 70
    a, b = result["codes"]
    for u, v in zip(a["stations"], b["stations"], strict=True):
        assert u["lag"][1] < 0 < v["lag"][0]
        for z in (u, v):
            d = list(map(Q, z["first"]))
            assert Q(z["dot"]) == (d[0] - d[2]) / 171 / sum(x * x for x in d)
            assert Q(z["area"]) == -d[1] / 171 / sum(x * x for x in d)


def test_rebuild_reply():
    src = [(Q(m0, 3) + n, -2 * Q(m0), w) for m0, n, w in m.pump.MIX]
    blank = [(0, 0, 1)]
    data = json.loads((m.HERE / "readings.json").read_bytes())
    lo, hi = data["write"]
    for v, corr in ((3, 0.5), (6, 0.8), (11, 1)):
        for code in data["codes"]:

            def response(s):
                return sum(
                    (
                        paths(s, -sum(word), v, corr, float(m.c.COMM))
                        - paths(s, sum(word), v, corr, float(m.c.COMM))
                    )
                    / 8
                    for word in code["positive"]
                )

            assert lo < response(src) - response(blank) < hi


def test_equal_price():
    # Exhaust all integer pairs up to the price of the two pulses.
    signals = [
        (x, y)
        for x in range(-6, 7)
        for y in range(-5, 6)
        if 6 * x * x + 10 * y * y == 256 and x + y == 4
    ]
    assert set(signals) == {m.P, m.R}
