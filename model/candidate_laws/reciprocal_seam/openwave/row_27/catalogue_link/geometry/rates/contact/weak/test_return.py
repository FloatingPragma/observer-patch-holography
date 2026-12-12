"""Check the uniform analytic envelope on individual calculated returns."""

import json
from fractions import Fraction as Q
from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.rates.contact.weak import (
    read as m,
)


def test_return():
    doc = m.run()
    assert doc == json.loads((m.HERE / "readings.json").read_text())
    for line in doc["intervals"]:
        w = m.weak.WORDS[line["waits"]]
        for age in (3, 8, 13):
            readings, change = m.contact.predicted(m.weak.signals(w, age))
            low, high = line["returned_component_atto"]
            assert low < change * 10**18 / 171 < high
            # Include the parent's 1e-16 printing allowance.
            lo, hi = line["second_exchange_drop_ppt"]
            a, b = readings["exchange_change"]
            assert lo - 0.001 < -b * 1e12 < -a * 1e12 < hi + 0.001
            assert m.weak.energy_proof(w) == Q(line["energy"])
