import json
from pathlib import Path

import pytest

from model.candidate_laws.mamenas_visser.openwave.row_22.endpoint_colour.verify import compare

HERE = Path(__file__).parent


def test_count_decoder_rejects_wrong_source_attachment():
    r = json.loads((HERE / "records.json").read_bytes())
    compare(r)
    b = next(iter(r["stations"].values()))["twist_records"]["enrolled_pin"]["5/1"]
    b["coherent/1/Y"] = b["coherent/-1/Y"]
    with pytest.raises(AssertionError):
        compare(r)


def test_fusion_preserving_centre_assignments():
    # f(even)=0; f(odd)=t must respect all four observed parity products.
    possible = [t for t in range(3)
                if all(((a*t+b*t) % 3) == ((a^b)*t % 3) for a in (0, 1) for b in (0, 1))]
    assert possible == [0]
