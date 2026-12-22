"""Portability and one-count sensitivity on the retained work experiment."""
import gzip
import json

import pytest

from model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row26_stationarity.native_refresh_work import __main__ as work


@pytest.mark.parametrize("change", ["roundoff", "diagnostic", "detector", "count_type", "missing", "archive"])
def test_receipt_comparison(change):
    raw = gzip.decompress(work.OUT.read_bytes())
    data = json.loads(raw)
    panel = data["stations"]["2640871"]["held_banks"]["18/29"]["reads"][0]
    counts = panel["cold_forward_material_and_reserve_count"]
    if change == "archive":
        data["archive"]["archive_source_sha256"] = ""
    elif change == "missing":
        panel.pop("cold_copied_refund_count")
    elif change == "detector":
        counts[0] -= 1
        counts[1] += 1
    elif change == "count_type":
        counts[0] = float(counts[0])
    else:
        panel["archived_readout_total_variation"] += 1e-13 if change == "roundoff" else 1e-8
    if change == "roundoff":
        work.check_receipt(json.dumps(data), raw)
    else:
        with pytest.raises(ValueError):
            work.check_receipt(json.dumps(data), raw)
