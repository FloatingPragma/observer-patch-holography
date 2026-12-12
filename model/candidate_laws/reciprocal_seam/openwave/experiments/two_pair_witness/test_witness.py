"""Focused regressions for the fixed witness and receipt evidence."""
from copy import deepcopy
import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))  # sibling modules are imported by bare name
from study import diagnostics, fixtures  # noqa: E402
from verify import check_replay_table, coefficients, control_draw, count_score, digest  # noqa: E402

HERE = Path(__file__).resolve().parent
PROTOCOL = json.loads((HERE / "protocol.json").read_bytes())
HASH = digest(HERE / "protocol.json")


def test_quadrature_sign_and_supplied_fixtures():
    ket = np.array([1, 0, -1j, 0]) / np.sqrt(2)
    rows = diagnostics(np.outer(ket, ket.conj()), PROTOCOL)["expected_settings"]
    assert rows["QZ"] == pytest.approx([1, 0, 0, 0])
    assert rows["XZ"] == pytest.approx([.5, 0, .5, 0])
    assert fixtures(PROTOCOL)["Bell"]["ppt_min"] == pytest.approx(-.5)
    assert float(sum(abs(x) for k, x in coefficients(PROTOCOL).items() if k != "II")) == pytest.approx(1.14820274838)


def test_pilot_mutations_and_full_cohort_anchor():
    receipt = HERE / "receipt.json"
    if not receipt.exists():
        pytest.skip("Final receipt is deposited after the protocol freeze")
    pilot = json.loads(receipt.read_bytes())["pilot"]["3"]
    expected = pilot["reference"]["expected_settings"]
    assert pilot["reference"]["w"] == pytest.approx(-.05934274769, abs=5e-11)
    assert pilot["mutual_off"]["w"] == pytest.approx(.05007294852, abs=5e-11)
    with pytest.raises(ValueError, match="differ from replay"):
        check_replay_table(pilot["alone_reference"]["expected_settings"], expected)
    altered = deepcopy(expected)
    row = altered["QX"]
    altered["QX"] = row[2:] + row[:2]
    with pytest.raises(ValueError, match="differ from replay"):
        check_replay_table(altered, expected)


def test_count_complement_digest_and_loss():
    rows = {key: [.31, .19, .23, .27] for key in PROTOCOL["counts"]["settings"]}
    record = control_draw(PROTOCOL, rows, HASH)
    result = count_score(PROTOCOL, record, HASH)
    assert result["statistical_allowance"] == pytest.approx(.01794781, abs=5e-9)
    with pytest.raises(ValueError, match="digest"):
        count_score(PROTOCOL, record | {"protocol_sha256": "bad"}, HASH)
    bad = deepcopy(record)
    bad["rows"]["XX"]["counts"].pop()
    with pytest.raises(ValueError, match="complement"):
        count_score(PROTOCOL, bad, HASH)
    lossy = deepcopy(record)
    lossy["rows"]["XX"]["counts"][0] -= 1
    lossy["rows"]["XX"]["refused"] += 1
    loss = count_score(PROTOCOL, lossy, HASH)
    assert loss["worst_case_loss"] > 0
    assert loss["ideal_upper"] >= result["ideal_upper"]
