"""Changes to written amplitudes and to directional work readings must change the certificate."""
import json
from pathlib import Path

import numpy as np
import pytest

from tools.strict_json import DuplicateKeyError
from model.candidate_laws.reciprocal_seam.openwave import receipts
from model.candidate_laws.reciprocal_seam.openwave.row_02 import balance_laws as balance


def test_native_balance_and_readout():
    receipt = Path(balance.__file__).with_name("balance-laws.json")
    result = json.loads(receipt.read_text(encoding="utf-8"))
    assert balance.run() == result
    menu = result["written_work_prediction"]
    # Quiet left-to-right cost 3, forward strict cost 4: reverse strict cost = -2.
    predicted = np.asarray(menu["coefficients_on_calibration_readings"]) @ [3, 4]
    assert dict(zip(map(tuple, menu["readings_coin_contrast"]), predicted, strict=True)) == {
        (0, -2): -2, (0, -1): 0, (0, 0): 0, (0, 1): 3, (0, 2): 4,
        (1, -2): -2, (1, -1): -3, (1, 0): 0, (1, 1): 0, (1, 2): 4,
    }


def test_phase_blind_input_audit_misses_triplet():
    blocks = balance.write_blocks()
    # Reverse the relative sign at one strict input on both coins. Squared amplitudes,
    # normalization, contrast, the coin probabilities and every sharp load are identical.
    for coin in (0, 1):
        transposed = balance.ORDER.index((balance.WEAK_DOWN, balance.WEAK_UP))
        column = balance.ORDER.index((balance.DOUBLE, balance.VACANT))
        assert blocks[coin, 2][transposed, column] == -1
        blocks[coin, 2][transposed, column] = 1
    with pytest.raises(ValueError, match="balance fails"):
        balance.classify(blocks)


def test_wrong_moving_coin_rejects_spatial_prices():
    blocks = balance.write_blocks()
    blocks[0, 1], blocks[1, 1] = blocks[1, 1], blocks[0, 1]
    with pytest.raises(ValueError, match="balance fails"):
        balance.classify(blocks)


def test_receipt_counts_and_source_identifiers_keep_their_types(tmp_path) -> None:
    receipt = tmp_path / "receipt.json"
    expected = {"source": 0, "counts": [1, 0]}
    receipt.write_text('{"counts": [1, 0], "source": 0}')
    assert receipts.matches(receipt, expected)
    for changed in ('{"source":false,"counts":[1,0]}', '{"source":0,"counts":[1.0,0]}'):
        receipt.write_text(changed)
        assert not receipts.matches(receipt, expected)
    receipt.write_text('{"source":42,"counts":[1,0],"source":0}')
    with pytest.raises(DuplicateKeyError):
        receipts.matches(receipt, expected)
