"""Scientific controls and failure behaviour of the independent replay."""

import json
import subprocess
import sys

from model.candidate_laws.reciprocal_seam.openwave.field_matter_response import verify


def test_receipt_and_distinguishing_controls():
    assert verify.verify() == (33, 8)
    arms = json.loads((verify.HERE / "receipt.json").read_text())["arms"]
    charged = 1  # First coin, port 0 takes the charged stock 5.

    def row(name, panel):
        return arms[name]["readings"][panel]["rows"][charged]

    assert row("blank", "matched")["X"] == ["1/4", "0"]
    assert row("blank", "quarter_turn")["Y"] == ["1/4", "0"]
    assert row("blank", "copied")["Y"] == ["1/8", "1/8"]
    assert row("blank", "split")["X"] == ["1/8", "1/8"]
    assert row("forward", "changed_phase")["Y"] == ["1/4", "0"]
    assert row("reversed", "changed_phase")["Y"] == ["0", "1/4"]


def test_branch_dependent_shift_can_change_reference_law():
    # Keep four distinct resolved birth records and translate only the field.
    def paths(left_word, right_word):
        return [((left_word, (stock,), (1, coin, 2)), (right_word, (stock,), (1, coin, 2)))
                for coin in (0, 1) for stock in (4, 5)]

    matched = verify.reduction(paths((0,), (0,)), (1, 0), False)
    translated = verify.reduction(paths((1,), (1,)), (1, 0), False)
    assert matched == translated
    # A branch-dependent map can change field equality and the Gram entry.
    different = verify.reduction(paths((0,), (1,)), (1, 0), False)
    assert matched["rows"][0]["X"] == ["1/4", "0"]
    assert different["rows"][0]["X"] == ["1/8", "1/8"]


def test_verifier_rejects_scientific_mutation_read_only(tmp_path):
    mutated = json.loads((verify.HERE / "receipt.json").read_text())
    # Swap the bright and dark Y outcomes on the charged quarter-turn arm.
    # This leaves normalization and every source digest unchanged.
    row = mutated["arms"]["forward"]["readings"]["quarter_turn"]["rows"][1]
    row["Y"].reverse()
    receipt = tmp_path / "receipt.json"
    payload = json.dumps(mutated)
    receipt.write_text(payload)
    result = subprocess.run(
        [sys.executable, "-B", "-m", verify.__name__, "--receipt", str(receipt)],
        check=False, capture_output=True, text=True,
    )
    assert result.returncode != 0
    assert "forward/quarter_turn: reduced outcome law differs" in result.stderr
    assert receipt.read_text() == payload
