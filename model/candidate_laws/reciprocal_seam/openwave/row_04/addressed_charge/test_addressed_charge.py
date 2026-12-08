import json

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_04.addressed_charge import check


def test_receipt_reproduces():
    assert json.loads(check.OUTPUT.read_text()) == json.loads(json.dumps(check.evaluate()))


def test_flux_and_charge_change_together():
    result = check.evaluate()['load_and_charge_conserving_rewrites_of_quiet_inputs']
    assert result['compared_flux_unchanged_and_both_charges_unchanged'] == 167
    assert result['compared_flux_changed_and_a_charge_changed'] == 38
    assert result['of_these_the_single_changes_its_line'] == 0


def test_booked_exchange_of_unequal_charges_changes_the_flux():
    # The control that the flux reading can fail to repeat: a charged and a neutral single exchanged.
    booked = swap_term(check.CHARGED, 4, 0)
    assert booked.flux == CHARGE_THIRDS[4] - CHARGE_THIRDS[check.CHARGED] == 3


def test_joint_reading_names_one_line():
    assert check.one_line() == {'load_one_lines': 5, 'charge_minus_three_lines': 2, 'joint_lines': 1}
