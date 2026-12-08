from fractions import Fraction
import json

from model.candidate_laws.reciprocal_seam.openwave.row_04.transport import census


def start(*stocks):
    return {(tuple(stocks), (0, 0), ((), ())): Fraction(1)}


def test_receipt_reproduces():
    assert json.loads(census.OUTPUT.read_text()) == json.loads(json.dumps(census.evaluate()))


def test_exchange_in_place_of_the_service_moves_the_single():
    # The control that the home reading can fail: the changed rule exchanges where the service is quiet.
    served, _, strict = census.step(start(census.CHARGED, census.VACANT, census.VACANT), ('service', 0))
    exchanged, _, _ = census.step(start(census.CHARGED, census.VACANT, census.VACANT), ('exchange', 0))
    assert not strict and all(stocks[0] == census.CHARGED for stocks, _, _ in served)
    assert all(stocks[0] != census.CHARGED and stocks[1] == census.CHARGED for stocks, _, _ in exchanged)


def test_the_same_service_removes_a_double_beside_a_vacancy():
    served, _, strict = census.step(start(census.DOUBLE, census.VACANT, census.CHARGED), ('service', 0))
    assert strict and len(served) == 4
    assert sum(value ** 2 for value in served.values()) == 1
    assert all(census.DOUBLE not in stocks and census.VACANT not in stocks and stocks[2] == census.CHARGED
               for stocks, _, _ in served)


def test_word_census_covers_every_run():
    words = census.word_census()
    assert words['runs'] == words['single_whole_at_its_booked_address'] == 50127
    assert words['runs_that_move_the_single'] > 0 and words['runs_with_a_strict_write'] > 0
