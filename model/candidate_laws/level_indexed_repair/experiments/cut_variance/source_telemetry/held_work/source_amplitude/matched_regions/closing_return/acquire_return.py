"""Continue each native union survey with an enrolled two-party reply."""

import argparse
from array import array
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SURVEY = HERE.parents[1] / "boundary_survey"
spec = spec_from_file_location("illumination", SURVEY / "acquire.py")
survey = module_from_spec(spec)
spec.loader.exec_module(survey)

MASKS = (0, 9, 1, 8)


def readout(prior, mode):
    amount = 2 if mode == "short" else 3
    bank = survey.reserve(prior, {15: amount})
    start = survey.checkpoint(bank)
    assert bank.stock[15] == bank.stock[4] == 1
    survey.advance_reserved(bank, {15: amount}, limit=0)
    survey.pay(bank, array("i", [15]) * amount)
    # Only the answering station is enabled for this step. The short control
    # runs the very same detector with one fewer unit at the caller.
    if mode != "hold" and bank.stock[4] > 1:
        survey.pay(bank, array("i", [4]))
    change = bank.stock - prior.stock
    holdings = {str(h): int(change[h]) for h in range(len(change)) if change[h]}
    assert not bank.remaining and sum(holdings.values()) == amount
    return dict(grantAt15=amount, retained=holdings, words=survey.since(bank, start))


def acquire():
    source = survey.load(survey.CUT / "nested_sources/books-202-1501.json.gz")
    surveys = survey.load(SURVEY / "books.json.gz")
    cold = survey.Settlement(
        survey.prepare(202, seed=1501, stock=4, reverse_priority=True)
    ).advance()
    rows = {}
    for mask in MASKS:
        cleared = survey.settle(
            cold, survey.grants(mask, source["sourcePairs"], "location")
        )
        assert (
            survey.since(cleared, survey.checkpoint(cold))
            == source["modes"]["location"]["runs"][str(mask)]["words"]
        )
        prior, words = survey.continue_survey(cleared, survey.A | survey.B)
        assert words == surveys[f"1501/{mask}"]["union"]
        rows[str(mask)] = {
            mode: readout(prior, mode) for mode in ("answer", "hold", "short")
        }
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(acquire(), indent=2, sort_keys=True) + "\n"
    path = HERE / "books.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print("Twelve native continuations match the deposited books.")
