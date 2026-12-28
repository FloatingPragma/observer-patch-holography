"""Release the full union survey's residual balances through native payment service."""

from argparse import ArgumentParser
from array import array
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations
import gzip
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = spec_from_file_location(
    "illumination", HERE.parents[1] / "boundary_survey/acquire.py"
)
survey = module_from_spec(spec)
spec.loader.exec_module(survey)
MASKS = {1500: (6, 15, 7, 14), 1501: (0, 9, 1, 8)}


def serial(prior):
    bank = survey.reserve(prior, {})
    near, hand = bank.near.tolist(), bank.hand.tolist()
    actions = array("i")
    for home in np.flatnonzero(bank.a.active):
        for _ in range(int(prior.stock[home]) - 1):
            h = int(home)
            while h != bank.a.sink:
                actions.append(h)
                side = hand[h]
                hand[h] = (side + 1) % 3
                h = near[h][side]
    survey.pay(bank, actions)
    return bank


def report(prior, mode):
    # The two absolute credit readings are reached in the ordinary 1501
    # survey clearance. The caller supplies no source label to this detector.
    local = [int(w) & 7 for w in prior.words(51) if (int(w) & 7) >= 3]
    first = int(prior.priority[51, local[1754 - 1] - 3])
    second = int(prior.priority[51, local[1777 - 1] - 3])
    answer = (first == 72) == (second == 30)
    if mode == "invert":
        answer = not answer
    bank = survey.reserve(prior, {51: 6, 47: 6})
    start = survey.checkpoint(bank)
    survey.advance_reserved(bank, {51: 6, 47: 6}, limit=0)
    turns = 0 if mode == "silent" else 1 + int(answer)
    survey.pay(bank, array("i", [51] * (3 * turns)))
    survey.pay(bank, array("i", [47] * 6))
    assert not bank.remaining and bank.stock.sum() - prior.stock.sum() == 12
    return survey.since(bank, start)


def registers(prior):
    return {
        name: getattr(prior, name)[prior.a.active].copy()
        for name in (
            "hand",
            "stock",
            "mask",
            "page",
            "known",
            "credit",
            "debit",
            "sent",
        )
    }


def summarize(registers_by_mask, active):
    result = {}
    for name in next(iter(registers_by_mask.values())):
        pairs = {}
        for a, b in combinations(registers_by_mask, 2):
            left, right = registers_by_mask[a][name], registers_by_mask[b][name]
            changed = (left != right).reshape(len(active), -1).any(axis=1)
            pairs[f"{a}/{b}"] = list(map(int, active[changed]))
        result[name] = pairs
    return result


def run():
    archives = survey.load(HERE.parents[1] / "boundary_survey/books.json.gz")
    result = {}
    for opening, masks in MASKS.items():
        source = survey.load(
            survey.CUT
            / ("nested_sources" if opening == 1501 else "")
            / f"books-202-{opening}.json.gz"
        )
        cold = survey.Settlement(
            survey.prepare(202, seed=opening, stock=4, reverse_priority=True)
        ).advance()
        rows, fields = {}, {}
        for mask in range(16) if opening == 1501 else masks:
            cleared = survey.settle(
                cold, survey.grants(mask, source["sourcePairs"], "location")
            )
            assert (
                survey.since(cleared, survey.checkpoint(cold))
                == source["modes"]["location"]["runs"][str(mask)]["words"]
            )
            prior, prefix = survey.continue_survey(cleared, survey.A | survey.B)
            assert (
                prefix == archives[f"{opening}/{mask}"]["union"] and not prior.remaining
            )
            start = survey.checkpoint(prior)
            normal = survey.reserve(prior, {}).advance()
            if mask not in masks:
                rows[str(mask)] = {"ordinary": survey.since(normal, start)}
                continue
            fields[mask] = registers(prior)
            ordered = serial(prior)
            for name in ("stock", "hand", "sent", "credit", "debit"):
                assert np.array_equal(getattr(normal, name), getattr(ordered, name))
            assert normal.settled and (normal.stock[prior.a.active] == 1).all()
            rows[str(mask)] = {
                name: survey.since(bank, start)
                for name, bank in (("ordinary", normal), ("serial", ordered))
            }
            if opening == 1501:
                rows[str(mask)]["reports"] = {
                    mode: report(normal, mode) for mode in ("truth", "invert", "silent")
                }
        result[str(opening)] = dict(
            runs=rows,
            differingSites=summarize(
                {m: fields[m] for m in masks}, np.flatnonzero(cold.a.active)
            ),
        )
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    data = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print(
        "Twenty-eight clearings, twelve reports and terminal register comparisons verified."
    )
