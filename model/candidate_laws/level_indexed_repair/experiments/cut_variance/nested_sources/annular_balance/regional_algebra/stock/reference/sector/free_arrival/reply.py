"""Deliver the observed incidence door on the ordinary free return to home 25."""

from argparse import ArgumentParser
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
CUT = next(p for p in HERE.parents if p.name == "cut_variance")
CALLER, TARGET, LAUNCH = 25, 19, 7


def marked_return(law, bank, wire):
    trial = law["reserve"](bank, [CALLER])
    target_credit = int(bank.credit[TARGET])
    law["advance_reserved"](trial, [CALLER], limit=0)
    door = None
    while not trial.settled:
        law["advance_reserved"](trial, limit=1)
        if door is None and trial.credit[TARGET] > target_credit:
            incoming = int(trial.words(TARGET)[-1])
            slot = (incoming & 7) - 3
            assert 0 <= slot < 3 and trial.stock[TARGET] == 2
            payer = trial.priority[TARGET, slot]
            door = trial.near[TARGET].tolist().index(payer)
            if wire is not None:
                trial.mask[TARGET] |= 1 << wire[door]
    return law["paid_words"](bank, trial), door


def run():
    law = run_path(str(CUT / "acquire.py"))
    opening = law["prepare"](202, seed=1525, stock=4, reverse_priority=True)
    # The laboratory reserves the three low payload bits for one incidence report.
    start = law["Settlement"](
        replace(opening, mask=opening.mask & np.uint8(24))
    ).advance()
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))[
        "sources"
    ]
    result = {}
    for source in (9, 4, 6):
        base = law["settle"](start, [3, source])
        for _ in range(LAUNCH - 1):
            base = law["settle"](base, [CALLER])
        previous = int(base.credit[CALLER])
        raw = archive[str(source)]["trials"][str(CALLER)][LAUNCH - 1]
        result[str(source)] = {}
        for name, wire in [
            ("report", (0, 1, 2)),
            ("cycle", (1, 2, 0)),
            ("silent", None),
        ]:
            words, door = marked_return(law, base, wire)
            # Bit registration must preserve every old local issue, receipt and
            # the two payload bits that the laboratory did not reserve.
            assert words.keys() == raw.keys()
            for h, new in words.items():
                assert [w & 199 for w in bytes.fromhex(new)] == [
                    w & 199 for w in bytes.fromhex(raw[h])
                ]
            tickets = bytes.fromhex(words[str(CALLER)])
            assert not (tickets[0] & 7 >= 3) and not tickets[0] >> 3 & 7
            date = previous
            reply = None
            for w in tickets:
                if w & 7 >= 3:
                    date += 1
                    if w >> 3 & 7:
                        assert (
                            wire is not None
                            and door is not None
                            and w >> 3 & 7 == 1 << wire[door]
                        )
                        reply = [date, wire.index((w >> 3 & 7).bit_length() - 1)]
                        break
            result[str(source)][name] = dict(
                start=previous,
                observedDoor=door,
                reply=reply,
                caller=words[str(CALLER)],
                target=words.get(str(TARGET), ""),
            )
        assert (
            result[str(source)]["report"]["reply"]
            == result[str(source)]["cycle"]["reply"]
        )
        assert result[str(source)]["silent"]["reply"] is None
    assert result["9"]["report"]["reply"] == [1950, 2]
    assert result["6"]["report"]["reply"] == [1949, 0]
    return result


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    data = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    path = HERE / "replies.json"
    if args.record:
        path.write_text(data)
    assert path.read_text() == data
    print(data)
