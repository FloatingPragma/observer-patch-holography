"""Test a direct, equal-budget control at matched final holdings."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
measure = runpy.run_path(str(HERE / "acquire.py"))
from inventory import Settlement  # noqa: E402


def clean_probe(base, loc, stock, hand, sources, parity, roster):
    # A newly prepared parked opening has no paid tickets. One optional quiet
    # native half-visit selects the other initial lane before funding the query.
    fresh = Settlement(replace(base, stock=stock.copy(), hand=hand.copy()))
    if parity:
        fresh.advance(limit=1)
    assert not fresh.credit.any() and not fresh.debit.any()
    return measure["issue"](fresh, [loc(v) for v in sources], roster)[1]


def acquire(wide, switched=False):
    original = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    earlier_pilots = measure["PARENT"]
    wells = measure["WELLS"]
    refs = measure["mount"]()[1]
    rosters = [{}, {}]
    rows = {}
    for priority, roster in enumerate(rosters):
        base, loc, ring = measure["mounting"](wide, priority)
        for short in (0, 1):
            for old_pilots in (0, 1):
                context = f"{priority}/{short}/{old_pilots}"

                def flight(mode):
                    grants = measure["launch"](ring, short, old_pilots, mode)
                    bank, pages = measure["fly"](base, loc, grants, roster)
                    assert pages == original["rows"][f"{context}/{mode}"]["flight"]
                    return bank

                blank, pair = flight("pilots"), flight("2")
                extra = [earlier_pilots["query"][18 if old_pilots else 3], wells[1]]
                assert np.all(blank.stock[[loc(v) for v in extra]] == 0)
                direct, words = measure["issue"](blank, [loc(v) for v in extra], roster)
                assert not words and np.array_equal(direct.stock, pair.stock)
                assert not pair.mask.any() and not direct.mask.any()
                differences = [
                    2 * base.names[i // 2] + i % 2
                    for i in range(base.sink)
                    if pair.hand[i] != direct.hand[i]
                ]
                cases = {}
                for setting, offset in (("long", 0), ("short", 6)):
                    batch = [*wells, refs[0][0], refs[1][offset]]
                    _, response = measure["issue"](
                        direct, [loc(v) for v in batch], roster
                    )
                    paired = original["rows"][f"{context}/2"]["queries"][setting]
                    if switched:
                        chosen = 8 * 4**202
                        assert chosen in differences and chosen in measure["chart"](
                            wells[1]
                        )
                        if priority == short == old_pilots == 0 and setting == "long":
                            receiver = str(original["receiver"])
                            candidates = []
                            calibration_roster = {}
                            for site in differences:
                                counts = []
                                for owner, alternate in (
                                    (pair, direct),
                                    (direct, pair),
                                ):
                                    hand = owner.hand.copy()
                                    hand[loc(site)] = alternate.hand[loc(site)]
                                    sample = clean_probe(
                                        base,
                                        loc,
                                        owner.stock,
                                        hand,
                                        batch,
                                        0,
                                        calibration_roster,
                                    )
                                    counts.append(
                                        sum(
                                            x >= 3
                                            for x in bytes.fromhex(sample[receiver])
                                        )
                                    )
                                if counts == [4, 3]:
                                    candidates.append(site)
                            assert len(differences) == 10 and candidates == [
                                6 * 4**202 + 1,
                                chosen,
                            ]
                        outcomes = {}
                        for name, owner, alternate in (
                            ("pair", pair, direct),
                            ("direct", direct, pair),
                        ):
                            hand = owner.hand.copy()
                            hand[loc(chosen)] = alternate.hand[loc(chosen)]
                            for parity in (0, 1):
                                outcomes[f"{name}/{parity}"] = clean_probe(
                                    base, loc, owner.stock, hand, batch, parity, roster
                                )
                        cases[setting] = outcomes
                        continue
                    fresh = {}
                    receiver = str(original["receiver"])
                    for label, bank, recorded in (
                        ("pair", pair, paired),
                        ("direct", direct, response),
                    ):
                        words_by_lane = []
                        for parity in (0, 1):
                            pages = clean_probe(
                                base, loc, bank.stock, bank.hand, batch, parity, roster
                            )
                            if parity == bank.progress[0] % 2:
                                assert pages == recorded
                            words_by_lane.append(pages.get(receiver, ""))
                        fresh[label] = words_by_lane
                    cases[setting] = dict(books=response, freshReceiver=fresh)
                rows[context] = dict(
                    deposits=extra, changedDoors=differences, queries=cases
                )
    return dict(rosters=rosters, rows=rows)


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--switch"}:
        raise SystemExit(
            "Use --switch for the changed-door study; --record saves a missing archive."
        )
    switched = "--switch" in sys.argv
    data = acquire(13, switched)
    assert data == acquire(15, switched)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("switch.json.gz" if switched else "echo.json.gz")
    if "--record" in sys.argv and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "16 equal-stock settings checked on both collars and both fresh initial lanes."
    )
