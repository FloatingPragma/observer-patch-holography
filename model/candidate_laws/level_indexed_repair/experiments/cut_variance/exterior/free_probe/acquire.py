"""Settle the selected one-unit flights and retain their complete local payments."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from survey import CASES, archive  # noqa: E402

sys.path.insert(0, str(HERE.parents[1]))
from acquire import Settlement, grants, paid_words, prepare, settle  # noqa: E402


def acquire(seed, selections, directions):
    data = archive(seed)
    bank = Settlement(prepare(202, seed=seed, stock=4, reverse_priority=True)).advance()
    assert (bank.stock[bank.a.active] == 1).all()
    trials = {}
    for case, (mode, *masks) in CASES.items():
        rows = {}
        trials[case] = rows
        launchers = set(selections[case]["selected"].values())
        if case == "addition":
            launchers.update(v["launcher"] for v in directions["hopExamples"].values())
        for mask in masks:
            clear = settle(bank, grants(mask, data["sourcePairs"], mode))
            assert (
                paid_words(bank, clear)
                == data["modes"][mode]["runs"][str(mask)]["words"]
            )
            rows[str(mask)] = {
                str(h): paid_words(clear, settle(clear, [h])) for h in sorted(launchers)
            }
        if case == "addition":
            # Exchange the roles of the two independently released units.
            rows["probeFirst"] = {}
            for h in sorted(launchers):
                probe = settle(bank, [h])
                reverse = settle(probe, [0])
                rows["probeFirst"][str(h)] = paid_words(probe, reverse)
    print(
        f"Recorded both source contrasts and exchanged releases on {seed}.", flush=True
    )
    return trials


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification needs assertions")
    selected = json.loads((HERE / "forecasts.json").read_text())
    directions = json.loads((HERE / "directions.json").read_text())
    result = {s: acquire(int(s), rows, directions[s]) for s, rows in selected.items()}
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "flights.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert raw == gzip.decompress(dest.read_bytes())


if __name__ == "__main__":
    main()
