"""Reacquire the 250th-issue cut of the enrolled two-acknowledgement run."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def check(ruler):
    rig = run_path(str(ruler / "repeat.py"))
    feedback = ruler / "feedback"
    base = load(feedback / "source/source.json.gz")["0/vacant"]["pages"]
    changed = load(feedback / "marks.json.gz")["437/637"]
    period = load(feedback / "period.json.gz")
    expected = load(HERE / "cut250.json.gz")
    for width, reverse in ((2, False), (3, True)):
        cuts = {}

        def capture(bank, ids, *ignored):
            n = int(bank.sent[ids[62737], rig["chart"](62737).index(62742)])
            if n in (250, 251) and n not in cuts:
                cuts[n] = {
                    str(u): int(bank.credit[i] + bank.debit[i])
                    for u, i in ids.items()
                    if bank.credit[i] + bank.debit[i]
                }

        full = rig["trial"](
            640, width, reverse, reply_mark=(437, 637), checkpoint=capture
        )
        assert full == base | changed and cuts[250] == expected
        for u, w in full.items():
            assert w[2 * cuts[250].get(u, 0) : 2 * cuts[251].get(u, 0)] == period.get(
                u, ""
            )
        print(
            f"Width {width}, reverse {reverse}: cut 250, every repeating entry and all complete books match."
        )


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) > 2:
        raise SystemExit("Use assertions and optionally the ruler directory.")
    check(Path(sys.argv[1]) if len(sys.argv) == 2 else HERE.parent / "ruler")
