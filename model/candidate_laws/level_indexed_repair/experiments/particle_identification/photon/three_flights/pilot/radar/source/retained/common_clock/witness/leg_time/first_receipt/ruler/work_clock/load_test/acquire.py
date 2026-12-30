"""Replay the registered acknowledgement loads on the same Level 202 apparatus."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent.parent / "feedback/replies.py"))
S = OLD["S"]
MARKS = tuple(range(437, 618, 20))


def sample(marks, width, reverse):
    cuts = {}
    phase = S["chart"](OLD["F"]).index(OLD["R"])

    def snap(bank, loc, pending, accepted, reports, delay):
        n = int(bank.sent[loc[OLD["F"]], phase])
        if n in (200, 350) and n not in cuts:
            cuts[n] = {
                u: bank.words(i).tobytes()
                for u, i in loc.items()
                if bank.credit[i] + bank.debit[i]
            }
            assert bank.sent[loc[1945], S["chart"](1945).index(1950)] == 2 * n - 1

    raw = S["trial"](640, width, reverse, reply_mark=marks, checkpoint=snap)
    cropped = {
        str(u): w[len(cuts[200].get(u, b"")) :].hex()
        for u, w in cuts[350].items()
        if w != cuts[200].get(u, b"")
    }
    return raw, cropped


def acquire():
    plain, control = sample((), 2, False)
    expected = OLD["CLOCK"]["G"]["load"](HERE.parent.parent / "feedback/period.json.gz")
    assert control == {u: w * 150 for u, w in expected.items()}
    result = {}
    for count in (1, 2, 3, 10):
        raw, crop = sample(MARKS[:count], 2, False)
        assert OLD["normalize"](raw, MARKS[:count]) == plain
        assert all(
            crop[u] == w for u, w in control.items() if int(u) not in OLD["STATIONS"]
        )
        if count == 10:
            other, again = sample(MARKS, 3, True)
            assert other == raw and again == crop
        result[str(count)] = {str(u): crop[str(u)] for u in OLD["STATIONS"]}
        print(count, "restored complete books", flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    data = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "marks.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
