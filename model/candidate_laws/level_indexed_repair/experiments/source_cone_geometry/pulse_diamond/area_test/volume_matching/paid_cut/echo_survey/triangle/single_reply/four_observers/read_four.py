"""Verify all twelve directed enquiries against each emitted word on both settings."""

import argparse
import json
from itertools import permutations
from pathlib import Path
from importlib.util import module_from_spec, spec_from_file_location

HERE = Path(__file__).resolve().parent
spec = spec_from_file_location("single_reply_reader", HERE.parent / "verify.py")
reader = module_from_spec(spec)
spec.loader.exec_module(reader)
ANCHORS, CUT = reader.ANCHORS, reader.CUT
after_source, book, incidence, load, read = (
    reader.after_source,
    reader.book,
    reader.incidence,
    reader.load,
    reader.read,
)

FOUR = {**ANCHORS, 564: (491, 2, 652)}


def run():
    source = load(CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): rec for h, rec in source["sites"].items()}
    earlier = load(HERE.parent / "signals.json.gz")
    fourth = load(HERE / "signals.json.gz")
    out = {}
    for setting in (10, 11):
        state = after_source(
            sites, book(source["modes"]["location"]["runs"][str(setting)]["words"])
        )
        blank = book(fourth[f"{setting}/blank"]["words"])
        assert blank == book(earlier[f"{setting}/blank"]["words"])
        assert all(v < 8 for row in blank.values() for v in row)
        parts = incidence(state, blank)
        homes = {}
        for i, r in enumerate(parts[0]):
            homes.setdefault(r[0], []).append(i)
        primary = parts[0][parts[4][FOUR[564]]]
        assert primary[:3] == (564, 3976, 1987)
        single = {}
        for caller, peer in permutations(FOUR, 2):
            key = f"{setting}/{caller}/{peer}"
            trial = (fourth if 564 in (caller, peer) else earlier)[key]
            words = book(trial["words"])
            assert words.keys() == blank.keys()
            assert all(
                bytes(w & 7 for w in row) == blank[h] for h, row in words.items()
            )
            single[caller, peer] = words
            data = read(parts, homes, trial, caller, peer, words, FOUR)
            out[key] = {
                k: data[k]
                for k in (
                    "requestIssue",
                    "requestReceipt",
                    "replyIssue",
                    "returnReceipt",
                    "replyWait",
                )
            }
        for caller in FOUR:
            joint = book(fourth[f"{setting}/{caller}/together"]["words"])
            assert joint.keys() == blank.keys()
            totals = {}
            for h, row in joint.items():
                expected = bytearray(blank[h])
                for i, peer in enumerate(sorted(FOUR)):
                    if caller == peer:
                        continue
                    ref = single[caller, peer][h]
                    assert len(ref) == len(row)
                    for n, value in enumerate(ref):
                        expected[n] |= (value & 8) | ((value & 16) << i)
                    if h == caller:
                        return_row = out[f"{setting}/{caller}/{peer}"]["returnReceipt"]
                        receive = next(
                            n
                            for n, value in enumerate(row)
                            if value & 7 >= 3 and (value >> 3) & (2 << i)
                        )
                        rec = parts[0][homes[h][receive]]
                        assert rec[1:3] == (return_row["entry"], return_row["credit"])
                        assert list(rec[4]) == list(return_row["ticket"])
                        totals[peer] = (rec[1], rec[2], rec[4], row[receive] >> 3)
                assert row == expected
            out[f"{setting}/{caller}/together"] = totals
    for h in FOUR:
        assert out[f"10/{h}/together"] == out[f"11/{h}/together"]
    for h, k in permutations(FOUR, 2):
        assert out[f"10/{h}/{k}"] == out[f"11/{h}/{k}"]
    return out


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    value = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    dest = HERE / "records.json"
    if args.record:
        dest.write_text(value)
    assert dest.read_text() == value
