"""Hold out the next payment by the same payer on two parts of one mobile route."""

import argparse
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "peer_series.py"))
W = run_path(str(HERE / "peer_window.py"))
# The first issue at 131 is normally to 170. Select one or both earlier
# exits. At 168 the option through 213 uses a previously visited contact.
TAILS = {
    "direct": (),
    "one": ((131, 168),),
    "two": ((131, 168), (168, 213)),
    "split": ((131, 96), (96, 131)),
    "three": ((131, 96), (96, 131), (168, 213)),
    "stop": ((131, 96), (96, 69), (69, 44), (44, 67), (67, 42), (42, 65),
             (65, 92), (92, 123), (123, 90), (90, 125), (125, 162), (162, 207)),
}


def acquire(trim):
    cases = {}
    for bank, reverse in S["W"]["S"]["openings"]():
        for n in range(10, 14):
            for m in range(17, 21):
                for name, settings in TAILS.items():
                    if trim:
                        if name not in ("two", "split"):
                            continue
                        settings += ((98, 133),)
                    row = S["flight"](bank, reverse, n, m, True, tail=settings,
                                      close=True, extra=trim)
                    assert cases.setdefault(f"{n}/{m}/{name}", row) == row
    seen = {h for row in cases.values() for k in ("paid", "books") for h in row[k]}
    for row in cases.values():
        for cut in row["cuts"].values():
            seen.update(cut["arms"]["original"]["price"]["books"])
    chart = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()] for u in seen}
    return dict(cases=cases, chart=chart, sink=bank.a.sink)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="Create a missing archive.")
    parser.add_argument("--trim", action="store_true", help="Shorten the return at 166.")
    args = parser.parse_args()
    if not __debug__:
        sys.exit("Enable assertions.")
    W["archive"](acquire(args.trim), "trim" if args.trim else "close", args.record)
