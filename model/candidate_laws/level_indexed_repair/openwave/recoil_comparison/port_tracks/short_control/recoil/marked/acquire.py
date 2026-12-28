"""Deliver marked first-pair originals on the crossed flights; score the second receiver."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
assay = runpy.run_path(str(HERE.parent / "acquire.py"))
at = assay["at"]
from engine import PAIRS, Settlement  # noqa: E402

LABELS = {"ordered": (2, 4), "swapped": (4, 2), "same": (2, 2)}


def pages(bank, site):
    out = []
    for (i, j), stamp in zip(PAIRS, bank.page[site], strict=True):
        if stamp:
            tick, writer = divmod(int(stamp), 1 << 32)
            out.append([i, j, writer - 1, tick])
    return out


def collect():
    result = {}
    for key, rev in (("standard", False), ("reversed", True)):
        base = assay["mount"](rev).a
        stock, hand = base.stock.copy(), base.hand.copy()
        stock[4687] = 0
        hand[4684] = list(base.near[4684]).index(4687)
        roster, exposures = {}, {}
        for label, (left, right) in LABELS.items():
            mask = base.mask.copy()
            mask[4159], mask[4154], mask[4156] = 1, left, right
            cold = Settlement(
                replace(base, stock=stock, hand=hand, mask=mask)
            ).advance()
            assert not (cold.credit + cold.debit).any()
            for arm in ("B", "C"):
                primer, science = assay["ARMS"][arm]
                first, a = at(cold, primer, roster)
                landed, b = at(first, science, roster)
                received, c = at(landed, 4147, roster)
                local = pages(received, 4684)
                choice = 4684 if [0, 1, 4159, 1] in local else 4141
                tests = {
                    case: at(received, grant, roster)[1]
                    for case, grant in (
                        ("fund", 4684),
                        ("park", 4141),
                        ("selected", choice),
                    )
                }
                exposures[f"{label}/{arm}"] = dict(
                    primer=a,
                    science=b,
                    delivery=c,
                    at4147=pages(landed, 4147),
                    at4684=local,
                    choice=choice,
                    tests=tests,
                )
        result[key] = dict(roster=roster, exposures=exposures)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    data = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print(
        "Twelve marked continuations with local originals and 36 downstream challenges reproduced."
    )
