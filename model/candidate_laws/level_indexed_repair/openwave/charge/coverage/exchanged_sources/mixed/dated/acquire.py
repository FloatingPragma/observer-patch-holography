"""Read the actual central clock marks received at each of three exterior sites."""

import argparse
import gzip
import json
from dataclasses import replace
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EARLIER = run_path(str(HERE.parents[1] / "acquire.py"))
LAB = EARLIER["LAB"]
REPORTERS = (33, 35, 37)
OUTLETS = tuple(range(32, 38))
ARCHIVE = HERE / "dates.json.gz"


def acquire():
    rows = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    data = {}
    a = LAB["prepare"](0, placement=1, seed=5007, stock=4, reverse_priority=False)
    for h in REPORTERS:
        cold = LAB["Settlement"](replace(a, bea=h)).advance()
        grants = EARLIER["DESIGN"]["COMMON"]
        base = LAB["reserve"](cold, grants)
        EARLIER["run"](base, grants)
        before = EARLIER["snapshot"](base)
        first_credit = int(base.credit[h])
        observations = []
        for word, expected, _marks, final in rows:
            fork = LAB["reserve"](base, [*word, *OUTLETS])
            EARLIER["run"](fork, word)
            after = EARLIER["snapshot"](fork)
            assert EARLIER["books"](fork, before, after) == expected
            assert [int(after[u]) for u in OUTLETS] == final
            dates = fork.front[1, first_credit : int(fork.credit[h])].tolist()
            assert len(dates) == sum(x % 8 >= 3 for x in bytes.fromhex(expected[h]))
            observations.append(dates)
            # Each outlet can close its exposure on its own marked admission.
            LAB["advance_reserved"](fork, OUTLETS)
            assert all(
                fork.funding_log[u, cut][-1] == 1
                for u, cut in zip(OUTLETS, final, strict=True)
            )
        data[str(h)] = dict(
            startCredit=first_credit,
            priorDates=base.front[1, :first_credit].tolist(),
            dates=observations,
        )
        # The native carried-mark registers are used only to verify transfer
        # through the previously settled cut in the independent reader.
        if "initial" not in data:
            data["initial"] = dict(
                centralCredit=int(base.credit[0]), marks=base.known[:38, 0].tolist()
            )
        else:
            assert data["initial"]["marks"] == base.known[:38, 0].tolist()
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    result = acquire()
    if args.record:
        with ARCHIVE.open("xb") as out:
            out.write(
                gzip.compress(
                    json.dumps(result, separators=(",", ":")).encode(), mtime=0
                )
            )
    assert result == json.loads(gzip.decompress(ARCHIVE.read_bytes()))
    print(
        "Reproduced all three native clock panels, compact words and six closing cuts."
    )
