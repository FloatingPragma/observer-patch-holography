"""Freeze a forecast before running a new three-way comparison."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
P = run_path(str(HERE / "predict.py"))
ARGS = (202, False, 1478)


def prefix():
    ids, a = A["setup"](*ARGS)
    bank = A["Settlement"](a).advance(limit=1025)
    w = bank.words(0).tobytes()
    assert w.count(3 + list(a.priority[0]).index(7)) == 512 and w[-1] < 3
    while w[-2] < 3:
        w = w[:-1]
    return dict(
        ids=ids,
        sink=a.sink,
        near=a.near[ids].tolist(),
        order=[a.priority[0].tolist()],
        words=[w.hex()],
    ), int(a.hand[7])


def freeze(row, feeder):
    info, options, prices = P["forecast"](row, feeder)
    assert info["through_entry"] == len(row["words"][0]) // 2
    return dict(
        offset=info["offset"],
        first_entry=info["identified_entry"],
        hands=list(map(len, info["hands"])),
        feeder=feeder,
        prefix=row["words"][0],
        prices={k: sorted(v) for k, v in prices.items()},
        distinguish={
            i + j: P["distinguish"](options[i], options[j])
            for i, j in combinations(options, 2)
        },
        continuations={
            k: sorted(sha256(w).hexdigest() for w in words)
            for k, words in options.items()
        },
    )


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--freeze"], ["--record"]):
        raise SystemExit(
            "Enable assertions. Optional --freeze or --record writes once."
        )
    stage = sys.argv[1:]
    if stage != ["--record"]:
        raw = json.dumps(freeze(*prefix()), sort_keys=True, indent=2).encode() + b"\n"
        path = HERE / "forecast.json"
        if stage == ["--freeze"]:
            with path.open("xb") as f:
                f.write(raw)
        assert path.read_bytes() == raw
        print(path.name, sha256(raw).hexdigest())
        if stage:
            return
    assert (HERE / "forecast.json").is_file()
    raw = json.dumps(
        A["acquire"](*ARGS), sort_keys=True, separators=(",", ":")
    ).encode()
    out = HERE / "challenge.json.gz"
    if stage == ["--record"]:
        with out.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print(out.name, sha256(raw).hexdigest())


if __name__ == "__main__":
    main()
