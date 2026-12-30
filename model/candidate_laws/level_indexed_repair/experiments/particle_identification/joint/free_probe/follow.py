"""Contrast reloading the latest catch with reloading the original launcher."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
bench = run_path(str(HERE / "acquire.py"))
test = bench["test"]
launchers = (test["C"], 32674323, test["L"], 33360908)


def acquire(width):
    def inquiry(after, pay):
        series = {}
        for original in launchers:
            for rule, limit in (("catch", 32), ("home", 18)):
                bank = after
                home = original
                steps = []
                for _ in range(limit):
                    bank, logs = pay(bank, {home: 1})
                    # A vacancy that keeps a grant gains one more receipt than
                    # it issues. Subtract the new grant when summing credits.
                    imbalance = {}
                    for u, book in logs.items():
                        words = bytes.fromhex(book)
                        value = int(u == home) + sum(1 if k >= 3 else -1 for k in words)
                        if value:
                            imbalance[u] = value
                    assert not imbalance or list(imbalance.values()) == [1]
                    steps.append(logs)
                    if rule == "catch":
                        if not imbalance:
                            break
                        home = next(iter(imbalance))
                series[f"{original}/{rule}"] = steps
        return series

    trials = {k: test["programs"][k] for k in ("U", "B")}
    raw = bench["base"]["acquire"](width, trials, inquiry=inquiry, tail=100)
    return {m: {k: v[1] for k, v in a["rows"].items()} for m, a in raw.items()}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once to create the archive.")
    data = acquire(2)
    assert data == acquire(3)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "follow.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        sum(len(seq) for r in data.values() for a in r.values() for seq in a.values()),
        "matched continuation exposures.",
    )
