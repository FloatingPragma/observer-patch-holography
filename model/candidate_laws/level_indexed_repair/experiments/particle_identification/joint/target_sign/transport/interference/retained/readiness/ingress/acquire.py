"""Reverse only the paid incoming contact on an independently assayed retained target."""

from pathlib import Path
import gzip
import json
import runpy
import sys

HERE = Path(__file__).resolve().parent
R = runpy.run_path(str(HERE.parent / "acquire.py"))
OLD, PI, LAB, post, price, cut = (
    R[k] for k in ("OLD", "PI", "LAB", "post", "price", "cut")
)
T, A, B, Z = (R[k] for k in ("T", "A", "B", "Z"))
trial = OLD["attempt"]


def run(width):
    reporters = json.loads(
        gzip.decompress((PI / "joint/recurring_charge/books.json.gz").read_bytes())
    )["reporters"]
    original = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    data = []
    for priority, archive in enumerate(original):
        bare, ids, roster = LAB["apparatus"](width, priority, False, reporters)
        assert roster == archive["roster"]
        cases = []
        for sign in (-1, 0, 1):
            bank, _ = OLD["prepare"](bare, ids, reporters, "live", sign)
            bank = post(bank, ids, [A] * 3)
            for _ in range(3):
                assert trial(bank, ids, A)[1] == 0
            bank = post(bank, ids, [T] * 3 + [Z] * 3)
            seen = LAB["counts"](bank)
            R["allow"](bank, ids, T, 16)
            row = archive["cases"][f"live/{sign}/3"]
            assert LAB["delta"](bank, seen) == row["spent"]
            assert cut(bank, ids, reporters) == row["cuts"][0]
            # Prime both contacts on the same bank. The positive first issue
            # on a separate work-price copy reveals each donor's current door.
            bank = post(bank, ids, [A] * 3 + [B] * 3)
            ready = price(bank, ids, [A, B])
            priming = []
            for u in (A, B):
                code = bytes.fromhex(ready[str(u)]["words"][str(u)])[0]
                steps = (roster[str(u)][0].index(T) - code) % 3
                priming.extend(trial(bank, ids, u) for _ in range(steps))
            before = cut(bank, ids, reporters)
            assert before["price"] == row["cuts"][0]["price"]
            arms = {}
            for donor in (A, B, None):
                child = post(bank, ids, [])
                incoming = trial(child, ids, donor) if donor else None
                outgoing = trial(child, ids, T)
                silent = trial(child, ids, T)
                after = cut(child, ids, reporters)
                arms[str(donor)] = dict(
                    incoming=incoming, outgoing=outgoing, silent=silent, after=after
                )
            cases.append(dict(sign=sign, priming=priming, before=before, arms=arms))
        data.append(dict(cases=cases, roster=roster))
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    records = run(5)
    assert records == run(9)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    output = HERE / "books.json.gz"
    if sys.argv[1:] and not output.exists():
        with output.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(output.read_bytes()) == raw
    print(
        "Matched A/B one-payment challenges and source-off controls agree at both collars."
    )
