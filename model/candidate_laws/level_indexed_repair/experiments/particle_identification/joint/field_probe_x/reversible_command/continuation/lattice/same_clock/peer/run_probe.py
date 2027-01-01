"""Apply the same fixed probe after every command and record the actual marked books."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
E = run_path(str(HERE / "expanded.py"))
T = A["T"]
N, W = T["N"], T["W"]


def acquire(label):
    base, flight, setup = A["initial"](label)
    out = {}
    for name, lab, row, answers in T["tours"](label):
        assert flight == lab["flight"] and setup == lab["preparation"]
        out[name] = {}
        for order in E["ORDERS"]:
            ledger, end, _ = E["expand"](lab, row, answers, order)
            words = T["B"]["books"](ledger, row["offsets"])
            bank = T["B"]["drive"](
                A["RIG"],
                base,
                lab,
                dict(row, tickets=ledger, end=end),
                ledger,
                set(),
                words,
            )
            # These are native marks from the whole uninterrupted run, including
            # the initial flight. The prior check covers all ten operation books.
            front = {}
            for side, who in enumerate((N, W)):
                history = bank.front[side, : bank.credit[base.ids[who]]].tolist()
                front[str(who)] = [v - u for u, v in zip([0] + history, history)]
            out[name][order] = dict(front=front, words=words)
            print(label, name, order, len(ledger), flush=True)
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes a missing archive.")
    data = acquire("5/1")
    assert acquire("6/-1") == data
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    file = HERE / "probe.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())
