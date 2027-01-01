"""Native one-unit trains and short routes to the nine higher carries."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
G = run_path(str(HERE / "registers.py"))
from continuation import advance_reserved, reserve  # noqa: E402


def record(bank):
    # Last ordinary issues in the paid books.
    last = []
    for i in range(38):
        last.append(
            next(int(x) & 7 for x in reversed(bank.words(i)) if (int(x) & 7) < 3)
        )
    return bytes(last).hex()


def collect(k, reverse, h):
    a = A["prepare"](0, seed=A["FIRST"] + k)
    base = A["Settlement"](a).advance(reverse=reverse)
    order = [G["buyer"](t) for t in range(1, 974)]
    train = reserve(base, Counter(order))
    text = [record(base)]
    for i in order:
        advance_reserved(train, [i], reverse=reverse)
        assert train.settled
        text.append(record(train))
    assert not train.remaining
    # Challenge every higher carry and the final step.
    challenges = []
    for t in G["P"][1:-1] + [G["P"][-1] - 1]:
        before = G["skip"](h, t - 1)
        after = G["skip"](h, t)
        source = G["buyer"](t)
        left = dict(zip(G["SITES"], before, strict=True))
        right = dict(zip(G["SITES"], after, strict=True))
        bank = reserve(base, Counter(left) + Counter([source]))
        advance_reserved(bank, left, reverse=reverse)
        assert bank.settled
        prefix = record(bank)
        advance_reserved(bank, [source], reverse=reverse)
        assert bank.settled and not bank.remaining
        compare = reserve(base, right)
        advance_reserved(compare, right, reverse=reverse)
        assert compare.settled and not compare.remaining
        assert record(compare) == record(bank)
        challenges.append([t, prefix, record(bank)])
    return [k, text, challenges]


def main():
    near, _ = G["R"]["load"]()
    h = G["readers"](near)
    runs = []
    for k in (0, 1, 32767):
        tape = collect(k, False, h)
        assert collect(k, True, h) == tape
        runs.append(tape)
    data = (json.dumps(runs, separators=(",", ":")) + "\n").encode()
    dest = HERE / "schedule.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert decompress(dest.read_bytes()) == data
    print(len(runs), "trains, both traversals", sha256(data).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run python3 -IB schedule.py [--record]")
    main()
