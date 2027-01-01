"""Record the two exit books in two continuous 12-block purchases."""

from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
from continuation import advance_reserved, reserve  # noqa: E402


def last(bank, i):
    return next(int(x) & 7 for x in reversed(bank.words(i)) if (int(x) & 7) < 3)


def books(base, bank):
    # Keep the local order only. 41 is admission of one new unit.
    out = bytearray()
    grants = 0
    for u in range(38):
        start = len(base.words(u))
        codes = list(range(3)) + [3 + int(v) for v in bank.a.priority[u]]
        entries = bytearray()
        for j, x in enumerate(bank.words(u)[start:], start):
            if (u, j) in bank.funding_log:
                assert bank.funding_log[u, j] == (1,)
                grants += 1
                entries.append(41)
            entries.append(codes[int(x) & 7])
        out.append(last(base, u))
        out.extend(len(entries).to_bytes(4, "little"))
        out.extend(entries)
    assert grants == 12 * 6480 + 11 == len(bank.funding_log)
    return out


def collect(primary, reverse, swap=False):
    other = 65 - primary
    base = A["Settlement"](A["prepare"](0, seed=A["FIRST"])).advance(reverse=reverse)
    bank = reserve(base, {primary: 12 * 6480, other: 11})
    output = bytearray()
    for j in range(12):
        for k in range(6480 + int(j < 11)):
            u = primary if k < 6480 else other
            if swap and len(output) // 4 in (6480, 6481):
                u = 65 - u
            output.extend((last(bank, 32), last(bank, 33)))
            a, b = map(int, bank.debit[32:34])
            advance_reserved(bank, [u], reverse=reverse)
            assert bank.settled
            output.extend((int(bank.debit[32]) - a, int(bank.debit[33]) - b))
    assert not bank.remaining
    for counter in (32, 33):
        assert sum((int(x) & 7) < 3 for x in bank.words(counter)) == int(
            bank.debit[counter]
        )
    return output, books(base, bank)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    a, x = collect(32, False)
    b, y = collect(33, True)
    control, z = collect(32, False, True)
    assert x == z
    lo, hi = 6480 * 4, 6482 * 4
    assert a[:lo] == control[:lo] and a[hi:] == control[hi:]
    assert a[lo + 4 : hi - 2] == bytes([1, 1])
    assert control[lo + 4 : hi - 2] == bytes([0, 0])
    for name, data in (("two.gz", a + b), ("local.gz", x + y)):
        target = HERE / name
        if sys.argv[1:] == ["--write"] and not target.exists():
            target.write_bytes(compress(bytes(data), mtime=0))
        assert data == decompress(target.read_bytes())
        print(name, len(data), sha256(data).hexdigest())


if __name__ == "__main__":
    main()
