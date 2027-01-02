"""Renew the post-clearance records, keeping the comparison out of calibration."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
HELD = HERE.parent / "charge/junctions/return_probe/held"
NATIVE = run_path(str(HELD / "acquire.py"))
SITES = range(38)


def books(bank):
    return [bank.words(u).tobytes().hex() for u in SITES]


def fork(cold, donors, reverse):
    bank = NATIVE["reserve"](cold, donors)
    NATIVE["advance_reserved"](bank, donors, limit=0)
    cuts = bytearray()
    while not bank.settled:
        sizes = bank.debit[:38] + bank.credit[:38]
        bank.advance(limit=1, reverse=reverse)
        # Length added to each local book, including zero for a silent visit.
        cuts.extend((bank.debit[:38] + bank.credit[:38] - sizes).tolist())
    tape = [bank.words(u)[len(cold.words(u)) :].tobytes().hex() for u in SITES]
    return [cuts.hex(), tape]


def trial(f, seed, donors):
    cold = NATIVE["native_open"](seed, bool(f))
    normal = fork(cold, donors, False)
    assert fork(cold, donors, True) == normal
    return [seed, f, donors, int(cold.progress[0]) % 2, books(cold), *normal]


def capture(test):
    if test == "extra":
        yield trial(0, 5129, [u for u in range(1, 38, 2) if u != 5])
    elif test == "challenge":
        yield trial(0, 5258, list(range(0, 38, 2)))
    elif test == "singles":
        for f in range(2):
            for u in SITES:
                yield trial(f, 5007, [u])
    else:
        for f, seed, parity, omit in json.loads((HERE / "settings.json").read_bytes()):
            donors = [u for u in range(parity, 38, 2) if u != omit]
            assert len(donors) in (18, 19) and seed != 5007
            yield trial(f, seed, donors)


def main(test):
    dest = HERE / (test + ".json.gz")
    data = NATIVE["packed"](list(capture(test)))
    print(dest.name, len(data), sha256(data).hexdigest(), flush=True)
    if dest.exists():
        assert decompress(dest.read_bytes()) == data
    else:
        dest.write_bytes(compress(data, mtime=0))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--singles"],
        ["--challenge"],
        ["--extra"],
    ):
        raise SystemExit(
            "Use assertions and optionally --singles, --challenge or --extra."
        )
    main(sys.argv[1][2:] if len(sys.argv) > 1 else "calibration")
