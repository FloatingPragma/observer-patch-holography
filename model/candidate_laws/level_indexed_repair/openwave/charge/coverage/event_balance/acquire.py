"""Measure the same 38 local task prices before, between and after six grants."""

import argparse
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "acquire.py"))["LAB"]
PROBE = runpy.run_path(
    str(HERE.parents[3] / "openwave/charge_profile/nested/acquire.py")
)
advance, reserve = LAB["advance_reserved"], LAB["reserve"]


def date(bank):
    return bank.debit + bank.credit


def price(bank, u):
    """No other worker has permission on this disposable copy."""
    trial = reserve(bank, [u] * 3)
    responses = []
    for funded in (False, True, True, True):
        if funded:
            advance(trial, [u], limit=0)
        before = date(trial)
        code = PROBE["mounted"](trial, u)
        words = PROBE["records"](trial, before)
        responses.append([code, words])
    return responses


def panel(bank):
    return [price(bank, u) for u in range(38)]


def prepare(cold, prefix):
    bank = reserve(cold, prefix)
    start = date(bank)
    for u in prefix:
        advance(bank, [u])
        assert bank.settled
    return bank, PROBE["records"](bank, start)


def experiment(prepared, releases, cuts):
    shared_bank, preparation = prepared
    bank = reserve(shared_bank, releases)
    output = {"preparation": preparation, "panels": [panel(bank)], "pulses": []}
    for pulse, source in enumerate(releases, 1):
        before = date(bank)
        advance(bank, [source])
        assert bank.settled
        output["pulses"].append(
            {
                "words": PROBE["records"](bank, before),
                "sourceEntries": [int(before[source]), int(date(bank)[source])],
                "sourceCredit": int(bank.credit[source]),
            }
        )
        if pulse in cuts:
            output["panels"].append(panel(bank))
    return output


def acquire():
    cold = LAB["native_open"](5007, False)
    shared = prepare(cold, [1] * 14)
    return {
        "shared/0": experiment(shared, [0], (1,)),
        "shared/1": experiment(shared, [1], (1,)),
        "six": experiment(prepare(cold, []), [0] * 6, (3, 6)),
        "outlet35/0": experiment(prepare(cold, [0] * 6 + [1] * 3), [0], (1,)),
        "outlet35/1": experiment(prepare(cold, [0] * 5 + [1] * 4), [1], (1,)),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        raise SystemExit("Enable assertions")
    record = parser.parse_args().record
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "receipts.json.gz"
    if record and not dest.exists():
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Ten marked releases and all 418 three-door panels reproduced.")
