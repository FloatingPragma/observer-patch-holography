"""Close exterior counting windows with positive, marked receipts at every reader."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
API = run_path(str(HERE / "address.py"))
LAB, CHART = API["LAB"], API["CHART"]


def load(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def take(width):
    rig = LAB["prepare"](width)
    from continuation import advance_reserved, reserve

    mesh, loc = rig["mesh"], rig["loc"]
    outer = rig["groups"][-1]
    region = set(sum(rig["groups"], []))
    markers = {
        min(v for v in CHART(u) if v not in region and mesh.active[loc(v)])
        for u in outer
    }
    assert all(set(CHART(w)).isdisjoint(region - set(outer)) for w in markers)
    assert len({loc(w) % 2 for w in markers}) == 1
    marker_grants = [loc(w) for w in sorted(markers) for _ in range(4)]
    key, longest = load("forecast.json.gz")["selected"][0]
    other, last = load("crossing-forecast.json.gz")["selected"][0]
    arms = {}
    for name, grants in rig["sources"].items():
        start, _ = rig["source_bank"](grants)
        assert all(start.credit[loc(u)] == start.debit[loc(u)] == 0 for u in outer)
        bank_data = {}
        for caller, prefixes in (
            (key, (0, 9, 12, 18, longest)),
            (other, (last - 1, last)),
        ):
            for count in prefixes:
                k = loc(caller)
                bank = reserve(start, [k] * count + marker_grants)
                for _ in range(count):
                    advance_reserved(bank, [k])
                    assert bank.settled
                assert not np.any(bank.mask & 16)
                before = bank.credit + bank.debit
                bank.mask[[loc(w) for w in markers]] |= 16
                advance_reserved(bank, marker_grants, limit=0)
                while (bank.credit + bank.debit == before).all():
                    bank.advance(limit=1)
                # One native half-service sends every exterior seal. No recipient
                # has issued again when the comparison is closed.
                marker_words = {}
                for w in markers:
                    raw = bank.words(loc(w))[int(before[loc(w)]) :].tobytes()
                    assert len(raw) == 3 and {b % 8 for b in raw} == {0, 1, 2}
                    assert all((b >> 3) & 16 for b in raw)
                    marker_words[str(w)] = raw.hex()
                words = {str(u): bank.words(loc(u)).tobytes().hex() for u in outer}
                bank_data[f"{caller}/{count}"] = dict(markers=marker_words, words=words)
        arms[name] = bank_data
    return dict(marker_ports={str(w): CHART(w) for w in markers}, arms=arms)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--record", action="store_true")
    record = cli.parse_args().record
    result = take(14)
    assert result == take(18)
    API["archive"]("sealed.json.gz", result, record)
    print(
        "All exterior witnesses receive a positive closing mark on every tested prefix."
    )
