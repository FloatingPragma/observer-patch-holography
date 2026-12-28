"""Reacquire short, all-site source substitutions from the native engine."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "acquire.py"))["LAB"]


def words_and_controls(near):
    n = len(near)
    work = [[v for v in ns if v < n] for ns in near]
    sinks = [3 - len(ns) for ns in work]
    base = next(i for i in range(n) if sinks[i])
    for i in range(n):
        if i == base:
            continue
        if sinks[i]:
            a = [i] * (3 * sinks[base]) + work[base] * sinks[i]
            b = work[i] * sinks[base] + [base] * (3 * sinks[i])
        else:
            a, b = [i] * 3, work[i]
        control = [(b[0] + 1) % n, *b[1:]]
        yield i, {"turn": a, "neighbours": b, "changed": control}


def acquire():
    cold = LAB["native_open"](5007, False)
    n = LAB["N"]
    near = cold.near[:n].tolist()
    rows = {}
    for site, settings in words_and_controls(near):
        arms = {}
        for name, program in settings.items():
            bank = LAB["reserve"](cold, Counter(program + [site]))
            for u in program:
                LAB["advance_reserved"](bank, [u])
                assert bank.settled
            cut = bank.credit + bank.debit
            LAB["advance_reserved"](bank, [site])
            assert bank.settled and not bank.remaining
            prep, probe = [], []
            for u in range(n):
                start = int(cold.credit[u] + cold.debit[u])
                tape = bank.words(u)
                prep.append(tape[start : cut[u]].tobytes().hex())
                probe.append(tape[cut[u] :].tobytes().hex())
            arms[name] = dict(grants=program, prep=prep, probe=probe)
        rows[str(site)] = arms
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    out = HERE / "books.json.gz"
    if parser.parse_args().record:
        with out.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print("All-site preparation and challenge books reproduced.")
