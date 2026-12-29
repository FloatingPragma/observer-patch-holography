"""Transmit W's own receipt number to two observers by free service."""

import argparse
import gzip
from dataclasses import replace
from itertools import permutations, product
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
order = runpy.run_path(str(HERE / "order.py"))
c = order["c"]
U, W, A, F, B, P, L, J, K = (order[k] for k in ("U", "W", "A", "F", "B", "P", "L", "J", "K"))
D, Q = 32676880, 32676874
STARTS = (32676982, 32674318, 32674310)
ROUTE = {
    STARTS[0]: F, F: U, U: W,
    STARTS[1]: 32674313, 32674313: D, D: W,
    STARTS[2]: 32674307, 32674307: 32674328, 32674328: L, L: A,
    W: A, A: J, J: K, P: B, B: J,
}


H, NEXT, X = 32674318, 32674315, 32674313
BITS = (1, 2, 4, 8, 16)


def setups(case):
    triples = list(permutations(BITS, 3))
    if case == "dates":
        for source, labels in product((U, D), [*triples, (1, 2, 0)]):
            for u, d, side in product((U, STARTS[0]), (D, H), (STARTS[2], L)):
                yield dict(source=source, labels=labels, grants=[u, d, side, P])
        return
    if case == "markers":
        choices = [dict(marker=X, labels=m) for m in permutations(BITS, 4)]
        choices.extend(dict(marker=site, labels=(1, 2, 4, 8)) for site in (L, P))
    elif case == "duplex":
        choices = [dict(labels=m) for m in triples]
    else:
        assert case == "intervals"
        choices = [{}]
    for source, settings, inlet in product((U, D), choices, (H, NEXT)):
        grants = [U, P, H if case == "duplex" else 32674328, D, D, D, inlet]
        yield dict(source=source, grants=grants, **settings)


def acquire(case, width):
    doors = ROUTE.copy()
    residents = set(doors) - {W, J}
    if case != "dates":
        doors.update({NEXT: H, 32676977: 32676936})
        residents = {U, D, A, B, P, L, H, NEXT, 32674328}
    if case == "duplex":
        doors[H] = L
        residents.remove(32674328)
    reporters = set(doors) | set(doors.values()) | {Q}
    panels = []
    for priority in (0, 1):
        bare, ids, roster = c["lab"]["apparatus"](width, priority, False, reporters)
        base = c["opening"](bare, ids, residents, doors)
        runs = []
        for settings in setups(case):
            sources = [settings["source"], W, H if case == "duplex" else A]
            if "marker" in settings:
                sources.append(settings["marker"])
            mask = np.zeros_like(base.a.mask)
            labels = settings.get("labels", (1, 2, 4))
            for u, bit in zip(sources, labels, strict=True):
                mask[ids[u]] = bit
            cold = c["sphere"].Settlement(replace(base.a, mask=mask)).advance()
            initial = c["lab"]["counts"](cold)
            assert cold.settled and not initial.any()
            shots = []
            for reverse in (False, True):
                bank = c["funded"](cold, ids, settings["grants"])
                bank.advance(reverse=reverse)
                assert bank.settled and not bank.credit[0] and not bank.credit[bank.a.bea]
                shots.append(dict(words=c["lab"]["delta"](bank, initial),
                                  pages=order["originals"](bank)))
            assert shots[0] == shots[1]
            runs.append(dict(**settings, **shots[0]))
        panels.append(dict(priority=priority, roster=roster, runs=runs))
    return panels


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    for name in ("dates", "intervals", "markers", "duplex"):
        records = acquire(name, 5)
        assert records == acquire(name, 9)
        raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
        file = HERE / (name + ".json.gz")
        if args.record:
            with file.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(file.read_bytes()) == raw
        print(name, "matched at both widths and both traversals")
