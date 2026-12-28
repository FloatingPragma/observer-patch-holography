"""Use untouched charged target T, two remotely primed donors and one sign-preserving aperture."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[4]
base = runpy.run_path(str(HERE.parents[1] / "charging/acquire.py"))
lab, sphere, post, price = (base[k] for k in ("lab", "sphere", "post", "price"))
T, A, B, RECEIVER, Z, D, W, M = (
    32676884,
    32676979,
    32676891,
    32676887,
    32670723,
    32676880,
    32676882,
    32676893,
)
CUTS = (0.001, 0.05, 0.065, 0.99, 1.01, 1.99, 2.01, 2.26, 2.27, 3.999, 4.001)


def attempt(bank, ids, z):
    start = lab["counts"](bank)
    st = int(lab["mounted"](bank, [ids[z]]))
    assert st in (0, 8)
    return [z, st, lab["delta"](bank, start)]


def panel(bank, ids, reporters):
    return dict(
        doors=lab["inventory"](bank, ids, reporters),
        prices=price(bank, ids, [T, A, B, RECEIVER, Z]),
    )


def prepare(bare, ids, reporters, mode, x):
    stock = np.zeros_like(bare.a.stock)
    hand = np.zeros_like(bare.a.hand)
    for z in (A, B):
        stock[ids[z]] = 1
        hand[ids[z]] = (sphere.chart(z).index(T) + 1) % 3
    hand[ids[T]] = sphere.chart(T).index(RECEIVER)
    cold = sphere.Settlement(
        replace(bare.a, stock=stock, hand=hand, mask=np.zeros_like(bare.a.mask))
    ).advance()
    assert cold.settled and not lab["counts"](cold).any()
    live = mode in ("live", "held")
    active = [z for z, selected in ((A, x == 1), (B, x >= 0)) if selected and live]
    grants = [T] * (3 if live else 4 + x if mode == "direct" else 4)
    for z in (A, B):
        if z in active:
            grants += [z] * 3
        else:
            grants += [y for y in sphere.chart(z) if y != T]
            if live:
                grants.append(Z)
    if not live:
        grants.extend([Z] * (9 - len(grants)))
    assert len(grants) == 9
    bank = post(cold, ids, grants)
    prime = [attempt(bank, ids, z) for z in active for _ in range(2)]
    stages = dict(grants=grants, prime=prime, ready=panel(bank, ids, reporters))
    stages["release"] = (
        [attempt(bank, ids, z) for z in (A, B)] if mode != "held" else []
    )
    stages["capture"] = panel(bank, ids, reporters)
    return bank, stages


def report(bank, ids, yes):
    cp = post(bank, ids, [RECEIVER] * 4 + [M] * 4)
    start = lab["counts"](cp)
    for z in (RECEIVER, M) if yes else (M, RECEIVER):
        assert lab["mounted"](cp, [ids[z]] * 3) == 0
    return lab["delta"](cp, start)


def expose(bank, ids, reporters, roster, step, mode, dose, end, sig, ref):
    cp = post(bank, ids, [D] * 42)
    first = None
    slots = []
    science_start = lab["counts"](cp)
    for tick in range(1, end + 1):
        start = lab["counts"](cp)
        old = int(cp.credit[ids[RECEIVER]])
        acts = []
        if tick == 1 and sig:
            acts.append(attempt(cp, ids, T))
            first = panel(cp, ids, reporters)
        if tick == 2:
            cp = post(cp, ids, [A] * (3 * dose) + [Z] * (6 - 3 * dose))
            for _ in range(3 * dose):
                acts.append(attempt(cp, ids, A))
        if tick == end:
            if mode == "echo":
                acts.extend(attempt(cp, ids, T) for _ in range(3))
            cp = post(cp, ids, [T if ref else Z] * 3)
            if ref:
                acts.extend(attempt(cp, ids, T) for _ in range(3))
        if cp.credit[ids[RECEIVER]] == old:
            assert lab["mounted"](cp, [ids[D]] * 3) == 0
        assert cp.credit[ids[RECEIVER]] == old + 1
        slots.append(dict(actions=acts, words=lab["delta"](cp, start)))
    word = lab["delta"](cp, science_start)[str(RECEIVER)]
    coupled = roster[str(RECEIVER)][1].index(T) + 3
    amp = 0j
    drives = 0
    for byte in bytes.fromhex(word):
        assert 3 <= byte % 8 < 6
        amp *= step
        if byte % 8 == coupled:
            amp += 1
            drives += 1
    reports = [
        [report(cp, ids, value > bound) for bound in CUTS]
        for value in (abs(amp) ** 2, drives)
    ]
    return dict(
        slots=slots,
        first=first,
        final=panel(cp, ids, reporters),
        receiver=word,
        reports=reports,
    )


def run(width, step):
    old = base["read"](PI / "joint/recurring_charge/books.json.gz")
    data = {}
    for pr in (0, 1):
        bare, ids, roster = lab["apparatus"](width, pr, False, old["reporters"])
        for z in (A, B, T, RECEIVER, D, W, M, Z):
            assert all(
                bare.near[ids[z], i] == ids[v] for i, v in enumerate(sphere.chart(z))
            )
        for x in (-1, 0, 1):
            for mode in ("live", "direct", "hand", "held"):
                bank, start = prepare(bare, ids, old["reporters"], mode, x)
                trials = {}
                for end in (8, 11):
                    for sig in (0, 1):
                        for ref in (0, 1):
                            trials[f"first/{end}/{sig}{ref}"] = expose(
                                bank,
                                ids,
                                old["reporters"],
                                roster,
                                step,
                                "first",
                                0,
                                end,
                                sig,
                                ref,
                            )
                for end in (7, 14):
                    for dose in (0, 1, 2):
                        trials[f"echo/{end}/{dose}"] = expose(
                            bank,
                            ids,
                            old["reporters"],
                            roster,
                            step,
                            "echo",
                            dose,
                            end,
                            1,
                            0,
                        )
                record = dict(start=start, trials=trials)
                if mode == "live":
                    held = {}
                    for name, z in (("local", T), ("park", Z)):
                        cp = post(bank, ids, [z] * 3)
                        held[name] = dict(
                            cut=panel(cp, ids, old["reporters"]),
                            trials={
                                str(end): expose(
                                    cp,
                                    ids,
                                    old["reporters"],
                                    roster,
                                    step,
                                    "echo",
                                    0,
                                    end,
                                    1,
                                    0,
                                )
                                for end in (7, 14)
                            },
                        )
                    record["triplet"] = held
                    aligned = post(bank, ids, [A] * 3)
                    turn = [attempt(aligned, ids, A) for _ in range(3)]
                    tests = {}
                    for end in (8, 11):
                        for sig in (0, 1):
                            for ref in (0, 1):
                                tests[f"first/{end}/{sig}{ref}"] = expose(
                                    aligned,
                                    ids,
                                    old["reporters"],
                                    roster,
                                    step,
                                    "first",
                                    0,
                                    end,
                                    sig,
                                    ref,
                                )
                    for end in (7, 14):
                        tests[f"echo/{end}/0"] = expose(
                            aligned,
                            ids,
                            old["reporters"],
                            roster,
                            step,
                            "echo",
                            0,
                            end,
                            1,
                            0,
                        )
                    record["aligned"] = dict(
                        turn=turn,
                        cut=panel(aligned, ids, old["reporters"]),
                        trials=tests,
                    )
                data[f"{pr}/{mode}/{x}"] = record
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    step = runpy.run_path(str(PI / "photon/resonance/acquire.py"))["radial_step"]()[4]
    data = run(5, step)
    assert data == run(9, step)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "420 shutter/echo exposures and 9240 paid reports reproduced on widths five and nine."
    )
