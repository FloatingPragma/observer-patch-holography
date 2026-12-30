"""Drive independent phase beacons and a common receiver on the original four flights."""

import argparse
from collections import Counter
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
from continuation import reserve, advance_reserved  # noqa: E402
from engine import FIELDS, View, native  # noqa: E402

ADA, BEA, GUIDE, BEACON, MOTOR, STORE = 0, 11, 5, 14, 18, 36
TICKS = 30
DONORS = (6, 4, 12, 34)


def stopped(origin, donor):
    bank = reserve(origin, [donor])
    advance_reserved(bank, [donor], limit=0)
    for _ in range(16):
        if bank.stock[GUIDE] == 2:
            break
        bank.advance(limit=1)
    assert bank.stock[GUIDE] == 2 and bank.credit[ADA] == 0
    assert bank.stock[BEACON] == bank.stock[MOTOR] == 0
    return bank


def settings(donor):
    for stride in (1, 2, 3):
        for gap in (1, 2):
            for offset in range(3 * stride):
                for mode in ("held", "caught", "refill"):
                    for turn in range(3 if donor == 6 else 1):
                        yield stride, gap, offset, mode, turn


def instrument(cut, frame, mode, turn):
    bank = reserve(cut, frame)
    view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
    native_call = native().mounted

    def mount(actions, allow_refusal=False):
        cmds = np.asarray(actions, dtype=np.int32)
        status = native_call(
            ctypes.byref(view),
            bank.a.sink,
            bank.a.bea,
            bank.front.shape[1],
            cmds.ctypes.data,
            len(cmds),
        )
        if allow_refusal and status == 8:
            return False
        assert status == 0, status
        return True

    # All funds below are admitted on the scheduled job. Only journal capacity was reserved.
    prep = [GUIDE] if mode == "caught" else []
    prep += [
        -1 - (ADA if mode == "refill" else STORE),
        1,
        -1 - MOTOR,
        1,
        -1 - BEACON,
        1,
    ]
    for j in range(3):
        if j <= turn:
            prep += [-1 - BEACON, 1, BEACON]
        else:
            prep += [-1 - STORE, 1]
    mount(prep)
    assert int(bank.credit[BEA]) == 1
    return bank, mount


def measurement(cut, frame, setup):
    stride, gap, offset, mode, turn = setup
    bank, mount = instrument(cut, frame, mode, turn)
    science = (18 + offset, 18 + offset + gap)
    pending = []
    accepted = []
    for tick in range(1, TICKS + 1):
        pending += [-1 - MOTOR, 3, MOTOR, MOTOR, MOTOR]
        if tick % stride == 0:
            pending += [-1 - BEACON, 1, BEACON]
        else:
            pending += [-1 - STORE, 1]
        if tick in science:
            pending += [-1 - ADA, 1]
            mount(pending)
            pending = []
            accepted.append(mount([ADA], allow_refusal=True))
    if mode != "caught":
        pending.append(GUIDE)
    mount(pending)
    return [accepted, fresh_books(cut, bank)]


def fresh_books(cut, bank):
    before = cut.credit + cut.debit
    words = {
        str(u): bank.words(u)[before[u] :].tobytes().hex()
        for u in map(int, np.flatnonzero(before != bank.credit + bank.debit))
    }
    assert sum(len(v) // 2 for v in words.values()) == 2 * int(
        (bank.debit - cut.debit).sum()
    )
    return words


def pulse_settings(scale, held):
    for stride in (8,) if held else (scale, 2 * scale, 3 * scale):
        for lag in (0, scale):
            for mode in ("held", "caught", "refill"):
                for reset in (0, 1):
                    yield stride, lag, mode, reset


def pulse_train(cut, frame, setup, ticks):
    stride, lag, mode, reset = setup
    bank, mount = instrument(cut, frame, mode, turn=0)
    mount([-1 - ADA, 1])
    accepted = mount([ADA], allow_refusal=True)
    assert bank.stock[ADA] == 1
    # The stop signal is an actual payment from Ada to Bea. Unused grants
    # in the three-job reset budget go to the same bystander on every arm.
    finished = not reset
    for _ in range(3):
        if finished:
            mount([-1 - STORE, 1])
        else:
            before = int(bank.credit[BEA])
            mount([-1 - ADA, 1, ADA])
            finished = bank.credit[BEA] > before
    assert finished
    pending = []
    for tick in range(1, ticks + 1):
        pending.extend([-1 - MOTOR, 3, MOTOR, MOTOR, MOTOR])
        if tick % stride == 0:
            pending.extend([-1 - BEACON, 1, BEACON])
        else:
            pending.extend([-1 - STORE, 1])
        slot = tick - lag
        if stride <= slot <= 9 * stride and slot % stride == 0:
            pending.extend([-1 - ADA, 1, ADA])
        else:
            pending.extend([-1 - STORE, 1])
    if mode != "caught":
        pending.append(GUIDE)
    mount(pending)
    return [accepted, fresh_books(cut, bank)]


def collect(periodic=False, scale=1, held=False):
    ticks = TICKS if scale == 1 else 28 * scale + 1
    panels = []
    # Each enrolled opening is forked only after the original reached register 5.
    for rev in (False, True):
        for uniform in (False, True):
            origin, _ = OLD["commission"](False, rev, None, uniform)
            for donor in DONORS:
                b = stopped(origin, donor)
                chart = [list(map(int, r)) for r in b.a.near]
                priority = [list(map(int, r)) for r in b.a.priority]
                snapshots = {
                    key: getattr(b, key).tolist() for key in ("stock", "mask", "hand")
                }
                book = OLD["book"](b)
                trials = {}
                # Each station's maximum possible admissions across the menu.
                cap = Counter(
                    {MOTOR: 3 * ticks + 1, BEACON: ticks + 4, STORE: ticks + 3, ADA: 3}
                )
                if periodic:
                    cap.update({ADA: ticks + 4, STORE: ticks + 4})
                    for setup in pulse_settings(scale, held):
                        trials["/".join(map(str, setup))] = pulse_train(
                            b, cap, setup, ticks
                        )
                else:
                    for setup in settings(donor):
                        trials["/".join(map(str, setup))] = measurement(b, cap, setup)
                panels.append(
                    dict(
                        reverse=rev,
                        uniform=uniform,
                        donor=donor,
                        chart=chart,
                        priority=priority,
                        cut=snapshots,
                        book=book,
                        trials=trials,
                    )
                )
    return panels


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    modes = cli.add_mutually_exclusive_group()
    modes.add_argument("--periodic", action="store_true")
    modes.add_argument("--slow", action="store_true")
    modes.add_argument("--held", action="store_true")
    args = cli.parse_args()
    slow = args.held or args.slow
    panels = collect(args.periodic or slow, 12 if slow else 1, args.held)
    raw = json.dumps(panels, sort_keys=True, separators=(",", ":")).encode()
    name = "books"
    if args.periodic:
        name = "periodic"
    if args.slow:
        name = "slow"
    if args.held:
        name = "held24"
    dst = HERE / f"{name}.json.gz"
    if args.record:
        with dst.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(dst.read_bytes())
    print(sum(len(p["trials"]) for p in panels), "native settings verified")
