"""Probe disposable cuts with the mounted native service and read both journals."""

import argparse
import ctypes
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from reporter import advance_reserved, cleared, reserve, version
from engine import FIELDS, View, native

SITE = 7


def read_load(bank, extra):
    probe = reserve(bank, [SITE] * extra)
    advance_reserved(probe, [SITE] * extra, limit=0)
    view = View(*(getattr(probe, k).ctypes.data for k in FIELDS))
    command = np.asarray([SITE], dtype=np.int32)
    payments = []
    while True:
        source_start = version(probe, SITE)
        # Each receiver records on its own clock. Freeze their books immediately
        # before the isolated request so a stale receipt cannot count as new.
        neighbours = [int(u) for u in probe.near[SITE]]
        assert int(probe.a.sink) not in neighbours
        before = {u: version(probe, u) for u in neighbours}
        err = native().mounted(
            ctypes.byref(view),
            probe.a.sink,
            probe.a.bea,
            probe.front.shape[1],
            command.ctypes.data,
            1,
        )
        if err == 8:  # The native request requires one spendable unit.
            assert version(probe, SITE) == source_start
            assert all(version(probe, u) == before[u] for u in neighbours)
            break
        assert err == 0 and version(probe, SITE) == source_start + 1
        issue = int(probe.words(SITE)[source_start])
        side = issue & 7
        payee = neighbours[side]
        assert all(version(probe, u) == before[u] + int(u == payee) for u in neighbours)
        receipt = int(probe.words(payee)[before[payee]])
        assert receipt >> 3 == issue >> 3
        slot = probe.priority[payee].tolist().index(SITE)
        assert receipt & 7 == slot + 3
        ordinal = int(probe.sent[SITE, side])
        assert np.count_nonzero((probe.words(payee) & 7) == slot + 3) == ordinal
        payments.append(
            dict(
                ticket=[SITE, side, ordinal],
                issuerEntry=source_start + 1,
                payee=payee,
                payeeEntry=before[payee] + 1,
                payeeCredit=int(probe.credit[payee]),
            )
        )
    return payments


def measure(opening, trial):
    entry0 = version(opening, SITE)
    first = trial["arrival"]["entry"]
    last = trial["departure"]["entry"]
    waiting = reserve(opening, trial["grants"] + [8])
    advance_reserved(waiting, trial["grants"], limit=0)
    rows = {}
    released = False
    while version(waiting, SITE) < last:
        eligible = (
            waiting.settled
            if trial["gate"] == "cleared"
            else version(waiting, 8) == 241
        )
        if not released and eligible:
            advance_reserved(waiting, [8], limit=0)
            released = True
        assert not waiting.settled
        advance_reserved(waiting, limit=1)
        current = version(waiting, SITE)
        if not released or current in rows or not first <= current <= last:
            continue
        ops = waiting.words(SITE)[entry0:] & 7
        predicted = int(np.count_nonzero(ops >= 3) - np.count_nonzero(ops < 3))
        # No external grant at 7. The opening was independently cleared.
        outputs = [read_load(waiting, extra) for extra in (0, 1)]
        assert [len(payments) for payments in outputs] == [predicted, predicted + 1]
        rows[current] = dict(
            entry=current,
            credit=int(waiting.credit[SITE]),
            predicted=predicted,
            paid=outputs,
        )
    assert sorted(rows) == list(range(first, last + 1))
    # Resume the unprobed bank. Its terminal ticket must equal the clock trial.
    advance_reserved(waiting)
    terminal = trial["excessExit"]
    assert int(waiting.sent[terminal["site"], terminal["side"]]) == terminal["ordinal"]
    return dict(
        background=trial["background"], gate=trial["gate"], cuts=list(rows.values())
    )


def run():
    opening = cleared()
    calibration = [read_load(opening, n) for n in range(3)]
    assert [len(p) for p in calibration] == [0, 1, 2]
    trials = json.loads((HERE.parent / "reporter.json").read_bytes())["trials"]
    readings = [measure(opening, t) for t in trials if t["gate"] in ("v241", "cleared")]
    for r in readings:
        expected = (
            [1, 0, 1, 0] if (r["background"], r["gate"]) == ("L", "v241") else [1, 0]
        )
        assert [len(c["paid"][0]) for c in r["cuts"]] == expected
        assert r["cuts"][-2]["paid"][0][0]["ticket"] == [7, 0, 40]
    return dict(calibration=calibration, readings=readings)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Run with assertions enabled")
    result = run()
    raw = json.dumps(result, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    for row in result["readings"]:
        print(
            row["background"],
            row["gate"],
            [(c["entry"], len(c["paid"][0])) for c in row["cuts"]],
        )
