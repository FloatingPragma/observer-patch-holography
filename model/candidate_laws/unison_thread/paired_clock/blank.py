"""Two complete additional settlements without the cut transfer."""

import json
from pathlib import Path
import sys
import numpy as np

from . import receipt, settle as s, forecast, score
from .source import difference

BOOK = {f"L{i}-blank": (*s.BOOK[f"L{i}-pp"][:2], "blank") for i in (2, 3)}


def pin():
    return dict(
        **s.pin(),
        extension=s.digest(s.HERE / "BLANK_PLAN.md"),
        forecast=s.digest(forecast.VIEW / "lock.json"),
    )


def run(repo, target):
    s.repeat.generate(repo, target, BOOK, pin(), task=s.one)


if __name__ == "__main__" and sys.argv[1] == "run":
    run(*map(Path, sys.argv[2:]))


def one(k, raw, off):
    ref = k.replace("blank", "pp")
    orig, before = receipt.delivery(ref, raw)
    info, tape, signs = receipt.delivery(k, off, reveal=True, settings=BOOK, pin=pin)
    r, gain, _ = receipt.observe(ref, orig, before)
    rows, zero, words = receipt.observe(k, info, tape, settings=BOOK)
    end = s.END
    np.testing.assert_array_equal(r, rows)
    np.testing.assert_array_equal(before["lab"][:end], tape["lab"][:end])
    np.testing.assert_array_equal(gain[1:end], zero[1:end])
    np.testing.assert_array_equal(zero[0], 0)
    step = gain[0]
    np.testing.assert_array_equal(zero[:end, step != 0], 0)
    u = step / np.linalg.norm(step)
    forecasts, check = forecast.predict(info, tape, rows, zero, words)
    booked, coeff, old = score.load(ref)
    np.testing.assert_array_equal(booked, rows)
    x = np.sum(abs(forecasts - coeff), axis=1)
    worst = float(np.max(x * (2 + x)))
    err = {
        tag: difference(before[tag][1 : end + 1] - tape[tag][1 : end + 1], step)
        for tag in ("lo", "hi")
    }
    err["close"] = difference(before["close"][:end] - tape["close"][:end], step)
    err["loop"] = difference(before["rate"][:end], tape["rate"][:end])
    err["probability"] = worst
    if not all(0 <= e <= forecast.PAD for e in err.values()):
        raise ArithmeticError(err)
    y = signs[rows[:, 5] - 1, rows[:, 3]]
    if np.any(abs(y) != 1):
        raise ValueError("absent answer")

    def meter(t):
        return float(((t["lo"][1 : end + 1] + t["hi"][1 : end + 1]) @ u).mean() / 2)

    data = {}
    for role, name in enumerate(("A", "M")):
        take = rows[:, 0] == role
        p, _ = score.point(coeff[take], (rows[:, 5] - rows[:, 4])[take], y[take])
        count = int(np.sum(y[take] == 1))
        data[name] = dict(
            total=len(p),
            expect=float(p.sum()),
            positive=count,
            count_tail=score.tail(p, count),
        )
    return dict(
        pp=meter(before),
        blank=meter(tape),
        expected=float(step @ u),
        se=float(np.sqrt(3 / end)),
        cost=float(step @ step / 12),
        check=check,
        max_errors=err,
        clocks=data,
        changed=int(np.count_nonzero(y != old)),
        signs="".join("+" if i == 1 else "-" for i in y),
    )


def report(raw, off):
    if s.digest(raw / "manifest.json") != s.digest(forecast.VIEW / "manifest.json"):
        raise ValueError("changed source-on archive")
    return dict(
        manifest=json.loads((off / "manifest.json").read_bytes()),
        panels={k: one(k, raw, off) for k in BOOK},
    )


if __name__ == "__main__" and sys.argv[1] == "read":
    print(json.dumps(report(*map(Path, sys.argv[2:])), indent=1, allow_nan=False))
