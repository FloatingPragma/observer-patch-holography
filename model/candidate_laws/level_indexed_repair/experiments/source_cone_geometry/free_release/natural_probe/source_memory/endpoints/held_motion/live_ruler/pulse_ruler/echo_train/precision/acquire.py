"""Reserve 257 acknowledged transfers on two independently paid endpoint clocks."""

import argparse
from dataclasses import replace
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TRAIN = run_path(str(HERE.parent / "acquire.py"))
FORK = run_path(str(HERE.parents[1] / "fork.py"))


def capacity(bank, grants):
    import numpy as np
    from engine import totals

    stock = bank.a.stock.copy()
    for h, n in grants.items():
        stock[h] += n
    _, _, sent = totals(replace(bank.a, stock=stock))
    incoming = np.zeros(len(stock), dtype=np.int64)
    np.add.at(incoming, bank.a.near.ravel(), sent.ravel())
    incoming[-1] = 0
    return int(
        incoming.sum() + sent.sum() + 16 * max(1, incoming[0], incoming[bank.a.bea])
    )


def survey(bank, chart, a, b, n):
    route = TRAIN["route"](chart, a, b)
    watched = set(route) | {h for v in (a, b) for h in chart[v][1] if h in chart}
    output = []
    modes = ("on", "wait", "break") if n == 257 else ("on",)
    for mode in modes:
        stride = len(route) - 1 + int(mode == "wait")
        grants = {h: 3 * (n * stride + 5) for h in watched}
        needed = capacity(bank, grants)
        if needed > 160 * 1024**2:
            raise MemoryError(
                f"One reserved journal/clock pair needs {needed} bytes before copying."
            )
        routes = (route, route[::-1]) if n == 257 else (route,)
        for path in routes:
            shot = TRAIN["expose"](
                bank, chart, path, mode, common_funding=grants, count=n
            )
            shot["reservationBytes"] = needed
            output.append(shot)
    return output


def run(level, n):
    if level == 2:
        chart, _, _, states = TRAIN["CLOCK"]["specimens"](2)
        return dict(
            chart=chart,
            cases={
                name: dict(pulses=survey(states[name][2], chart, 276, 283, n))
                for name in ("blank", "direct")
            },
        )
    return FORK["acquire"](
        14, lambda bank, chart, homes: survey(bank, chart, homes[1], homes[0], n)
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("level", type=int, choices=(2, 202))
    cli.add_argument("count", type=int, choices=(257, 1025))
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    TRAIN["CLOCK"]["LAB"]["archive"](
        HERE / f"echo-{args.level}-{args.count}.json.gz",
        run(args.level, args.count),
        args.record,
    )
    print(args.level, args.count, "clock trains replayed", flush=True)
