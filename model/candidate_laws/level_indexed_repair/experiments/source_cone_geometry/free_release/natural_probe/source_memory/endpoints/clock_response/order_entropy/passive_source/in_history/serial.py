"""Two successive free-probe releases at the same observer, with no reset between words."""

import argparse
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SET = run_path(str(HERE / "acquire.py"))
A, M, LAB = (SET[name] for name in ("A", "M", "LAB"))


def run(level, offset):
    _, chart, sites, dose, *_ = M["calibration"](level)
    a, b, _, _, receiver = sites[:5]
    opening = A["specimens"](level)[-1][f"{a}/1"][2]
    histories = {}
    for left, right in M["PAIR"]:
        bank = opening
        steps, pulses, dates = [], [], []
        for order in (left, right):
            for j, buyer in enumerate((a, b) if order == 0 else (b, a)):
                nxt = A["release"](bank, buyer, dose + offset)
                steps.append(A["fresh"](bank, nxt, [receiver]).get(str(receiver), ""))
                bank = nxt
                if j == 0:
                    dates.append(
                        [int(bank.credit[receiver]), int(bank.debit[receiver])]
                    )
                    shot = A["release"](bank, receiver, 1)
                    pulses.append(A["fresh"](bank, shot, chart))
                    bank = shot
        local = A["fresh"](opening, bank, [receiver])[str(receiver)]
        histories[f"{left}{right}"] = dict(
            source=steps, pulses=pulses, dates=dates, own=local
        )
    return dict(
        receiver=receiver,
        dose=dose + offset,
        opening=[int(opening.credit[receiver]), int(opening.debit[receiver])],
        histories=histories,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--middle", action="store_true")
    opt = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    sizes = (1,) if opt.middle else (0, 2)
    data = {
        f"{level}/{offset}": run(level, offset) for level in (1, 2) for offset in sizes
    }
    LAB["archive"](
        HERE / ("middle.json.gz" if opt.middle else "serial.json.gz"), data, opt.record
    )
