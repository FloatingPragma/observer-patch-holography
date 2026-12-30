"""Repeated purchases by the same unknown buyer on a continuing source preparation."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
ACQUIRE = run_path(str(HERE / "acquire.py"))
LAB, N = ACQUIRE["LAB"], ACQUIRE["N"]


def train(level):
    _, sites, _, preps = ACQUIRE["specimens"](level)
    a, b, y, z = sites[:4]
    total = {1: 6144, 2: 768}[level]
    data = []
    for source in ("blank", "direct", f"{a}/1", f"{b}/3"):
        opening = preps[source][2]
        for buyer in (a, b):
            bank = N["reserve"](opening, {buyer: total})
            shots = []
            for _ in range(total // 384):
                start = {h: int(bank.debit[h] + bank.credit[h]) for h in (y, z, buyer)}
                N["advance_reserved"](bank, {buyer: 384})
                assert bank.settled
                shots.append(
                    {
                        str(h): bank.words(h)[k:].tobytes().hex()
                        for h, k in start.items()
                    }
                )
            data.append(dict(source=source, buyer=buyer, pulses=shots))
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    data = {level: train(level) for level in (1, 2)}
    LAB["archive"](HERE / "train.json.gz", data, bool(sys.argv[1:]))
