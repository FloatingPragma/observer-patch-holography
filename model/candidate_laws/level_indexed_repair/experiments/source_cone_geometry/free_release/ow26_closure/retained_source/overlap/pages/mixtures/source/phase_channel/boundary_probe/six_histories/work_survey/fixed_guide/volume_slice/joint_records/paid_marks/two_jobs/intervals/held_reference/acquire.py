"""Continue the original driver and commission both orders on fresh restored copies."""

from itertools import pairwise
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
JOBS = HERE.parents[1]
SIX = next(p for p in HERE.parents if p.name == "six_histories")
DRIVER = run_path(str(SIX / "acquire.py"))
OLD = run_path(str(JOBS / "run.py"))
RELAY = run_path(str(JOBS.parent / "acquire.py"))
load = OLD["load"]


def extend():
    read = DRIVER["READ"]
    _, _, _, original = read["source_books"]()
    previous = load(SIX / "books.json.gz")["5"]
    first = load(DRIVER["SOURCE"] / "books.json.gz")["5"]
    w, p = previous["w"], previous["peer"]
    windows = {}

    def follow(arm, initial, receiver, interior, loc, give, words, pages):
        if arm != "00":
            return
        assert receiver == w
        for mode in ("ordinary", "early"):
            bank = initial
            if mode == "early":
                bank = give(initial, [p])
                assert words(bank, initial) == first["pilot"]["early"]
                prior = first["early"]
            else:
                prior = [f for _, f in original["5"]["flights"][arm]["shots"]] + first[
                    "later"
                ]
            prior = prior + sum(
                (
                    previous["windows"][f"{mode} {s}"]["driver"]
                    for s in ("49-72", "73-96")
                ),
                [],
            )
            assert len(prior) == 96
            for old in prior:
                new = give(bank, [w])
                assert words(new, bank) == old
                bank = new
            for label in ("97-120", "121-144"):
                start = [int(bank.credit[loc(h)]) for h in (w, p)]
                frames = []
                for _ in range(24):
                    new = give(bank, [w])
                    frames.append(words(new, bank))
                    bank = new
                windows[f"{mode} {label}"] = {
                    "start": start,
                    "end": [int(bank.credit[loc(h)]) for h in (w, p)],
                    "driver": frames,
                }

    mounted = DRIVER["BASE"]["LAB"]["capture"](5, modes=("both",), on_launch=follow)
    return windows, previous["roster"] | mounted["roster"], w, p


def capture(calibration=False):
    from engine import Settlement

    if calibration:
        previous = load(SIX / "books.json.gz")["5"]
        roster, w, p = (previous[key] for key in ("roster", "w", "peer"))
        windows = {
            f"{mode} 49-72": {
                k: previous["windows"][f"{mode} 49-72"][k]
                for k in ("driver", "start", "end")
            }
            for mode in ("ordinary", "early")
        }
    else:
        windows, roster, w, p = extend()
    rig = RELAY["J"]["MOUNT"](5)
    give, loc, homes = (rig[k] for k in ("give", "loc", "homes"))
    src, survey = rig["src"], rig["panel"]
    panel = load(JOBS / "jobs.json.gz")["5"]
    dates = load(RELAY["DATES"])["5"]["tests"]
    hubs, writers, z = src["hubs"], panel["writers"], panel["z"]
    primed = give(Settlement(rig["mesh"]).advance(), hubs)
    rails = list(zip(writers, hubs, (7, 5), strict=True))

    def record(before, after):
        lo, hi = before.credit + before.debit, after.credit + after.debit
        return {
            str(homes[i]): after.words(i)[int(lo[i]) : int(hi[i])].tobytes().hex()
            for i in np.flatnonzero(lo != hi)
        }

    def measure(words, early):
        bank = primed
        frames = []

        def deliver(sites):
            nonlocal bank
            previous = bank
            bank = give(bank, sites)
            assert bank.settled
            frames.append(record(previous, bank))

        deliver(hubs if early else [])
        for bits in words:
            deliver(
                [
                    h
                    for b, hub, group in zip(bits, hubs, src["groups"], strict=True)
                    for h in ([hub] * 3 if b == "1" else group)
                ]
            )
        deliver([] if early else hubs)
        deliver([h for h in survey["callers"] for _ in range(4)])
        for i in range(len(survey["path"]) // 2):
            deliver(
                [
                    h
                    for h in (survey["path"][i], survey["path"][-1 - i])
                    for _ in range(4)
                ]
            )
            if all(bank.page[loc(w), slot] for slot in (0, 7)):
                break
        date = dates["/".join(words)]["ordinary"]
        selected = []
        for i, (holder, writer, stamp) in enumerate(date["meters"]):
            actual, author = divmod(
                int(bank.page[loc(holder), (0, 7)[i // 3]]), 1 << 32
            )
            assert author and homes[author - 1] == writer and actual == stamp == 3
            if i % 3 == actual - 2:
                selected.append(holder)
        deliver([h for h in selected for _ in range(16)])
        assert int(bank.credit[loc(z)]) == 17
        book = OLD["J"]["tapes"](frames)
        bits = [
            OLD["R"]["meter"](book[h], h, donor, panel["roster"])
            for h, donor in zip(writers, hubs, strict=True)
        ]
        request = RELAY["forward"](bank, rig, record, bits, rails, False, False)
        return {"frames": frames, "request": request}

    specimens = {}
    for window in windows.values():
        sequence, end = DRIVER["READ"]["settings"](
            window["driver"], w, p, roster, window["start"]
        )
        assert list(end) == window["end"]
        shots = window["shots"] = []
        for i, (a, b) in enumerate(pairwise(sequence)):
            if a[0] == b[0] or a[1] == b[1]:
                continue
            names = []
            for words in ((a, b), (b, a)):
                for mode in ("EE", "LL"):
                    observed = measure(words, mode == "EE")
                    name = f"{'/'.join(words)} {mode}"
                    assert observed == specimens.setdefault(name, observed)
                    names.append(name)
            shots.append([i, names])
    return {
        "windows": windows,
        "specimens": specimens,
        "roster": roster,
        "w": w,
        "peer": p,
    }


if __name__ == "__main__":
    options = set(sys.argv[1:])
    if not __debug__ or not options <= {"--calibration", "--record"}:
        raise SystemExit("Use assertions; --record creates a missing archive.")
    calibration = "--calibration" in options
    data = capture(calibration)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / ("calibration.json.gz" if calibration else "books.json.gz")
    if "--record" in options:
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(dest.read_bytes())
    print(
        sum(4 * len(v["shots"]) for v in data["windows"].values()),
        "native two-job specimens verified",
    )
