"""Extend the native W/peer driver and deliver the observed adjacent dates to Z."""

import gzip
import json
import sys
from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
PHASE = HERE.parents[1]
SOURCE = PHASE.parent
BASE = run_path(str(SOURCE / "acquire.py"))
READ = BASE["R"]
CHANNEL = run_path(str(PHASE / "read.py"))
MOUNT = run_path(str(SOURCE / "survey/adaptive/acquire.py"))["mount"]
load = READ["load"]


def capture(width, source, panel, original, earlier):
    from engine import Settlement

    window = {}
    closing = {}
    ends = {}
    w = panel["path"][len(panel["path"]) // 2]
    p = panel["roster"][str(w)]["doors"][1]
    start = READ["initial_credits"](source, panel, "00", "both", w, p)

    def driver(arm, initial, receiver, interior, loc, pay, words, pages):
        if arm != "00":
            return
        assert w == receiver
        for mode in ("early", "ordinary"):
            bank = initial
            if mode == "early":
                bank = pay(initial, [p])
                assert words(bank, initial) == earlier["pilot"]["early"]
            old = (
                earlier["early"]
                if mode == "early"
                else (
                    [s[1] for s in original["flights"][arm]["shots"]] + earlier["later"]
                )
            )
            assert len(old) == 48
            for i, prior in enumerate(old):
                nxt = pay(bank, [w])
                assert words(nxt, bank) == prior
                bank = nxt
            for label in ("49-72", "73-96"):
                before = [int(bank.credit[loc(h)]) for h in (w, p)]
                frames = []
                for _ in range(24):
                    nxt = pay(bank, [w])
                    frames.append(words(nxt, bank))
                    bank = nxt
                end = [int(bank.credit[loc(h)]) for h in (w, p)]
                window[f"{mode} {label}"] = {
                    "start": before,
                    "end": end,
                    "driver": frames,
                }
            if mode == "ordinary":
                saved = pay(bank, [p])
                closing.update(words(saved, bank))
                bank = saved
            ends[mode] = bank

    registered = BASE["LAB"]["capture"](int(width), modes=("both",), on_launch=driver)
    assert np.array_equal(ends["early"].credit, ends["ordinary"].credit)
    for field in ("debit", "stock", "hand"):
        assert np.array_equal(
            getattr(ends["early"], field), getattr(ends["ordinary"], field)
        )
    assert start[0] == 1 and len(closing) > 0
    roster = original["roster"] | earlier["extra_roster"] | registered["roster"]
    rig = MOUNT(int(width))
    give, loc, homes = (rig[k] for k in ("give", "loc", "homes"))
    primed = give(Settlement(rig["mesh"]).advance(), source["hubs"])
    (z,) = (h for h in homes if str(h).endswith("364096"))
    standard = load(PHASE / "dates.json.gz")[width]["tests"]
    pilots = CHANNEL["date_decoder"](standard["00/00"], z)
    path = panel["path"]

    def input_stage(bank, bits):
        grants = []
        for bit, hub, group in zip(bits, source["hubs"], source["groups"], strict=True):
            grants.extend(group if bit == "0" else [hub] * 3)
        assert len(grants) == 6
        child = give(bank, grants)
        donors = {}
        for hub in source["hubs"]:
            i = loc(hub)
            cut = int(bank.credit[i] + bank.debit[i])
            donors[str(hub)] = child.words(i)[cut:].tobytes().hex()
        assert CHANNEL["donor_bits"](donors, source["hubs"]) == tuple(map(int, bits))
        return child

    def full_report(s, x):
        bank = input_stage(input_stage(primed, s), x)
        bank = give(bank, source["hubs"])
        bank = give(bank, [h for h in panel["callers"] for _ in range(4)])
        for i in range(len(path) // 2):
            bank = give(bank, [h for h in (path[i], path[-1 - i]) for _ in range(4)])
            if all(bank.page[loc(w), j] for j in (0, 7)):
                break
        assert all(bank.page[loc(w), j] for j in (0, 7))
        refs = standard[f"{s}/{x}"]["ordinary"]
        funded = []
        for i, (holder, author, stamp) in enumerate(refs["meters"]):
            side, role = divmod(i, 3)
            measured, issuer = divmod(
                int(bank.page[loc(holder), (0, 7)[side]]), 1 << 32
            )
            assert issuer and homes[issuer - 1] == author and measured == stamp
            if role == measured - 2:
                funded.extend([holder] * 16)
        assert len(funded) == 32
        end = give(bank, funded)
        baseline = bank.credit + bank.debit
        actual = {
            str(homes[k]): end.words(k)[int(baseline[k]) :].tobytes().hex()
            for k in np.flatnonzero(end.credit + end.debit != baseline)
        }
        assert actual == refs["words"]
        word = actual[str(z)]
        dates = CHANNEL["decode"](CHANNEL["receipts"](word), pilots)
        assert dates == tuple(int(a) + int(b) for a, b in zip(s, x, strict=True))
        return int(bank.credit[loc(z)]), word

    for label, block in window.items():
        seq, end = READ["settings"](block["driver"], w, p, roster, block["start"])
        assert list(end) == block["end"]
        counts = Counter()
        reports = []
        for a, b in pairwise(seq):
            opening, raw = full_report(a, b)
            assert block.setdefault("z_open", opening) == 9
            reports.append(raw)
            if a[0] != b[0] and "1" in (a[1], b[1]):
                counts[a + "/" + b] += 1
        block["reports"] = reports
        print(
            width,
            label,
            len(reports),
            "adjacent reports; six-history counts",
            dict(sorted(counts.items())),
        )
    return {
        "w": w,
        "peer": p,
        "z": z,
        "roster": roster,
        "windows": window,
        "closing_peer": closing,
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    source, _, panels, controls = READ["source_books"]()
    original = load(SOURCE / "books.json.gz")
    books = {
        width: capture(width, source, panel, controls[width], original[width])
        for width, panel in panels.items()
    }
    raw = json.dumps(books, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
