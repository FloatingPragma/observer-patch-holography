"""Hold the same unit at the same catcher with and without an earlier payment route."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
STATIONS = ((4, 47, "a"), (43, 91, "b"))


def load(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def differences(before, after):
    return {int(i): int(after[i] - before[i]) for i in np.flatnonzero(before != after)}


def spend_at(final, h, reserve, rig, clock):
    """Read a catcher's full payable balance on a separate copy, without any grant."""
    bank = reserve(final, {})  # ordinary post-probe bank, same complete stock
    start = rig["point"](bank)
    n = 0
    while True:
        try:
            rig["pay"](bank, array("i", [h]))
        except RuntimeError as e:
            assert str(e) == "native payment failed (8)"  # retained resident unit
            break
        n += 1
    assert n == int(final.stock[h]) - 1 and int(bank.stock[h]) == 1
    notes = clock["events"](bank, final, h)
    peers = sorted(set(row[3] for row in notes))
    answers = [e for p in peers for e in clock["events"](bank, final, p)]
    assert (
        notes and len(notes) == len(answers) == n or not n and not notes and not answers
    )
    assert sorted((x[4], x[5]) for x in notes) == sorted((x[4], x[5]) for x in answers)
    assert all(e[2] == "send" for e in notes) and all(
        e[2:4] == ["receive", h] for e in answers
    )
    return dict(
        paid=n, nextNativeStatus=8, receipts=answers, words=rig["since"](bank, start)
    )


def check(base):
    clock = run_path(str(base / "acquire.py"))
    law = next(p for p in base.parents if p.name == "level_indexed_repair")
    tools = clock["study"](law)
    cut, relay, setup, rig, fields, view, native = tools
    reserve = setup["radial"]["reserve"]
    region = next(c[2][8][0] for c in rig["cases"]() if c[0] == "1500/0/annulus")
    survey = load(relay["SURVEY"] / "books.json.gz")
    earlier = load(base / "weighed_source/books.json.gz")
    result = {}
    for arm, m, pre, *_ in setup["prefix"]["prepared_frames"]():
        if arm != "annulus" or m not in (10, 11):
            continue
        bank = reserve(pre, {229: 288})
        for j in (0, 1):
            mark = relay["fund"](bank, {229: 144})
            setup["move"](bank, {229: 144}, ring=region)
            assert (
                rig["since"](bank, mark)
                == survey[f"1500/{m}/annulus"]["calls"]["229/open"][j]
            )
        starts = {}
        ends = {}
        probes = {}
        prices = {}
        result[m] = {}
        for code, u, h, mode in [("off", None, None, "blank")] + [
            (letter, source, gate, kind)
            for source, gate, letter in STATIONS
            for kind in ("routed", "direct")
        ]:
            grants = {} if u is None else {u if mode == "routed" else h: 1}
            sample = reserve(bank, grants)
            mark = rig["point"](sample)
            if grants:
                relay["fund"](sample, grants)
                if mode == "routed":
                    setup["move"](sample, grants, ring=region)
            gathered = rig["since"](sample, mark)
            if mode == "routed":
                (receipt,) = clock["events"](sample, bank, h)
                assert receipt[2] == "receive"
                sender = receipt[3]
                assert any(
                    e[2:4] == ["send", h] and e[4:] == receipt[4:]
                    for e in clock["events"](sample, bank, sender)
                )
            else:
                assert gathered == {}
                receipt = None
            expected = {} if h is None else {h: 1}
            assert differences(bank.stock, sample.stock) == expected
            assert sample.remaining == bank.remaining
            assert np.array_equal(sample.mask, bank.mask)
            assert sample.progress[0] == bank.progress[0]
            assert all(
                np.array_equal(getattr(sample, field), getattr(bank, field))
                for field in ("near", "priority")
            )
            # Preserve a reference to the ordinary probe fork; use the exact published
            # instrument with no edits to its active service or its funding.
            captured = []

            def capture(parent, extras):
                fork = reserve(parent, extras)
                captured.append(fork)
                return fork

            traced_setup = dict(setup, radial=dict(setup["radial"], reserve=capture))
            traced = (cut, relay, traced_setup, rig, fields, view, native)
            output = clock["run_probe"](sample, False, True, traced)
            (final,) = captured
            assert (
                output["grants"] == {26: 11, 144: 10}
                and output["absorbed"] == 21
                and not output["threeAt66"]
            )
            assert differences(sample.stock, final.stock) == {sample.a.sink: 21}
            reference = "off" if mode in ("direct", "blank") else code
            assert output["words"] == earlier[f"{m}/{reference}"]["words"]
            endpoint_origins = {
                str(k): clock["origin"](sample, k) for k in (15, 30, 45, 66)
            }
            assert (
                json.loads(json.dumps(endpoint_origins))
                == earlier[f"{m}/{reference}"]["origins"]
            )
            key = "blank" if not h else f"{mode}{h}"
            starts[key] = sample.stock.copy()
            ends[key] = final.stock.copy()
            probes[key] = output["words"]
            prices[key] = {
                p: spend_at(final, p, reserve, rig, clock) for _, p, _ in STATIONS
            }
            equal_to_blank = output["words"] == probes["blank"]
            touched = sorted(
                set(
                    int(k)
                    for k in (set(output["words"]) | set(probes["blank"]))
                    if output["words"].get(k) != probes["blank"].get(k)
                )
            )
            result[m][key] = dict(
                grants=grants,
                catcherReceipt=receipt,
                sourceBooks=gathered,
                stockDeltaBefore=differences(starts["blank"], starts[key]),
                stockDeltaAfter=differences(ends["blank"], ends[key]),
                paidProbeHomeBooksEqualToBlank=equal_to_blank,
                changedProbeBooks=touched,
                handChangesBeforeProbe=differences(bank.hand, sample.hand),
                postProbeSpending=prices[key],
                freshProbeEntries=output["totalNewEntries"],
            )
            print(
                m,
                key,
                output["totalNewEntries"],
                equal_to_blank,
                sorted((p, v["paid"]) for p, v in prices[key].items()),
                flush=True,
            )
        for _, h, _ in STATIONS:
            a, b = f"routed{h}", f"direct{h}"
            assert np.array_equal(starts[a], starts[b]) and np.array_equal(
                ends[a], ends[b]
            )
            assert probes[b] == probes["blank"] and probes[a] != probes[b]
            for _, p, _ in STATIONS:
                assert (
                    prices[a][p]["paid"]
                    == prices[b][p]["paid"]
                    == prices["blank"][p]["paid"] + int(h == p)
                )
        result[m]["profile"] = dict(
            registersIncludingSink=len(bank.stock),
            preSink=int(starts["blank"][-1]),
            postSink=int(ends["blank"][-1]),
            blankBefore=starts["blank"].tolist(),
            blankAfter=ends["blank"].tolist(),
        )
        if len(result) == 2:
            break
    assert set(result) == {10, 11}
    return result


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--base", type=Path, default=HERE.parents[1])
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Run with assertions.")
    value = json.dumps(
        check(args.base.resolve()), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "measurements.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(value, mtime=0))
    assert gzip.decompress(path.read_bytes()) == value
    print(
        "Verified both complete stock profiles, all probe words, and both catchers' payable balances on all ten arms."
    )
