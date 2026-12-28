"""Acquire same-station charge assays, scattered transfers and optical threshold reports."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
NATIVE = runpy.run_path(str(HERE.parent / "nested/acquire.py"))
prepare, Settlement, station_map, records, mounted, reserve, admit = (
    NATIVE[k] for k in ("prepare", "Settlement", "station_map", "records", "mounted",
                        "reserve", "advance_reserved")
)
OPTICS = HERE.parents[2] / "experiments/particle_identification/photon/resonance"
THRESHOLDS = (1, 10, 99, 101, 125, 130, 210, 250, 350, 399, 401)
TARGET, DETECTOR, BEAM, PILOT, REFERENCE, MARKER = 8, 5, 25, 16, 0, 11
SHUTTERS = ("dark", "reference", "target", "both")


def pay(bank, station, count=1):
    for _ in range(count):
        if mounted(bank, station):
            raise RuntimeError(f"Station {station} failed to pay")


def assay(start):
    bank = reserve(start, {TARGET: 2})
    admit(bank, {TARGET: 2}, limit=0)
    before = bank.debit + bank.credit
    while True:
        status = mounted(bank, TARGET)
        if status == 8:
            return records(bank, before)
        if status:
            raise RuntimeError(f"Assay failed with {status}")


def report(bank, first):
    # Every threshold gets its own funded assay of the same cut.
    funds = {DETECTOR: 4, MARKER: 4}
    trial = reserve(bank, funds)
    admit(trial, funds, limit=0)
    before = trial.debit + trial.credit
    senders = (DETECTOR, MARKER) if first else (MARKER, DETECTOR)
    for source in senders:
        pay(trial, source, 3)
    return records(trial, before)


def drive(start, reference, kind):
    upfront = {"buffered": 1, "return": 0, "burst6": 6, "burst3": 3}[kind]
    budget = 18 if kind == "burst6" else 12
    funds = {BEAM: budget, PILOT: 36, REFERENCE: 3}
    # Vacant steering stations need one extra unit to complete their last turn.
    funds = {station: n+1 for station, n in funds.items()}
    trial = reserve(start, funds)
    admit(trial, funds, limit=0)
    before = trial.debit + trial.credit
    pay(trial, BEAM, 3*upfront)
    emission = None
    rail = 0
    for count in ((5, 4, 3) if reference == "ack" else (6, 4, 3)):
        for _ in range(count):
            rail += 1
            payer = REFERENCE if rail == reference else PILOT
            pay(trial, payer, 3)
        if kind in ("buffered", "return"):
            pay(trial, BEAM, 3)
        # Fork every candidate departure; select its pre-issue assay using
        # the actual subsequent bilateral target-to-detector receipt.
        pre_issue = assay(trial)
        prior = int(trial.credit[DETECTOR])
        pay(trial, TARGET)
        if trial.credit[DETECTOR] > prior:
            assert emission is None
            emission = pre_issue
            if reference == "ack":
                pay(trial, DETECTOR)
                pay(trial, REFERENCE, 3)
    assert emission is not None and trial.credit[DETECTOR] == start.credit[DETECTOR]+14
    return trial, records(trial, before), emission


def scatter(trial, science, emission, step, priority):
    senders = [priority[DETECTOR][b-3] for b in bytes.fromhex(science[str(DETECTOR)]) if b >= 3]
    powers = {}
    for shutter in SHUTTERS:
        allowed = {"dark": (), "target": (TARGET,), "reference": (REFERENCE,),
                   "both": (TARGET, REFERENCE)}[shutter]
        amplitude = 0j
        for s in senders:
            amplitude = amplitude*step + int(s in allowed)
        powers[shutter] = {str(c): report(trial, abs(amplitude)**2 > c/100) for c in THRESHOLDS}
    return {"science": science, "after": assay(trial), "emission": emission, "power": powers,
            "erased250": report(trial, sum(s in (REFERENCE, TARGET) for s in senders) > 2.5)}


def collect(reverse, step):
    a = prepare(0, seed=1879, placement=1, stock=1, reverse_priority=reverse)
    doors = station_map(a)
    priority = a.priority[:38].tolist()
    hand = a.hand.copy()
    hand[TARGET] = doors[TARGET].index(25)
    hand[DETECTOR] = doors[DETECTOR].index(REFERENCE)
    initial = Settlement(replace(a, stock=np.zeros_like(a.stock), hand=hand, mask=a.mask*0))
    initial.advance()
    cases = {}
    for dose in range(4):
        grants = {station: 1 for station in (12, 18, 24)[:3-dose]}
        if dose:
            grants[TARGET] = dose
        start = reserve(initial, grants)
        admit(start, grants)
        assert start.settled and start.credit[DETECTOR] == 0
        trials = {}
        for kind in (("buffered", "return", "burst6", "burst3") if dose else ("buffered", "burst6")):
            for reference in (1, 10, "ack"):
                trial, science, emission = drive(start, reference, kind)
                trials[f"{kind}/{reference}"] = scatter(trial, science, emission, step, priority)
                if kind == "burst3" and reference == 1:
                    held, outward, emitter = drive(trial, 10, kind)
                    repeated = {"science": outward, "atEmission": emitter, "after": assay(held),
                                "twoTrains": records(held, start.debit+start.credit)}
        cases[str(dose)] = {"opening": records(start, initial.credit + initial.debit),
                             "before": assay(start), "trials": trials}
        if dose:
            cases[str(dose)]["consecutive"] = repeated
    return {"doors": doors, "priority": priority, "cases": cases}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    step = runpy.run_path(str(OPTICS / "acquire.py"))["radial_step"]()[4]
    raw = json.dumps({p: collect(p == "reversed", step) for p in ("ordinary", "reversed")},
                     sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced the two priorities, independent target assays and paid threshold reports.")
