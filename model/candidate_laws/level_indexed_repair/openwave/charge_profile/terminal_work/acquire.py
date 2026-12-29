"""Read affordable work at three passive outlets of the previously assayed emitter."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path
import runpy


HERE = Path(__file__).resolve().parent
PI = HERE.parents[2] / "experiments/particle_identification"
READINESS = PI / "joint/target_sign/transport/interference/retained/readiness"
R = runpy.run_path(str(READINESS / "acquire.py"))
LAB, OLD, post = (R[key] for key in ("LAB", "OLD", "post"))
T, A, B, REFERENCE_TERMINAL, Z = (R[key] for key in ("T", "A", "B", "RECEIVER", "Z"))
PILOTS = {A: 32676988, B: 32676894, REFERENCE_TERMINAL: 32676882}


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def turns(bank, ids, site, number):
    before = LAB["counts"](bank)
    if number:
        assert LAB["mounted"](bank, [ids[site]] * (3 * number)) == 0
    return LAB["delta"](bank, before)


def spend(bank, ids, site):
    before = LAB["counts"](bank)
    status = []
    for _ in range(64):
        result = int(LAB["mounted"](bank, [ids[site]]))
        status.append(result)
        if result == 8:
            return LAB["delta"](bank, before), status
        assert result == 0
    raise AssertionError(f"No refusal at {site} within this instrument's work range")


def meter(bank, ids, terminal, extra):
    pilot = PILOTS[terminal]
    # This covers all turns even at a vacant pilot with no money returned.
    # Park the unused funds off the apparatus so every fork gets the same budget.
    grants = [pilot] * (1 + 3 * (2 + extra)) + [Z] * (3 * (2 - extra))
    branch = post(bank, ids, grants)
    calibration = turns(branch, ids, pilot, extra)
    opening = turns(branch, ids, pilot, 1)
    work, status = spend(branch, ids, terminal)
    closing = turns(branch, ids, pilot, 1)
    for receipts, count in ((calibration, extra), (opening, 1), (closing, 1)):
        assert len(bytes.fromhex(receipts.get(str(terminal), ""))) == count
    return dict(
        calibration=calibration,
        opening=opening,
        work=work,
        closing=closing,
        status=status,
    )


def exposure(bank, ids, donor, dose, maximum_dose):
    # During these turns T never pays. Each full three-door donor turn
    # deposits one unit at each of its three neighbours, including T.
    branch = post(bank, ids, [donor] * (3 * dose) + [Z] * (3 * (maximum_dose - dose)))
    donation = turns(branch, ids, donor, dose)
    assert len(bytes.fromhex(donation.get(str(T), ""))) == dose
    arms = dict(donation=donation)
    for name in ("released", "shut"):
        fork = post(branch, ids, [])
        issue, attempts = spend(fork, ids, T) if name == "released" else ({}, [])
        if name == "released":
            assert attempts == [0] * dose + [8]
        gains = (0,) if name == "released" else (0, 1, 2)
        arms[name] = dict(
            issue=issue,
            attempts=attempts,
            meters={
                f"{site}/{extra}": meter(fork, ids, site, extra)
                for site, extra in product(PILOTS, gains)
            },
        )
    return arms


def terminal_roster(bare, ids, roster):
    sphere = R["SPHERE"]
    mesh = bare.a
    physical = {index: site for site, index in ids.items()}
    issuers = {T, *PILOTS, *PILOTS.values()}
    endpoints = issuers | {
        v for u in issuers for v in sphere.chart(u) if not sphere.drain(v // 2)
    }
    extended = dict(roster)
    for site in endpoints:
        index = ids[site]
        doors = list(sphere.chart(site))
        installed = [mesh.sink if sphere.drain(v // 2) else ids[v] for v in doors]
        assert list(mesh.near[index]) == installed
        payers = [physical[int(v)] for v in mesh.priority[index] if v >= 0]
        assert set(payers) == {v for v in doors if not sphere.drain(v // 2)}
        record = [doors, payers]
        if str(site) in roster:
            assert roster[str(site)] == record
        extended[str(site)] = record
    return extended


def acquire(width, doses=range(4)):
    reporters = load(PI / "joint/recurring_charge/books.json.gz")["reporters"]
    early = load(READINESS.parent / "books.json.gz")
    archive = load(READINESS / "books.json.gz")
    priorities = []
    for priority in range(2):
        bare, ids, roster = LAB["apparatus"](width, priority, False, reporters)
        assert roster == archive[priority]["roster"]
        for terminal, pilot in PILOTS.items():
            assert set(roster[str(pilot)][0]) & {T, A, B, REFERENCE_TERMINAL} == {
                terminal
            }
        cases = {}
        for mode, sign in product(("live", "direct"), (-1, 0, 1)):
            bank, prefix = OLD["prepare"](bare, ids, reporters, mode, sign)
            old = early[f"{priority}/{mode}/{sign}"]
            assert prefix == old["start"]
            bank = post(bank, ids, [A] * 3)
            aligned = [OLD["attempt"](bank, ids, A) for _ in range(3)]
            if mode == "live":
                assert aligned == old["aligned"]["turn"]
            bank = post(bank, ids, [T] * 3 + [Z] * 3)
            before = LAB["counts"](bank)
            spent_status = R["allow"](bank, ids, T, 16)
            assert spent_status == sorted(spent_status) and spent_status[-1] == 8
            spent = LAB["delta"](bank, before)
            signed = archive[priority]["cases"][f"{mode}/{sign}/3"]
            assert spent == signed["spent"]
            assert R["cut"](bank, ids, reporters) == signed["cuts"][0]
            cases[f"{mode}/{sign}"] = dict(
                spent=spent,
                arms={
                    f"{donor}/{dose}": exposure(bank, ids, donor, dose, max(doses))
                    for donor, dose in product((A, B), doses)
                },
            )
        priorities.append(
            dict(
                roster=roster,
                meterRoster=terminal_roster(bare, ids, roster),
                cases=cases,
            )
        )
    return dict(
        rows=["OW-01", "OW-20"],
        pilots={str(k): v for k, v in PILOTS.items()},
        priorities=priorities,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--held", action="store_true", help="Test doses four through six."
    )
    parser.add_argument(
        "--record", action="store_true", help="Create a missing archive."
    )
    args = parser.parse_args()
    doses = range(4, 7) if args.held else range(4)
    records = acquire(5, doses)
    assert records == acquire(9, doses)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("held-books.json.gz" if args.held else "books.json.gz")
    if args.record and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        f"Both intake priorities and both physical collars agree on {288 * len(doses):,} terminal windows."
    )
