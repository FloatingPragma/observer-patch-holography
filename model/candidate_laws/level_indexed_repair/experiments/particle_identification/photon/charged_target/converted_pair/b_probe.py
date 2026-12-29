"""Read a line and its branched extension at the same optical catcher."""

from collections import Counter
from dataclasses import replace
import ctypes
import gzip
import hashlib
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OPEN = run_path(str(HERE / "opened_x.py"))
from engine import FIELDS, View, native  # noqa: E402

LAB, EXP, DRIVE, L, R, B, D, X, N = (
    OPEN[k] for k in ("LAB", "EXP", "DRIVE", "L", "R", "B", "D", "X", "N")
)
T = DRIVE["T"]
PATH = [T, B, D, X, R]
ALL = [*PATH, N]
RECEIVER, K = 32670725, 32670726
PROBES = {
    "line": {"workers": PATH, "warm": 21, "period": 144},
    "branch": {"workers": ALL, "warm": 21, "period": 368},
}
DOSES = {
    "empty": [],
    "T": [T],
    "2T": [T, T],
    "R": [R],
    "2R": [R, R],
    "D": [D],
    "X": [X],
    "3D": [D, D, D],
    "N": [N],
    "B": [B],
    "2B": [B, B],
    "3T": [T, T, T],
    "8T": [T] * 8,
    "B+X+N": [B, X, N],
    "B+X": [B, X],
}
nn = LAB["peers"]
assert set(nn(RECEIVER)) & set(ALL) == {R}
assert K in nn(RECEIVER) and not set(nn(K)) & set(ALL)
VERIFIED = LAB["load"](HERE / "opened_x.json.gz")["flights"]


def bank_prices(bank, ids):
    return {u: EXP["assay"](bank, ids, u) for u in ALL}


def doors(prices):
    return "".join(str((free or [paid])[0][0]) for free, _, paid in prices.values())


def observe(cut, ids, extra, probe):
    workers = [ids[u] for u in probe["workers"]]
    drive, pilot, receiver = (ids[u] for u in (T, K, RECEIVER))
    shots = probe["warm"] + 2 * probe["period"]
    inputs = [ids[u] for u in extra]
    budget = Counter(workers + inputs + [pilot])
    budget[drive] += shots
    budget[pilot] += 3 * (shots + 1)
    bank = LAB["reserve"](cut, budget)
    assert not bank.mask.any() and int(bank.debit[receiver]) == 0
    # Native mounted() pays these exact ordinary doors; only the ctypes view
    # and fixed action buffers are reused between questions on this bank.
    view = View(*(getattr(bank, field).ctypes.data for field in FIELDS))
    kernel = native().mounted
    fixed = ctypes.byref(view), bank.a.sink, bank.a.bea, bank.front.shape[1]
    actions = [(ctypes.c_int32 * 1)(u) for u in workers]
    clock_turn = (ctypes.c_int32 * 3)(pilot, pilot, pilot)

    def clear():
        while True:
            paid = False
            for action in actions:
                while True:
                    status = kernel(*fixed, ctypes.addressof(action), 1)
                    assert status in (0, 8)
                    if status:
                        break
                    paid = True
            if not paid:
                return

    before = int(bank.credit[receiver])
    LAB["admit"](bank, workers + inputs + [pilot], limit=0)
    clear()

    def close():
        LAB["admit"](bank, [pilot] * 3, limit=0)
        assert kernel(*fixed, ctypes.addressof(clock_turn), 3) == 0

    before_close = int(bank.credit[receiver])
    close()
    gate = int(bank.credit[receiver])
    assert gate == before_close + 1
    assert int(bank.words(receiver)[-1]) == 3 + DRIVE["READ"]["inbound"](
        RECEIVER
    ).index(K)
    for _ in range(shots):
        LAB["admit"](bank, [drive], limit=0)
        clear()
        close()
    assert not bank.remaining
    return dict(
        before=before, gate=gate, word=bank.words(receiver)[gate:].tobytes().hex()
    )


def probes(bank, ids, extras=()):
    return {name: observe(bank, ids, extras, p) for name, p in PROBES.items()}


def take(width):
    refs, optical = {}, {}
    for sense in (-1, 1):
        mesh, blank_ids, _ = DRIVE["mount"](width, sense, "blank", "V-first")
        for case in ("flight", "last", "blank", "divert"):
            source = "flight" if case == "divert" else case
            landing = N if case == "divert" else X
            for x_door in (R, L):
                bank, ids = OPEN["flight"](
                    width,
                    sense,
                    source,
                    landing,
                    assay=False,
                    x_door=nn(X).index(x_door),
                )
                history = LAB["book"](bank)
                start = 1940 if source == "flight" else B
                path = DRIVE["READ"]["path_of"](history, start) if history else []
                raw = EXP["RIG"]["serialize"](history, path)
                ref = VERIFIED[f"{sense}/{source}/{landing}"]
                end = bytes(ref["pay"][2:]).hex() if path else ""
                expected = OPEN["OPTICAL"]["trials"][f"{sense}/{source}"]["prefixes"]
                assert raw == expected["at_D" if path else "final"] + end
                panel = bank_prices(bank, ids)
                label = doors(panel)
                if label not in refs:
                    h = mesh.hand.copy()
                    for u, digit in zip(ALL, label, strict=True):
                        h[blank_ids[u]] = int(digit)
                    zero = LAB["SP"]["Settlement"](replace(mesh, hand=h)).advance()
                    assert zero.settled and not LAB["book"](zero)
                    calibration = bank_prices(zero, blank_ids)
                    assert doors(calibration) == label and zero.stock[blank_ids[X]] == 0
                    refs[label] = dict(
                        prices=calibration,
                        tests={
                            name: probes(zero, blank_ids, extra)
                            for name, extra in DOSES.items()
                        },
                    )
                past = {
                    u: bank.words(ids[u]).tobytes().hex() for u in (*ALL, RECEIVER, K)
                }
                optical[f"{sense}/{case}/{x_door}"] = dict(
                    reference=label,
                    prices=panel,
                    past=past,
                    prefixSHA256=hashlib.sha256(bytes.fromhex(raw)).hexdigest(),
                    tests=probes(bank, ids),
                )
    return dict(
        path=PATH,
        leaf=N,
        receiver=RECEIVER,
        pilot=K,
        probes=PROBES,
        doses=DOSES,
        references=refs,
        optical=optical,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "b_probe.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        f"Verified {len(data['references'])} matched-door references and {len(data['optical'])} optical cuts with both counters on both collars."
    )
