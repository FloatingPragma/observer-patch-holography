"""Couple the native capture of one flown grant to a separate referenced meter."""

import argparse
from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh_tridiagonal

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
sys.path[:0] = [str(LAW / "observer_trials"), str(LAW)]
from engine import Settlement, prepare
from continuation import reserve, advance_reserved
from reacquire import books, snapshot

sys.path.insert(0, str(HERE.parent))
import meter as sensor

S, X, Y, J = 3108, 3289, 3472, 3110
A, B, O, M, N = 2937, 2766, 2603, 2442, 2446
STATIONS = dict(
    source=S,
    fork=X,
    fifth=Y,
    commonInlet=J,
    capture=A,
    meter=B,
    reader=O,
    marker=M,
    closing=N,
)


@cache
def native(muted):
    return prepare(
        level=202,
        placement=1,
        seed=1499,
        stock=1,
        reverse_priority=True,
        mute_fifth=muted,
    )


@cache
def signed_word(dwell, quadrature="sine"):
    _, diag, link = sensor.original_radial()
    energy = eigh_tridiagonal(
        diag,
        np.full(len(diag) - 1, link),
        eigvals_only=True,
        select="i",
        select_range=(0, 0),
    )[0]
    signal = np.sin if quadrature == "sine" else np.cos
    value = int(np.rint(sensor.FULL_SCALE * signal(energy * dwell)))
    if dwell == 4 and quadrature == "sine":
        earlier = json.loads((HERE.parent / "dwell/dwell-books.json").read_bytes())
        assert value == earlier["exposures"]["one"]["signedWord"]
    return value


def decode(row):
    if not row:
        return []
    credit, debit = row["credit"], row["debit"]
    sent = row["sent"].copy()
    out = []
    for w in bytes.fromhex(row["words"]):
        side, payload = w & 7, w >> 3
        if side < 3:
            debit += 1
            sent[side] += 1
            out.append(("pay", row["near"][side], credit, payload, sent[side]))
        else:
            credit += 1
            out.append(("receive", row["priority"][side - 3], credit, payload, None))
    return out


def flight_route(book, source):
    # Replay chronological endpoint words only. Every move has one live surplus.
    rows = {int(h): iter(decode(r)) for h, r in book.items()}
    route, u = [source], source
    while True:
        payment = next(rows[u], None)
        if payment is None:
            break
        kind, v, _, payload, _ = payment
        assert kind == "pay"
        k, payer, _, received, _ = next(rows[v])
        assert (k, payer, received) == ("receive", u, payload)
        route.append(v)
        u = v
    assert all(next(entries, None) is None for entries in rows.values())
    return route


def run_arm(launch, muted, setting, quadrature="sine", bit=None):
    mesh = native(muted)
    assert int(mesh.sources[-1]) == Y
    hand = mesh.hand.copy()
    stock = np.zeros_like(mesh.stock)
    stock[[S, X, Y, J, M, N]] = 1
    for u, v in [
        (S, X),
        (X, Y if launch == "detour" else J),
        (Y, X),
        (J, A),
        (A, B),
        (B, O),
        (M, O),
        (N, O),
        (O, M),
    ]:
        hand[u] = list(mesh.near[u]).index(v)
    assert mesh.near[X, (list(mesh.near[X]).index(Y) + 1) % 3] == J
    opening = Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    sources = [S] if launch in ("short", "detour") else [A] if launch == "local" else []
    bank = reserve(opening, [*sources, A, B, M, N])
    phases = {}

    def step(label, grant):
        before = snapshot(bank)
        advance_reserved(bank, grant)
        assert bank.settled
        phases[label] = books(bank, before)
        return phases[label]

    log = step("flight", sources)
    route = flight_route(log, S) if launch in ("short", "detour") else []
    expected = [S, X] + ([Y, X] if launch == "detour" else []) + [J, A]
    assert route == (expected if launch in ("short", "detour") else [])
    assert int(bank.stock[A]) == (launch != "sham") and bank.credit[B] == 0
    admission = step("interrogateA", [A])
    reading = decode(admission.get(str(B)))
    assert len(reading) == (launch != "sham")
    if reading:
        kind, sender, credit, mask, _ = reading[0]
        assert (kind, sender, credit) == ("receive", A, 1)
    else:
        mask = 0
    # The following controller reads only the receiving B book and its own setting.
    dwell = 4 + int(setting == "local5" or (setting == "tagDelay" and bool(mask & 16)))
    polarity = (
        -1 if setting == "reverse" or (setting == "tagReverse" and mask & 16) else 1
    )
    word = polarity * signed_word(dwell, quadrature) if reading else 0
    threshold = 0 if setting in ("forward", "reverse", "tagReverse") else -0.52
    early = bool(reading) and (
        word > threshold * sensor.FULL_SCALE if bit is None else bool(word & (1 << bit))
    )
    step("earlyReserve", [B] if early else [])
    step("fixedMarker", [M])
    step("lateReserve", [] if early else [B])
    step("close", [N])
    original = books(bank, snapshot(opening))
    inflow = [r for r in decode(original[str(O)]) if r[0] == "receive"]
    assert inflow[-1][1] == N
    reports = [r[1] for r in inflow]
    decision = {(M, N): "blank", (B, M, N): "above", (M, B, N): "below"}[tuple(reports)]
    assert decision == ("blank" if not reading else "above" if early else "below")
    return dict(
        launch=launch,
        muted=muted,
        setting=setting,
        phases=phases,
        route=route,
        flightClockX=[r[2] for r in decode(log.get(str(X))) if r[0] == "receive"],
        meterInput=reading,
        dwell=dwell,
        signedWord=word,
        threshold=threshold,
        remote=decision,
        remoteReceipts=inflow,
    )


def acquire():
    cases = [
        (route, mute, mode)
        for route in ("short", "detour")
        for mute in (False, True)
        for mode in ("locked4", "local5", "tagDelay")
    ]
    cases += [(route, False, "locked4") for route in ("local", "sham")]
    cases += [
        (route, False, mode)
        for route in ("short", "detour")
        for mode in ("forward", "reverse", "tagReverse")
    ]
    return dict(stations=STATIONS, trials=[run_arm(*params) for params in cases])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = acquire()
    encoded = json.dumps(data, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.write:
        path.write_bytes(gzip.compress(encoded, mtime=0))
    else:
        assert json.loads(gzip.decompress(path.read_bytes())) == json.loads(encoded)
    for row in data["trials"]:
        print(
            row["launch"],
            row["muted"],
            row["setting"],
            row["signedWord"],
            row["remote"],
        )
