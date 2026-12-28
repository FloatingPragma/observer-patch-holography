"""Drive a radial grating from a matched free arrival through a paid directional latch."""

from fractions import Fraction as F
from functools import cache
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import measure as native
from forecast import registered, apparatus

PREFIX = (3472, 3663, 3474, 3665, 3478, 3295, 3114)
BRANCH = {"left": (3291, 3110), "right": (2941, 2770)}
A, B, PILOT, REMOTE, MARK, CLOSE = 2937, 2766, 2603, 2935, 2764, 3108


def channel(bank, label, grants, phases):
    old = native.snapshot(bank)
    native.advance_reserved(bank, grants)
    assert bank.settled
    phases[label] = native.books(bank, old)


def admitted(route, muted, wiring):
    mesh = native.native(muted)
    hand = mesh.hand.copy()
    stock = np.zeros_like(mesh.stock)
    for side, via in BRANCH.items():
        path = (*PREFIX, *via, A)
        for u, v in zip(path, path[1:]):
            stock[u] = 1
            if u != PREFIX[-1] or side == route or route in ("local", "sham"):
                hand[u] = list(mesh.near[u]).index(v)
    stock[[PILOT, MARK, CLOSE]] = 1
    for u, v in [
        (A, B),
        (B, PILOT),
        (PILOT, B),
        (MARK, REMOTE),
        (CLOSE, REMOTE),
        (REMOTE, MARK),
    ]:
        hand[u] = list(mesh.near[u]).index(v)
    core = native.Settlement(native.replace(mesh, stock=stock, hand=hand)).advance()
    assert not (core.credit + core.debit).any()
    grant = [PREFIX[0]] if route in BRANCH else ([A] if route == "local" else [])
    bank = native.reserve(core, [*grant, A, PILOT])
    phases = {}
    channel(bank, "flight", grant, phases)
    flight = phases["flight"]
    arrival = native.decode(flight.get(str(A)))
    if route in BRANCH:
        expected = [*PREFIX, *BRANCH[route], A]
        assert native.flight_route(flight, PREFIX[0]) == expected
        assert arrival == [("receive", expected[-2], 1, 0 if muted else 16, None)]
    else:
        assert not flight
    assert bank.stock[A] == int(route != "sham")
    # Only the recorded incoming payer drives the two timing appointments.
    early = wiring in ("clamp", "off") or bool(
        arrival
        and arrival[0][1]
        == (BRANCH["right"][-1] if wiring == "reverse" else BRANCH["left"][-1])
    )
    channel(bank, "earlyAtA", [A] if early else [], phases)
    channel(bank, "fixedPilot", [PILOT], phases)
    channel(bank, "lateAtA", [] if early else [A], phases)
    log = native.decode(native.books(bank, native.snapshot(core)).get(str(B)))
    incoming = [e for e in log if e[0] == "receive"]
    assert tuple(e[2] for e in incoming) == tuple(range(1, len(incoming) + 1))
    # The receiving meter decodes only its own notebook. Both signed grating
    # unitaries and the disconnection belong to the installed transducer.
    keys = tuple(e[1] for e in incoming)
    sense = {(A, PILOT): 1, (PILOT, A): -1, (PILOT,): None}[keys]
    if wiring == "off" and sense is not None:
        sense = 0
    return bank, dict(arrival=arrival, meter=incoming, sense=sense, phases=phases)


@cache
def radial():
    r, d, h = native.sensor.original_radial()
    off = np.full(len(d) - 1, h)
    _, eigen = eigh_tridiagonal(d, off, select="i", select_range=(0, 0))
    return r, eigen[:, 0], diags((off, d, off), (-1, 0, 1), format="csr")


@cache
def populations(q, dwell_divisor):
    if q is None:
        return (0, 0, 0, 0)
    r, v, H = radial()
    state = v * np.exp(1j * q * r)
    holds = [float(apparatus.TAU) / dwell_divisor / k for k in (1, 2)]
    projected = {}
    for i, t in enumerate(holds):
        dark = (-1j * t) * H
        evolved = expm_multiply(dark, state)
        term = state.copy()
        control = state.copy()
        for k in range(1, 15):
            term = dark @ term / k
            control += term
        assert np.linalg.norm(control - evolved) < 2e-13
        for cut in apparatus.CUTS:
            scaled = apparatus.G * float(np.vdot(evolved[cut:], evolved[cut:]).real)
            assert 0.5 - abs(scaled - round(scaled)) > 1e-6
            projected[cut, i] = round(scaled)
    return tuple(projected[j, i] for j in apparatus.CUTS for i in (0, 1))


def paid_bit(core, bit):
    bank = native.reserve(core, [B, MARK, CLOSE])
    phases = {}
    channel(bank, "early", [B] if bit else [], phases)
    channel(bank, "fixed", [MARK], phases)
    channel(bank, "late", [] if bit else [B], phases)
    channel(bank, "close", [CLOSE], phases)
    page = native.books(bank, native.snapshot(core))[str(REMOTE)]
    intake = [e for e in native.decode(page) if e[0] == "receive"]
    assert [e[2] for e in intake] == [1, 2, 3]
    recovered = {(B, MARK, CLOSE): 1, (MARK, B, CLOSE): 0}[tuple(e[1] for e in intake)]
    assert recovered == bit
    return page, recovered


def remote_words(core, words):
    references, slots, out = {}, [], []
    for word in words:
        total = 0
        for bit in range(24):
            read_page, value = paid_bit(core, (word >> bit) & 1)
            key = str(value)
            assert references.setdefault(key, read_page) == read_page
            slots.append(value)
            total += value << bit
        out.append(total)
    assert tuple(out) == words
    return dict(issuedPages=references, slotBits="".join(map(str, slots)), decoded=out)


def current(plus, minus, div):
    hold = apparatus.TAU / div
    err = (
        (2 * apparatus.M * hold) ** 4 * apparatus.M / 288
        + F(3, 2 * apparatus.G) / hold
        + F(1, 10**6)
    )
    ans = {}
    for i, cut in enumerate(apparatus.CUTS):
        j, k = 2 * i, 2 * i + 1
        v = F(8 * (plus[k] - minus[k]) - (plus[j] - minus[j]), 6 * apparatus.G * hold)
        ans[str(cut)] = [float(v - err), float(v + err)]
    return ans


def run():
    predicted = registered()
    arms = {}
    cases = [
        (r, m, w)
        for r in BRANCH
        for m in (True, False)
        for w in ("coupled", "clamp", "reverse", "off")
    ]
    cases.extend([(r, True, "clamp") for r in ("sham", "local")])
    for route, muted, wiring in cases:
        bank, row = admitted(route, muted, wiring)
        row["words"] = {}
        for mag in (8, 56, 64):
            for div in (1, 2) if mag == 56 else (1,):
                q = None if row["sense"] is None else mag * row["sense"]
                row["words"][f"{mag}/{div}"] = populations(q, div)
        if muted and route in BRANCH and wiring == "coupled":
            row["remoteHeld"] = remote_words(bank, row["words"]["56/1"])
        arms[f"{route}/{int(muted)}/{wiring}"] = row
    results = {}
    for wiring in ("coupled", "reverse", "clamp", "off"):
        plus, minus = [arms[f"{side}/1/{wiring}"]["words"] for side in BRANCH]
        results[wiring] = {
            k: current(plus[k], minus[k], int(k.split("/")[1])) for k in plus
        }
        for side in BRANCH:
            assert (
                arms[f"{side}/1/{wiring}"]["words"]
                == arms[f"{side}/0/{wiring}"]["words"]
            )
    coupled = results["coupled"]
    for cut in ("32", "64"):
        arrived = coupled["56/1"][cut]
        forecast = predicted["currents"][cut]
        assert max(arrived[0], forecast[0]) <= min(arrived[1], forecast[1])
        assert max(coupled["56/2"][cut][0], arrived[0]) <= min(
            coupled["56/2"][cut][1], arrived[1]
        )
        assert results["reverse"]["56/1"][cut] == [-arrived[1], -arrived[0]]
        for w in ("off", "clamp"):
            assert results[w]["56/1"][cut][0] < 0 < results[w]["56/1"][cut][1]
    return dict(forecast=predicted, results=results, arms=arms)


if __name__ == "__main__":
    data = run()
    raw = json.dumps(data, separators=(",", ":")).encode()
    p = HERE / "books.json.gz"
    if sys.argv[1:] == ["--write"]:
        p.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert json.loads(gzip.decompress(p.read_bytes())) == json.loads(raw)
    print(json.dumps(data["results"]["coupled"], indent=2))
