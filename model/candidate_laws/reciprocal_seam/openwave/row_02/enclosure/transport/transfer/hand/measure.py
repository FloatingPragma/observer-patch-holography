"""Compare a parked neutral single and a vacancy under the same booked hand."""

import argparse
import cmath
import json
from pathlib import Path
import subprocess

import numpy as np

from .......coupled.electric_audit import HERE, operator_state_tables
from .....coherent_reference import measure as source

OUT = Path(__file__).with_name("readings.json")
native = source.l
BASE = 1553752000
A, H, B, C = 664, 688, 667, 968
INDICES = {
    664: 48693617,
    688: 48693641,
    667: 48693620,
    665: 48693618,
    998: 48693951,
    999: 48693952,
    996: 48693949,
    1016: 48693969,
    968: 48693921,
}
PATH = (C, 1016, 996, 999, 998, 665, B)
LINKS = list(zip(PATH, PATH[1:]))
ROUTE = LINKS + LINKS[-2::-1]


def archive(collider):
    get = native.native(native.ARCHIVE, collider.resolve() / "docs/LSS")
    native.geometry(get)
    rows = {}
    for owner, idx in INDICES.items():
        key, _, _, _, r, e = get(idx)
        assert key == owner + BASE
        rows[owner] = dict(
            index=idx,
            payload=r[2],
            terminal=r[22],
            settled=r[1],
            thirds=e[6],
            exposures=[r[j] + 256 * r[j + 1] for j in (40, 42)],
        )
    for x, y in LINKS + [(A, H), (A, B)]:
        i, j = INDICES[x], INDICES[y]
        _, peers, _, rev, r, e = get(i)
        _, other, _, back, p, f = get(j)
        s = peers.index(j)
        t = rev[s]
        assert (other[t], back[t]) == (i, s)
        assert r[7] >> s & p[7] >> t & 1 and e[s] == -f[t] == 0
        assert r[4 + s] >> 4 == p[4 + t] >> 4 == int((x, y) == (A, H))
    assert [rows[x]["payload"] for x in PATH] == [1, 1, 1, 1, 1, 0, 0]
    assert [rows[x]["terminal"] for x in PATH] == [7, 7, 1, 7, 7, 2, 2]
    assert [rows[x]["thirds"] for x in PATH] == [0, 1, 1, -3, 1, 0, 0]
    _, p, _, _, r, e = get(INDICES[A])
    assert r[22:25] == (1, 1, 30) and r[29] == 75 and r[34:37] == (10, 2, 2)
    assert p[r[3]] == INDICES[H] and p[r[23]] == INDICES[B]
    assert e[3:5] == (3, 0) and get(INDICES[B])[5][3:5] == (-3, 0)
    assert get(INDICES[H])[4][45:47] == (2, 3) and get(INDICES[B])[4][39] == 16
    assert rows[A]["exposures"] == [98, 182] and r[33] == 0
    _, p, _, _, v, _ = get(INDICES[996])
    assert p[v[23]] == INDICES[999]
    wasm = json.loads(
        subprocess.check_output(["node", source.HERE / "columns.mjs", collider])
    )
    assert sorted(wasm) == sorted(source.columns())
    return dict(
        rows={str(k): v for k, v in rows.items()},
        chart=r[24],
        trial=r[29],
        hand_bits=r[33],
        terminal_bits=list(r[34:37]),
    )


def settings():
    native.checked(
        (HERE / "coupled_run.cpp").read_bytes(),
        "18e3153e4cdb4ee1e436a6807e6e43aa17cc34e5f7e7bee6fe30abab2518ebc1",
    )
    native.checked(
        (HERE / "gauge/atomic-rechart.json").read_bytes(),
        "5a2c60a59c2ee4142c04240a2e927866aea42b4ca4a4d26ba7269ae73d427fd5",
    )
    table = json.loads(
        native.checked(
            (HERE / "table-contract.json").read_bytes(),
            "47142f2e53356f9c666491bf70c4db7a6f43ec3b7bd517f56237e36fa0317cb8",
        )
    )
    assert table["trials"][75] == [[4, 1], [7, 1]] and table["trials"][0] == []
    # Each native chart generator uses two signed pulses, 12 hand increments.
    length = 6 * table["pulse_count_per_chart"][30]
    charts, trials = operator_state_tables()
    c = charts[30]
    raw = trials @ c
    corrected = c.conj().T @ raw
    both = np.stack((raw, corrected))
    np.testing.assert_allclose(
        both.conj().swapaxes(-1, -2) @ both,
        np.broadcast_to(np.eye(5), both.shape),
        atol=1e-12,
    )
    assert np.max(abs(both[:, :, :3, 3:])) < 1e-12
    weak = both[:, :, 3:, 3:]
    pair = trials[75, 3:, 3:]
    np.testing.assert_allclose(pair, np.exp(-1j * np.pi / 6) * np.eye(2), atol=1e-12)
    return length, weak, pair[0, 0]


def route(moved, born, final, supplier=4):
    # Fresh sharp copies for the trajectory checks. The coherent arms leave
    # the identity of the transported neutral holder unread.
    stock = dict(zip(PATH, (supplier, 1, 1, 5, 1, 0, 0), strict=True))
    stock.update({A: born.left, H: born.right})
    seed = stock.copy()
    flux = dict.fromkeys(LINKS + [(A, B)], 0)

    def swap(x, y):
        step = source.swap_term(stock[x], stock[y], flux[x, y])
        stock[x], stock[y], flux[x, y] = step.left, step.right, int(step.flux)

    if moved:
        for link in ROUTE:
            swap(*link)
    assert stock[B] == (supplier if moved else 0)
    assert stock[C] == (0 if moved else supplier)
    swap(A, B)
    parked = stock.copy(), flux.copy()
    assert stock[B] == born.left
    # One output component of the charged chart. Keep the electric
    # sector of each returned word separate, as in the archive detector.
    stock[B] = final
    swap(A, B)
    if moved:
        for link in reversed(ROUTE):
            swap(*link)
    assert stock == (seed | {A: final})
    assert all(flux[e] == 0 for e in LINKS)
    assert flux[A, B] == source.Q[final] - source.Q[born.left]
    return parked, (stock, flux)


def read(z):
    return [round(float(1 + v) / 2, 12) for v in (z.real, z.imag)]


def contrast(readings):
    x, y = readings
    return complex(2 * x - 1, 2 * y - 1)


def run(record):
    length, weak, pulse = settings()
    ages = [length, length + 2, 2 * length + 2]
    assert [k + 12 for k in ages[1:]] == record["rows"][str(A)]["exposures"]
    born = source.repair_terms(6, 0)
    for t in born:
        for final in (4, 5):
            for supplier in range(1, 6):
                (s, f), first = route(False, t, final, supplier)
                (r, g), last = route(True, t, final, supplier)
                assert first == last
                assert (r[A], r[B], r[C]) == (supplier, t.left, 0)
                assert (s[A], s[B], s[C]) == (0, t.left, supplier)
                assert sum(source.N[k] for k in r.values()) == sum(
                    source.N[k] for k in s.values()
                )
                assert (f == g) == (supplier == 4)
    # The same coefficient occurs on both paths for each full output,
    # including every coin, held label and unread charge shift.
    overlaps = np.zeros(weak.shape[:2], complex)
    for t in born:
        for final in (4, 5):
            branch = float(t.amplitude) * weak[:, :, final - 4, t.left - 4]
            overlaps += branch.conj() * branch
    assert np.max(abs(overlaps - 1)) < 1e-12
    stationary = {}
    for key, p, q in (
        ("bare", 0, 0),
        ("only_664", 1 / 12, 0),
        ("both", 1 / 12, 1 / 12),
    ):
        stationary[key] = [read(cmath.exp(-1j * n * (p - q) / 3)) for n in (0, 1, 9)]
    hand = {}
    for key, p, q in (
        ("registered", 0, 0),
        ("extra_on_664", 1 / 36, 0),
        ("matched", 1 / 36, 1 / 36),
    ):
        xy = [read(cmath.exp(-1j * p * h) * cmath.exp(1j * q * h)) for h in ages]
        a, b, c = map(contrast, xy)
        inferred = -cmath.phase(b / a) / 2
        assert abs(c / b - (b / a) ** 42) < 1e-9
        hand[key] = dict(
            xy=xy,
            inferred=round(inferred, 12) or 0,
            held_phase=round(cmath.phase(c / b), 12) or 0,
        )
    return dict(
        release=native.RELEASE,
        run=native.RUN,
        lead=79044661257994,
        manifest_sha256=native.MANIFEST,
        index_sha256=native.INDEX,
        block=native.BLOCK,
        prefix=BASE,
        archive=record,
        path=list(PATH),
        other_booking=[996, 999],
        control_swaps=len(ROUTE),
        shared_turns=overlaps.size,
        raw_flip=round(float(abs(weak[0, 75, 0, 1]) ** 2), 12),
        corrected_flip=round(float(abs(weak[1, 75, 0, 1]) ** 2), 12),
        parked_exposures=ages,
        hand=hand,
        common_waits=[0, 1, 9],
        stationary=stationary,
        pulse_a=read(pulse),
        pulse_c=read(pulse.conjugate()),
        pulse_both=read(pulse * pulse.conjugate()),
        marked=read(0j),
        rest_energy=None,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("collider", type=Path, nargs="?")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Use Python assertions")
    body = run(
        archive(args.collider)
        if args.collider
        else json.loads(OUT.read_bytes())["archive"]
    )
    if args.write:
        assert args.collider
        OUT.write_text(json.dumps(body, indent=2) + "\n")
    assert json.loads(OUT.read_bytes()) == body
    print("Verified the matched neutral relay, both clock controls and charged return.")
