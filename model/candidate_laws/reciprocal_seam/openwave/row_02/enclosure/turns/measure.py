"""Test two material charges in a delayed port comparison and close the missing current."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import numpy as np

from .....coupled.electric_audit import HERE as COUPLED, operator_state_tables
from .....electric import CHARGE_THIRDS as Q, swap_term
from ...coherent_reference.split.measure import apparatus, native
from ..star import measure as star

HERE = Path(__file__).parent
OUT = HERE / "readings.json"
X, Y, Z = 1553752816, 1553752819, 1553752817
U, L = native.U, native.L
PRICES = [F(1, 36), F(-1, 12)]
SECONDS = [13, 3]


def archive(collider):
    raw = json.loads(star.OUT.read_bytes())
    assert star.archive(collider) == raw["archive"]
    get = star.l.native(star.l.ARCHIVE, collider.resolve() / "docs/LSS")
    x = raw["archive"]["rows"][str(X)][0]
    y = get(x)[1][1]
    z = get(y)[1][0]
    assert [get(i)[0] for i in [x, y, z]] == [X, Y, Z]
    for i, j, s, t in [(x, y, 1, 2), (y, z, 0, 1)]:
        for a, b, k, h in ((i, j, s, t), (j, i, t, s)):
            _, peers, _, back, row, e = get(a)
            assert (peers[k], back[k]) == (b, h)
            assert row[7] >> k & 1 and row[4 + k] >> 4 == 0 and e[k] == 0
            assert row[:3] == (1, 1, 1)
    _, _, _, _, row, e = get(x)
    assert row[22:27] == (1, 1, 30, 8, 10) and row[29] == 38
    assert e[3:7] == (4, 0, -3, -3) and get(y)[5][3:7] == (-4, 0, 1, 1)
    assert get(z)[5][5:7] == (1, 1)
    wasm = subprocess.check_output(["node", native.HERE / "columns.mjs", collider])
    assert sorted(json.loads(wasm)) == sorted(native.columns())
    return dict(
        owners=[X, Y, Z],
        indices=[x, y, z],
        chart=row[24],
        trial=row[29],
        idle=[list(get(i)[5][3:5]) for i in (x, y)],
        sharp_thirds=[get(i)[5][6] for i in (x, y, z)],
    )


def bookings():
    raw = (COUPLED / "table-contract.json").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "47142f2e53356f9c666491bf70c4db7a6f43ec3b7bd517f56237e36fa0317cb8"
    )
    assert (
        sha256((COUPLED / "gauge/atomic-rechart.json").read_bytes()).hexdigest()
        == "5a2c60a59c2ee4142c04240a2e927866aea42b4ca4a4d26ba7269ae73d427fd5"
    )
    words = json.loads(raw)["trials"]
    assert (
        words[38] == [[1, 1], [3, 1]] and words[13] == [[6, 1]] and words[3] == [[1, 1]]
    )
    charts, trials = operator_state_tables()
    c = charts[30]
    weak = (c.conj().T @ trials @ c)[:, 3:, 3:]
    return weak[38], weak[SECONDS]


def links(dressed):
    # Signed X->Y and Y->Z. X and Z begin L and U respectively.
    # In the open case Z is absent. Only the active carrier visits Y.
    out = []
    for middle in (L, U):
        for k in (1, 2, 3):
            a = swap_term(L, k, -1)
            b = swap_term(a.left, middle, a.flux)
            assert (b.left, b.right) == (middle, k)
            yz = swap_term(L, U).flux if dressed and middle == U else 0
            xy = b.flux
            residual = -xy + yz - Q[k]
            assert xy - 2 == Q[middle]
            assert residual == (0 if dressed or middle == L else -3)
            if dressed:
                assert -yz == Q[L if middle == U else U]
            # At the next visit each path to a fixed final label leaves the same readings.
            for final in (L, U):
                c = swap_term(middle, k, xy)
                f = swap_term(c.left, final, c.flux)
                assert f.flux == (-1 if final == L else 2)
                if dressed:
                    shift = Q[final] - Q[middle]
                    assert yz + shift == (0 if final == L else 3)
        out.append(dict(x=middle, xy=xy, yz=yz, missing_at_y=residual))
    return out


def coefficients(first, second):
    # Compute amplitudes for L -> (L or U) -> L. Both final link records coincide.
    p = first[1, 1] * second[:, 1, 1]
    q = first[0, 1] * second[:, 1, 0]
    dc = abs(p) ** 2 + abs(q) ** 2
    z = 2 * p.conj() * q
    return dc, np.stack((z.real, z.imag), axis=1)


def balanced_splitter():
    # The strict column, including both coins. The leaf Z distinguishes the two orders.
    _, terms, j, _, _ = apparatus()
    left = np.array([native.D] + [t[0] for t in terms])
    q = np.stack([left == v for v in (U, L)], axis=1) / np.sqrt(2)
    np.testing.assert_allclose(q.T @ q, np.eye(2), atol=1e-13)
    plate = native.phases(1)[left] ** 3
    word = j @ np.diag(plate) @ j.conj().T
    gate = q.T @ word @ q
    np.testing.assert_allclose(word @ q, q @ gate, atol=1e-13)
    np.testing.assert_allclose(abs(gate) ** 2, np.full((2, 2), 0.5), atol=1e-13)
    return gate


def compose(gate, splitter):
    """Three calibrated flag phases and two balanced splitters on UL, LU."""
    a = np.angle(gate[1, 0] / gate[0, 0])
    b = 2 * np.arctan2(abs(gate[1, 0]), abs(gate[0, 0]))
    d = np.angle(-gate[0, 1] / gate[0, 0])

    def phase(x):
        return np.diag(np.exp(0.5j * np.array([-x, x])))

    pair = phase(a) @ splitter @ phase(b) @ splitter.conj().T @ phase(d)
    pair *= np.exp(1j * np.angle(gate[0, 0] / pair[0, 0]))
    np.testing.assert_allclose(pair, gate, atol=2e-13, rtol=0)
    return pair, [round(float(t), 13) for t in (a, b, d)]


def run(source):
    star_data = json.loads(star.OUT.read_bytes())
    assert source["owners"] == [X, Y, Z]
    assert (source["chart"], source["trial"], source["sharp_thirds"]) == (
        30,
        38,
        [-3, 1, 1],
    )
    # At a detector with a colour reference, load one excludes a double or vacancy.
    for colour in (1, 2, 3):
        assert [swap_term(k, colour).flux for k in (L, U)] == [4, 1]
    assert star_data["archive"]["stars"][str(X)] == [1553752792, Y, 1553752772]
    first, second = bookings()
    dc, response = coefficients(first, second)
    assert abs(np.linalg.det(response)) > 0.03
    np.testing.assert_allclose(
        abs(first[:, 1]) ** 2 + abs(first[:, 0]) ** 2, np.ones(2), atol=1e-13, rtol=0
    )
    # A single inverse setting loses the sign. A middle charge record removes both quadratures.
    _, inverse = coefficients(first, first.conj().T[None, :, :])
    assert abs(inverse[0, 1]) < 1e-13
    splitter = balanced_splitter()
    compiled = [compose(g, splitter) for g in (first, *second)]
    readings = {}
    for setting in ("drive_only", "compensating_drive", "paired"):
        paired = setting == "paired"
        start, finish = first, second
        if paired:
            start = compiled[0][0]
            finish = np.stack([g for g, _ in compiled[1:]])
        labels = links(paired)
        _, d = labels
        field = F(d["xy"] ** 2 - 1 + d["yz"] ** 2, 36)
        cases = {}
        for a in PRICES:
            active = a * (Q[U] - Q[L])
            partner = F(0) if setting == "drive_only" else -active
            rate = (field + active + partner) / 3
            rows = []
            for n in (0, 1, 2):
                z = np.exp(-1j * n * float(rate))
                u = finish @ np.diag([z, 1]) @ start
                probs = abs(u[:, 1, 1]) ** 2
                cos, sin = np.linalg.solve(response, probs - dc)
                np.testing.assert_allclose(
                    cos + 1j * sin, z.conjugate(), atol=2e-13, rtol=0
                )
                rows.append(np.round(probs, 13).tolist())
            cases[str(a)] = dict(
                target=str(active),
                partner=str(partner),
                angle_per_record=str(rate),
                returns=rows,
            )
        readings[setting] = dict(links=labels, field_gap=str(field), cases=cases)
    return dict(
        **{
            key: star_data[key]
            for key in (
                "release",
                "run",
                "manifest_sha256",
                "directory_sha256",
                "block",
            )
        },
        star_sha256=sha256(star.OUT.read_bytes()).hexdigest(),
        source=source,
        scope="Sharp L on prepared copies. Added waits, coherent bookings and hypothetical prices.",
        settings=SECONDS,
        supplied_flag_angles={
            str(k): row for k, (_, row) in zip((38, *SECONDS), compiled, strict=True)
        },
        marked=np.round(dc, 13).tolist(),
        cosine_sine=np.round(response, 13).tolist(),
        visibility=np.round(np.linalg.norm(response, axis=1) / dc, 13).tolist(),
        first_upper=round(float(abs(first[0, 1]) ** 2), 13),
        readings=readings,
        rest_energy=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    body = json.dumps(run(archive(args.collider)), indent=2) + "\n"
    if args.verify:
        assert body == OUT.read_text()
    else:
        OUT.write_text(body)
