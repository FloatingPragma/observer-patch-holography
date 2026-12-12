"""Compile the colour controls and replay each signed circulation on actual ports."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from math import acos, asin, pi, sqrt
from pathlib import Path
from struct import Struct

import numpy as np
from scipy.linalg import block_diag

from ......electric import CHARGE_THIRDS, swap_term
from ....vacuum_release.retarded.clock_pair.meter import meter
from .. import read, stock

HERE = Path(__file__).resolve().parent
PANEL = HERE.parents[3] / "row_27/catalogue_link/broadcast/readings.json"
STARS = ((141938, 141221, 141939, 141944), (275698, 275365, 275699, 275704))
ARRAYS = ("keys.u64", "neighbors.u32", "reverse.u8", "ports.u8")
DIGEST = "0732e91931d5dfa10c48bbfbd4846bf81f71b6700a9e54e6a39e85fccad51bb6"
ANGLE = 2 * asin(5 / sqrt(32))
I3 = np.eye(3)
P = [np.diag([1, 0]), np.diag([0, 1])]
ORDERS = [np.kron(p, I3) for p in P]


def check(a, b):
    np.testing.assert_allclose(a, b, atol=2e-13, rtol=0)


def stars(mounted):
    """Read one potential centre and its three neighbours for each source."""
    db = {} if mounted else json.loads((HERE / "ports.json").read_bytes())["sample"]
    raw = bytearray()
    for name in ARRAYS:
        fmt = Struct(stock.FORMATS[name])
        if mounted:
            db[name] = []
            with (read.m.ARCHIVE / read.m.RUN / "material" / name).open("rb") as fp:
                for group in STARS:
                    for i in group:
                        fp.seek(i * fmt.size)
                        db[name].append(list(fmt.unpack(fp.read(fmt.size))))
        assert len(db[name]) == 8
        for row in db[name]:
            raw.extend(fmt.pack(*row))
    assert sha256(raw).hexdigest() == DIGEST
    return db


def calibrate(data, i, panel, helper):
    start = 4 * i
    root, *leaves = STARS[i]
    assert data["neighbors.u32"][start] == leaves
    centre = data["keys.u64"][start][0]
    charges = {centre: 5}
    contacts = []
    for slot in range(3):
        j = start + 1 + slot
        back = data["reverse.u8"][start][slot]
        assert data["neighbors.u32"][j][back] == root
        assert data["reverse.u8"][j][back] == slot
        vertex = data["keys.u64"][j][0]
        contacts.append(
            [
                centre,
                slot,
                data["ports.u8"][start][slot],
                vertex,
                back,
                data["ports.u8"][j][back],
            ]
        )
        charges[vertex] = 1
    a, b = panel["formed"]
    assert len(charges) == 4 and charges[b] == 1
    assert a not in charges and helper not in charges
    assert sum(CHARGE_THIRDS[k] for k in charges.values()) == 0
    # Unit negative potential at the centre. The three outward signs are -1.
    for address, label in charges.items():
        assert CHARGE_THIRDS[label] == sum(
            int(row[3] == address) - int(row[0] == address) for row in contacts
        )
    reserved = set(panel["pilot_rim"] + panel["meter_rim"])
    assert len(reserved) == 12
    for observer in panel["receivers"]:
        for edge in observer["contacts"]:
            reserved.update((edge[0], edge[3]))
    assert len(reserved) == 20 and reserved.isdisjoint(charges)
    assert reserved.isdisjoint([a, helper])
    return contacts, charges, reserved


def transport(patch, word, initial, expected):
    """Track every labelled spectator and every signed current through a full word."""
    data = initial.copy()
    index = {}
    for k, tap in enumerate(patch["taps"]):
        a, b = tap[0], tap[3]
        index[a, b] = k, 1
        index[b, a] = k, -1
    labels = {x: x for x in data}
    net = [0] * len(patch["taps"])
    for a, b in word:
        k, sign = index[a, b]
        t = swap_term(data[a], data[b])
        assert t.amplitude == 1
        data[a], data[b] = t.left, t.right
        labels[a], labels[b] = labels[b], labels[a]
        net[k] += sign * t.flux
    assert data == initial and all(labels[x] == x for x in labels)
    assert net == expected


def circuits(pair, patch, case, panel, stock_info, data, i):
    helper, code = stock_info
    contacts, opening, reserved = calibrate(data, i, panel, helper)
    a, b = panel["formed"]
    assert [a, b] == case["formed"] and helper == case["assisted"]["helper"]
    assert CHARGE_THIRDS[code] == 0
    opening.update({a: 4, helper: code})
    odd = [tuple(edge) for edge in case["local_bookings"]]
    common = [tuple(edge) for edge in case["common_bookings"]]
    owners = {x for edge in odd + common for x in edge}
    assert owners.isdisjoint(reserved)
    assert owners <= {e[k] for e in pair[8] for k in (0, 3)}
    for owner in owners:
        opening.setdefault(owner, 4)
    # Infer the targets from the two oriented faces independently of the compiler.
    incidence = [
        [int(left == j) - int(right == j) for j in (0, 1)]
        for left, right in zip(patch["left"], patch["right"], strict=True)
    ]
    u = [x - y for x, y in incidence]
    v = [x + y for x, y in incidence]
    assert sum(x * y for x, y in zip(u, v, strict=True)) == 0
    for tour in (u, v):
        divergence = {}
        for entry, tap in zip(tour, patch["taps"], strict=True):
            for k, sign in ((0, 1), (3, -1)):
                x = tap[k]
                divergence[x] = divergence.get(x, 0) + entry * sign
        assert not any(divergence.values())
    lend = [(b, helper)]
    for colour in (1, 2, 3):
        for order in (0, 1):
            stocks = opening.copy()
            stocks[a], stocks[b] = (colour, 4) if order else (4, colour)
            for sign in (1, -1):
                transport(
                    patch, odd[::-sign], stocks, [sign * (1 - 2 * order) * x for x in u]
                )
                transport(
                    patch,
                    lend + common[::sign] + lend,
                    stocks,
                    [sign * order * x for x in v],
                )
    return dict(
        faces=pair[:2],
        upper=a,
        hand=b,
        helper=helper,
        helper_label=code,
        centre_contacts=contacts,
        odd_swaps=len(odd),
        assisted_swaps=len(common) + 2,
        odd_norm_squared=sum(x * x for x in u),
        common_norm_squared=sum(x * x for x in v),
        checked_protected_owners=sorted(reserved),
    )


def controls():
    """Use the native twelve-port frames and both weak levels before restricting."""
    vw = meter.frames()
    u, j = vw[0][:2]
    for frame in vw:
        check(frame[0], -frame[3])
        check(frame[1], -frame[2])
        check(frame[11], -frame[8])
    check((u @ j) ** 2, 1 / 5)
    blue = j - u * (u @ j)
    basis = np.column_stack([u, blue / np.linalg.norm(blue)])

    def expose(k, t, count):
        colour, weak = meter.pulse_pair(vw, k, t, count)
        axis = vw[0][k]
        check(colour, I3 + np.expm1(1j * t) * (I3 - np.outer(axis, axis)))
        check(weak, np.exp(-1j * t) * np.eye(2))
        # Order zero has a colour at B. Order one has the weak upper there.
        return block_diag(colour, weak[0, 0] * I3)

    d = expose(0, pi, 6)
    y = expose(1, ANGLE, 1)
    r = expose(0, pi / 2, 3) @ y
    x2 = P[0] - P[1]
    y2 = basis.T @ y[:3, :3] @ basis
    y2 = y2 @ x2 @ y2.conj().T
    z2 = -1j * x2 @ y2
    check(y2 @ x2 + x2 @ y2, 0)
    check(z2 @ z2, np.eye(2))
    check(r[:3, :3] @ basis @ x2 @ basis.T @ r[:3, :3].conj().T, basis @ z2 @ basis.T)
    return basis, d, y, r, (x2, y2, z2)


def prepare():
    """Make the red axis from the third sharp colour at B."""
    vw = meter.frames()
    u, v = vw[0][[0, 11]]
    e = I3[:, 2]
    c, b = v @ u, u @ e
    check(v @ e, b)
    norm = sqrt(1 - c * c)
    w = (u - c * v) / norm
    first = acos(((c / b) ** 2 - c * c - (1 - c) ** 2) / (2 * c * (1 - c)))
    d = meter.pulse_pair(vw, 0, first)[0] @ e
    phase = (v @ d) / c
    check(abs(phase), 1)
    second = float(np.angle(norm * phase / (w @ d)))
    out = meter.pulse_pair(vw, 11, second)[0] @ d
    check(out, phase * u)
    return [first, second], out


def compose(*words):
    """Chronological composition by coefficients of direct and circulation writes."""
    product = {(0, 0): np.eye(6)}
    for word in words:
        out = {}
        for (k, m), before in product.items():
            for (a, b), now in word.items():
                key = k + a, m + b
                out[key] = out.get(key, 0) + now @ before
        product = out
    return product


def fixed(mat):
    return {(0, 0): mat}


def half(t):
    # The link Fourier convention is the flux at A towards B.
    op = fixed((1 + np.exp(-1j * t)) / 2 * np.eye(6))
    for colour in (1, 2, 3):
        for side, pair in enumerate(((4, colour), (colour, 4))):
            term = swap_term(*pair)
            assert (term.left, term.right) == pair[::-1]
            mat = op.setdefault((term.flux, 0), np.zeros((6, 6), complex))
            mat[3 * (1 - side) + colour - 1, 3 * side + colour - 1] = (
                (1 - np.exp(-1j * t)) / 2 * term.amplitude
            )
    return op


def validate(word, source, targets):
    for key in word.keys() | targets.keys():
        value = word.get(key, np.zeros((6, 6))) @ source
        check(value, targets.get(key, np.zeros_like(source)))


def gates():
    basis, d, y, r, axes = controls()
    angles, red = prepare()
    initial = r[:3, :3] @ red
    check((basis @ axes[2] @ basis.T) @ initial, initial)
    # Match the Pauli orientation in the timed oscillator comparison.
    plus = basis.T @ initial
    z_frame = np.column_stack([plus, axes[0] @ plus])
    check(z_frame.conj().T @ z_frame, np.eye(2))
    for axis, target in zip(
        axes, ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]), strict=True
    ):
        check(z_frame.conj().T @ axis @ z_frame, target)
    start = np.vstack([basis, np.zeros((3, 2))])
    forward = half(pi / 2)
    inverse = half(3 * pi / 2)
    select = compose(fixed(d), forward, fixed(d), forward)
    undo = compose(inverse, fixed(d.conj().T), inverse, fixed(d.conj().T))
    swapped = np.vstack([np.zeros((3, 2)), basis])
    validate(select, start, {(0, 0): -1j * start @ P[0], (1, 0): swapped @ P[1]})
    validate(compose(select, undo), np.eye(6), {(0, 0): np.eye(6)})
    for sign in (1, -1):
        for index, frame in enumerate([np.eye(6), y, r]):
            for order in (0, 1):
                # Separate the two order amplitudes without copying either path.
                lap = sign * ((1 - 2 * order) if index < 2 else order)
                word = compose(
                    fixed(frame.conj().T),
                    select,
                    {(0, lap): ORDERS[order]},
                    undo,
                    fixed(frame),
                )
                projector = (np.eye(2) + (1 - 2 * order) * axes[index]) / 2
                validate(word, start, {(0, lap): start @ projector})
    return dict(
        port_pairs=[[0, 3], [1, 2], [11, 8]],
        third_colour_to_red=[round(t, 13) for t in angles],
        angle=round(ANGLE, 13),
        red_phase="−i",
        blue_phase="+1 with one direct write",
        directions=[[round(float(x), 13) for x in v] for v in basis.T],
        checked_axes=["X", "Y", "Z"],
    )


def run(mounted=False):
    helpers = stock.verify(mounted)
    sample = stars(mounted)
    pairs, patches, _ = read.m.source_data()
    raw = (read.HERE / "readings.json").read_bytes()
    broadcast = json.loads(raw)
    panels = json.loads(PANEL.read_bytes())
    assert broadcast["manifest_sha256"] == panels["manifest_sha256"] == read.m.PIN
    assert panels["parent_sha256"] == sha256(raw).hexdigest()
    cases = []
    for i, (panel, row) in enumerate(
        zip(panels["cases"], broadcast["cases"], strict=True)
    ):
        assert panel["faces"] == row["face"]
        (j,) = [j for j, pair in enumerate(pairs) if pair[:2] == row["face"]]
        cases.append(
            circuits(
                pairs[j], patches[j], row, panel, helpers[tuple(row["face"])], sample, i
            )
        )
    return dict(
        release=read.m.RELEASE,
        run=read.m.RUN,
        manifest_sha256=read.m.PIN,
        sample_sha256=DIGEST,
        sample=sample,
        broadcast_sha256=sha256(raw).hexdigest(),
        material=gates(),
        cases=cases,
    )


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("--archive", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    record = run(args.archive)
    path = HERE / "ports.json"
    if args.write:
        path.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    assert read.m.matches(path, record)
    print(
        "Verified signed colour kicks, charge reference and gated exit on both patches."
    )
