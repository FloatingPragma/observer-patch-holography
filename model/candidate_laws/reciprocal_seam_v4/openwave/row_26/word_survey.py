"""Three receiver colours on a fresh copy or behind a recorded visit."""

from hashlib import sha256
import json
from math import pi
from pathlib import Path

import numpy as np

from . import contact_clock as clock
from . import contact_words as c
from . import edge_survey as e

OUT = Path(__file__).with_suffix(".json")
PACK = c.pack
BASES = np.array(list(c.m.settings())).reshape(4, 3, 3, 3)
P = c.ODD
ID = np.eye(3)


def meter(angle=pi / 2):
    """Pull each of three receiver answers back through both live contacts."""
    turn = np.eye(9) + np.expm1(-1j * angle) * P
    u = np.kron(ID, turn) @ np.kron(turn, ID)
    ops = []
    for basis in BASES:
        for j, x in enumerate(basis):
            row = []
            for k in range(3):
                effect = u.conj().T @ np.kron(np.eye(9), basis[(j + k) % 3]) @ u
                row.append(np.einsum("ab,biaj->ij", x, effect.reshape(3, 9, 3, 9)))
            ops.append(row)
    return np.array(ops)


def hit(pair, ops):
    return np.einsum("tkij,ji->tk", ops, pair).real


def sharp(pair):
    """Read both site colours in one common basis on the earlier visit."""
    marked = np.zeros_like(pair, dtype=complex)
    for basis in BASES:
        for x in basis:
            for y in basis:
                z = np.kron(x, y)
                marked += z @ pair @ z / 4
    return marked


def incident(pair):
    """Order the pair as relay, receiver. The other tag touches the receiver."""
    relay = np.trace(pair.reshape((3,) * 4), axis1=1, axis2=3)
    return (pair + np.kron(relay, ID / 3)) / 2


def clock_reading(ops):
    """Test the stationary clock preparation at the A matching and read at three."""
    from . import first_replies as f

    ref, high, layers, _ = clock.prepare()
    base = clock.split(clock.words(ref.diagonal().real))
    rows = {}
    inputs = dict(
        reference=ref,
        opposite=2 * clock.EYE / 243 - ref,
        mixed=clock.EYE / 243,
        one_in_24=(23 * ref + high) / 24,
        one_in_7=(6 * ref + high) / 7,
        odd=high,
        local_odd=np.kron(np.eye(9) / 9, np.kron(P / 3, ID / 3)),
    )
    for name, rho in inputs.items():
        # All these preparations commute with common colour rotations.
        bulk = clock.split(clock.words(rho.diagonal().real))
        slope = -np.sum((bulk - base) * np.log(base))
        left, _, right = f.probes(rho, layers, ages=2)[1, :, 1]
        a = layers[0]
        inner = c.m.t.src.o.region(a @ rho @ a.conj().T, 2, 2)
        twin = hit(incident(inner), ops)
        # Remote variables condition only on their own sent tag.
        first = twin[:, 0].mean()
        assert np.max(abs(twin - [first, (1 - first) / 2, (1 - first) / 2])) < 1e-12
        single = -np.log(2) * (left + right - 1)
        dual = -np.log(2) * (left + 2 * first - 1.5)
        assert abs(slope + dual) < 1e-12
        if name != "local_odd":
            assert abs(slope + single) < 1e-12
        rows[name] = dict(
            single_hits=PACK([left, right]),
            twin_hit=PACK(first),
            matching_slope=PACK(slope),
            single_slope=PACK(single),
            twin_total_slope=PACK(dual),
        )
    return dict(kernel_sha256=sha256(clock.WITNESS.read_bytes()).hexdigest(), rows=rows)


def read():
    prior = json.loads(c.OUT.read_bytes())
    _, (a, b) = c.m.t.src.inputs()
    ops = meter()
    contact = c.effects()
    start = c.probabilities(np.eye(9)[None] / 9, contact)
    base = hit(np.eye(9) / 9, ops)
    assert np.max(abs(base - [0.5, 0.25, 0.25])) < 1e-13
    launches = dict(c.prepare())
    d = e.direction() / e.SCALE
    trials = dict(
        launches, up=launches["independent"] + d, down=launches["independent"] - d
    )
    rows = {}
    for name, rho in trials.items():
        before = a @ rho @ a.conj().T
        after = b @ before @ b.conj().T
        pair = c.m.t.src.o.region(before, 3, 2)
        late = c.m.t.src.o.region(after, 3, 2)
        table = c.probabilities(pair[None], contact)
        slopes = c.slopes(table, start)[0, :, 0]
        gains = hit(late, ops)
        used = hit(sharp(late), ops)
        slope = -((gains - base) * np.log(base)).sum(axis=1).mean()
        assert max(abs(slopes + slope)) < 1e-12
        assert abs(used[:, 0].mean() - 0.5 - (gains[:, 0].mean() - 0.5) / 4) < 1e-12
        change = c.readings(table)[0, :, 1] - c.readings(start)[0, :, 1]
        delta = (
            -(gains * np.log(np.maximum(gains, 1e-300)) - base * np.log(base))
            .sum(axis=1)
            .mean()
        )
        assert max(change + delta) <= -4 * (gains[:, 0].mean() - 0.5) ** 2 + 1e-12
        rows[name] = dict(
            receiver=PACK(gains),
            hit=PACK(gains[:, 0].mean()),
            after_record=PACK(used[:, 0].mean()),
            remote_slope=PACK(slope),
            bulk_slopes=PACK(slopes),
            finite_sum=PACK(change + delta),
        )
    return dict(
        chart=prior["chart"],
        contact_clock=clock_reading(ops),
        words_sha256=sha256(c.OUT.read_bytes()).hexdigest(),
        unit=c.UNIT,
        answer_order=["sent", "successor", "predecessor"],
        rows=rows,
        proper_volume=None,
        geometric_area=None,
    )


def test_effects():
    # Arbitrary coherences, both signs and altered exchange strengths.
    for angle in (0, pi / 3, pi / 2, -pi / 2, 2 * pi / 3, pi):
        u = np.sin(angle / 2) ** 2
        effect = meter(angle)[:, 0].mean(axis=0)
        exact = (1 + 2 * u * u) * np.eye(9) / 3 + u * (1 - u) * (P - np.eye(9) / 3)
        assert np.max(abs(effect - exact)) < 1e-13
        if 0 < u < 1:
            # The time response singles out the half-transfer probability.
            isotropic = np.stack([(np.eye(9) - P) / 6, P / 3])
            changes = c.readings(c.probabilities(isotropic, c.effects(angle)))[:, 0, 0]
            assert np.max(abs(changes - [u / 2, u])) < 1e-13
            remote = hit(np.eye(9) / 9, meter(angle))[0]
            r = 2 * u / 3
            slope = (changes[1] - changes[0]) * np.log((1 - r) / r)
            slope += u * (1 - u) * np.log(remote[1] / remote[0])
            if abs(u - 0.5) < 1e-13:
                assert abs(slope) < 1e-13
            else:
                assert slope * (0.5 - u) > 0.02
    # A coarse sign measurement preserves the mean tag reading for every input.
    effect = meter()[:, 0].mean(axis=0)
    even = np.eye(9) - P
    assert np.max(abs(P @ effect @ P + even @ effect @ even - effect)) < 1e-13
    # The recorded colour word retains at most one quarter of the positive slope.
    for p in (0, 1 / 3, 1):
        pair = (1 - p) * (np.eye(9) - P) / 6 + p * P / 3
        table = c.probabilities(pair[None], c.effects())
        assert np.max(abs(table[..., 0] - (1 - p) / 6)) < 1e-13
        assert np.max(abs(table[..., 1:] - (1 + p) / 12)) < 1e-13
        assert abs(np.vdot(P, sharp(pair)) - (1 + p) / 4) < 1e-13


def test_receiver():
    from .history_check import compare

    data = read()
    compare(
        data,
        json.loads(OUT.read_bytes()),
        (
            "receiver",
            "hit",
            "after_record",
            "remote_slope",
            "bulk_slopes",
            "finite_sum",
            "single_hits",
            "twin_hit",
            "matching_slope",
            "single_slope",
            "twin_total_slope",
        ),
    )
    prior = json.loads(c.OUT.read_bytes())
    for name, row in data["rows"].items():
        if name in prior["cases"]:
            held = prior["cases"][name]["last_link"]["slopes"]
            for i in range(2):
                assert abs(row["remote_slope"] + held[i][0]) <= 1
    assert data["rows"]["up"]["hit"] == PACK(0.49595)
    assert data["rows"]["down"]["hit"] == PACK(0.50405)
    assert data["rows"]["plus"]["hit"] == PACK(43 / 96)
    assert data["rows"]["minus"]["hit"] == PACK(55 / 96)
    # Independent native propagation in the full five-holder space.
    _, layers = c.m.t.src.inputs()
    for name, rho in list(c.prepare())[1:3]:
        for k in (0, 1):
            rho = layers[k] @ rho @ layers[k].conj().T
        rest = e.discard(rho, 2)
        ix = e.echo.ROWS[2]
        x = BASES[3, 2]
        state = np.zeros_like(rho)
        state[ix[:, None, :, None], ix[None, :, None, :]] = x[:, :, None, None] * rest
        for k in (0, 1):
            state = layers[k] @ state @ layers[k].conj().T
        final = c.m.t.src.o.region(state, 4, 1)
        raw = [np.vdot(BASES[3, j], final).real for j in (2, 0, 1)]
        assert (
            np.max(abs(np.array(data["rows"][name]["receiver"][11]) / c.UNIT - raw))
            < 1e-10
        )


def test_clock():
    saved = json.loads(clock.OUT.read_bytes())
    values = clock_reading(meter())
    assert values["kernel_sha256"] == saved["kernel_sha256"]
    rows = values["rows"]
    target = saved["entropy_slope"] / saved["unit"]
    assert abs(target - np.log(2) / 30) < 1.0e-10
    for name, v in [
        ("reference", 0),
        ("opposite", 0),
        ("mixed", 0),
        ("odd", 1),
        ("one_in_24", 1 / 24),
        ("one_in_7", 1 / 7),
    ]:
        assert rows[name]["single_hits"] == [PACK(0.5 + v / 60)] * 2
        assert rows[name]["twin_hit"] == PACK(0.5 + v / 120)
        assert rows[name]["matching_slope"] == PACK(v * np.log(2) / 30)
    assert rows["local_odd"]["single_slope"] == PACK(-np.log(2) / 12)
    assert rows["local_odd"]["twin_total_slope"] == PACK(-np.log(2) / 6)

    # Does the busy receiver alter the clock reference? Use the integer kernel
    # times powers of four throughout, with at most four terms per update.
    op = clock.kernel()
    assert abs(op).max() < 10**4
    for i in (0, 2, 1):  # A then just the receiver turn on B
        j = clock.INDEX.swapaxes(i, i + 1).ravel()
        r = op + 1j * op[j]
        op = r - 1j * r[:, j]
        k = clock.INDEX.swapaxes(2, 3).ravel()
        assert np.trace(op[k]) == 0
    # At the matrix level, an independent simultaneous tag averages to I/3.
    # Test the two remaining holders before the last two contacts in both orders.
    gate = np.eye(9) - (1 + 1j) * P
    live = np.kron(gate, gate)
    read = np.kron(ID, np.kron(gate, ID)) @ live
    for sender in (0, 3):
        receiver = 2 if not sender else 1
        effect = np.zeros((9, 9), complex)
        for basis in BASES:
            for x in basis:
                end = np.kron(
                    np.eye(3**receiver), np.kron(x, np.eye(3 ** (3 - receiver)))
                )
                start = (read.conj().T @ end @ read).reshape(3, 9, 3, 3, 9, 3)
                settings = (x, ID / 3) if not sender else (ID / 3, x)
                effect += np.einsum("ab,cd,bidajc->ij", *settings, start) / 12
        assert np.max(abs(effect - (np.eye(9) / 2 + (P - np.eye(9) / 3) / 8))) < 1e-13


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
