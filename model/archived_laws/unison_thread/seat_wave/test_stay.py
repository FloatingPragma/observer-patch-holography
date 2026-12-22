"""Check the conditional price and each transmission through the first destination."""

from hashlib import sha256
import json
import numpy as np
import pytest
from scipy.special import ndtr

from ..reading_check import check_readings
from . import coarse
from . import launch as l
from . import launch_check, settle as s, stay as h

pytestmark = pytest.mark.usefixtures("archive_arithmetic")


def test_scores_and_integrals():
    assert (
        sha256(h.PACKET.read_bytes()).hexdigest()
        == "ff12d48fa43daa61bf514c17788feacb8db086cfb5496fa41dcb96bc04812b8f"
    )
    a = h.report()
    b = coarse.report()
    check_readings(a, json.loads((s.HERE / "stay.json").read_bytes()))
    check_readings(b, json.loads((s.HERE / "coarse.json").read_bytes()))
    first = {}
    for name in ("launch", "larger", "repeat_launch"):
        first.update(json.loads((s.HERE / (name + ".json")).read_bytes()))
    with np.load(h.PACKET, allow_pickle=False) as data:
        for k, row in a.items():
            full, additive = data[k + "_signed"]
            for m, price in ((full, 0.5), (additive, 0.5), (full, 0.0), (full, 1.0)):
                p = h.integrate(m, price)
                np.testing.assert_allclose(
                    p, h.integrate(m, price, adaptive=True), atol=1e-10, rtol=0
                )
                assert (p > 0).all()
                np.testing.assert_allclose(p.sum(axis=1), 1, rtol=0, atol=1e-14)
            for name in ("expected", "log_ratio"):
                np.testing.assert_allclose(
                    b[k]["first"][name],
                    first[k]["motion"]["additive"][name],
                    atol=1e-10,
                    rtol=0,
                )
                np.testing.assert_allclose(
                    b[k]["held"][name],
                    row["hidden"]["additive"][name],
                    atol=1e-10,
                    rtol=0,
                )
            assert b[k]["both"]["expected"] >= max(
                b[k][x]["expected"] for x in ("held", "first")
            )
            assert row["held"]["below"][0] == row["held"]["below"][1]
            assert (
                row["held"]["count"] + row["miss"]
                == row["trials"]
                == first[k]["trials"]
            )


def test_equal_edges():
    # For three equal means, the common-normal CDF of the meter is uniform.
    m = np.repeat(np.array([-3.0, 0.0, 1.0, 2.0])[:, None], 3, axis=1)
    for price in (0.0, 0.5, 1.0):
        f = ndtr((price - m) / np.sqrt(3))
        # The unconditional first-destination integral is 7/24.
        exact = (7 / 24) / 4 + 0.75 * ((1 + f) ** 3 - 1) / 24
        np.testing.assert_allclose(
            h.integrate(m, price)[:, :3], exact, atol=1e-12, rtol=0
        )


def test_slots_and_following_words():
    with (
        np.load(h.PACKET, allow_pickle=False) as data,
        np.load(launch_check.PACKET, allow_pickle=False) as old,
    ):
        for key in [*s.LAUNCH, *s.LARGER, *s.STAY]:
            archive = data if key in s.STAY else old
            head = json.loads(archive[key + "_through"].item())
            lab = archive[key + "_orders"]
            rows, y, held, at, z = (
                data[key + "_" + name]
                for name in ("rows", "y", "stay", "at", "closing")
            )
            words = l.sphere._codes(head).reshape(len(head["faces"]), -1, 3).astype(int)
            peers = np.array(head["neighbors"])
            allocated = set()
            checks = []
            for i, (k, a, q) in enumerate(rows):
                t = k + 1
                # Every potential deciding edge at this close belongs to one
                # origin. Include all later deciding edges of the receivers.
                for j, b in enumerate(peers[a]):
                    assert lab[t, b, at[i, j]] == a
                    assert at[i, j] == (0 if z[i, j] > 0.5 else 2)
                    for c in peers[b]:
                        item = (t, min(b, c), max(b, c))
                        assert item not in allocated
                        allocated.add(item)
                if y[i] == 3:
                    assert held[i] == 3
                    continue
                j = y[i]
                b = peers[a, j]
                slot = at[i, j]
                # Count gain from the *other* end of each contact at B.
                keeps = True
                for r in range(slot + 1, 3):
                    c = lab[t, b, r]
                    (match,) = np.flatnonzero(lab[t, c] == b)
                    w = words[c, t, match]
                    assert w // 27 == 1 and w // 9 % 3 == 1 + q
                    if w // 3 % 3 != 1:
                        keeps = False
                        break
                checks.append((z[i, j], keeps))
                assert held[i] == (j if keeps else 3)
                if keeps:
                    assert words[b, t, 2] // 3 % 3 == 1 + q
            r = np.asarray(checks)
            answer = h.conditional(r[:, 0], r[:, 1].astype(bool))
            assert answer["one"]["impossible"] == sum((r[:, 0] < 1) & (r[:, 1] == 0))
            np.testing.assert_allclose(
                answer["zero"]["log_ratio"],
                np.log(4) * sum((r[:, 0] > 0) & (r[:, 0] < 0.5)),
            )


def test_new_delivery():
    ((key, head, tape),) = s.verified(s.HOLD, s.STAY, s.stay_pin())
    assert key == "1973001" and head["passes"] == 652 and "seed" not in head
    repeat = json.loads((s.HERE / "repeat_launch.json").read_bytes())[key]
    assert (
        repeat["labels"] == 63
        and repeat["max_difference"] <= l.TOL < repeat["stopped_difference"]
    )
    with np.load(h.PACKET, allow_pickle=False) as data:
        recorded, _ = l.window.through(head, tape, 97)
        assert json.loads(data[key + "_through"].item()) == recorded
        np.testing.assert_array_equal(tape["rate"][:97], data[key + "_loops"])
        np.testing.assert_array_equal(tape["lab"][:97], data[key + "_orders"])
        np.testing.assert_array_equal(
            tape["lo"][0] - tape["hi"][0], data[key + "_opening"]
        )
        for col, v in h.one(head, tape, 63).items():
            if col == "signed":
                np.testing.assert_allclose(v, data[key + "_" + col], atol=1e-6, rtol=0)
            else:
                np.testing.assert_array_equal(v, data[key + "_" + col])
