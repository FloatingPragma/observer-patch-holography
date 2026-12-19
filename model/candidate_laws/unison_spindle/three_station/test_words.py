"""Audit local clock slots, relay gates and the bypass in the settled journals."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pytest

from ...chime import sphere
from ...unison import versions

HERE = Path(__file__).parent


def check_seals(log, row, book):
    """Check delivery from the saved active roots. Rebuilding those requires pass.npz."""
    digest = sha256(book["active_root"].tobytes()).hexdigest()
    assert {r["receiver"] for r in row["receipts"]} == {0, 494, 500, 506, 1279}
    for r in row["receipts"]:
        home = r["receiver"]
        # Build the owner's disjoint incoming sets directly by graph distance.
        seen = front = {home}
        routes = [(home, 0, None)]
        for step in range(1, r["seal"] - row["writes"]):
            front = {j for i in front for j in log["neighbors"][i]} - seen
            assert front
            routes.extend((j, step, None) for j in front)
            seen = seen | front
        assert len(seen) == 1280
        assert r["active_sha256"] == digest
        assert r["seal"] == book["seal"][home] == r["last_receipt"] + 1
        assert r["local_sha256"] == book["local_root"][home].tobytes().hex()
        versions.check_seal(
            routes,
            row["writes"],
            home,
            book["active_root"][home],
            digest,
            book["hand"][r["last_receipt"], home],
            book["local_root"][home],
        )


@pytest.mark.parametrize(
    ("root", "file"),
    [
        ("settlements", "measurements.json"),
        ("bypass", "control.json"),
        ("double", "double.json"),
    ],
)
def test_relay_and_bypass(root, file):
    report = json.loads((HERE / file).read_bytes())
    runs = HERE / root
    manifest = json.loads((runs / "manifest.json").read_bytes())
    baseline = json.loads((HERE / "measurements.json").read_bytes())["arms"]
    extra = {
        "settlements": [],
        "bypass": [[199, 323]],
        "double": [[199, 323], [200, 323]],
    }[root]
    assert [k[:2] for k in manifest["knobs"][3:]] == extra
    moves = json.loads((HERE / "routes.json").read_bytes())["L3-1804"]["best"][0][
        "moves"
    ]
    assert len(moves) == len({m[2] for m in moves}) == 12
    assert [m[2] for m in moves[::4]] == [494, 506, 500]
    assert moves[-1][3] == 494
    assert report["release"]["record"] == report["arms"]["000"]["record"]
    assert (
        set(report["arms"]) == set(manifest["arms"]) == {f"{i:03b}" for i in range(8)}
    )
    for arm, row in report["arms"].items():
        pin = manifest["arms"][arm]
        folder = runs / arm
        for f in ("home.json", "versions.npz"):
            assert sha256((folder / f).read_bytes()).hexdigest() == pin["files"][f]
        log = json.loads((folder / "home.json").read_bytes())
        assert log["passes"] == row["writes"] == pin["writes"] == 316
        assert row["record"] == log["records_sha256"]
        for bit, (t, e, h, p, _), (label, edge, side, _) in zip(
            arm, moves[::4], manifest["knobs"][:3], strict=True
        ):
            m = row["moments"][str(h)]
            assert (t, e) == (label, edge) == (m["label"], m["edge"])
            assert side == int(h > p)
            assert (m["low"] > m["high"]) == ((bit == "0") == (h < p))

        sphere.verify(log)
        with np.load(folder / "versions.npz", allow_pickle=False) as book:
            check_seals(log, row, dict(book))
        codes = sphere._codes(log)

        def slot(h, p, t):
            return 3 * (t - 1) + log["partners"][h].index(p)

        def at(h, s):
            return [int(codes[h, s]) // d % 3 for d in (27, 9, 3, 1)]

        # Join the incoming and next outgoing local appointments at each home.
        # All intermediaries have exactly adjacent slots even across writes.
        stations = []
        assert len(row["path"]) == len(moves)
        for j, (t, _, h, p, _) in enumerate(moves):
            left = at(h, slot(h, p, t))
            right = at(p, slot(p, h, t))
            assert row["path"][j] == left
            assert right == [left[1], left[0], left[3], left[2]]
            if j:
                t0, _, source, dest, _ = moves[j - 1]
                assert h == dest
                assert slot(h, p, t) == slot(h, source, t0) + 1
            if j % 4 == 0:
                stations.append(left)
            if j % 4 == 3:
                stations.append(right)
        assert stations == row["contacts"]
        sent, b_in, b_out, c_in, c_out, returned = stations
        a, b, c = (bit == "0" for bit in arm)
        assert (sent[3] == 0) == (b_in[1] == 0) == a
        assert (b_out[3] == 0) == (c_in[1] == 0) == (a and b)
        assert (c_out[3] == 0) == (a and b and c)
        assert (returned[1] == 0) == ((not a and root != "double") or (a and b and c))
        expected = [
            k[:2]
            for bit, k in zip(arm, manifest["knobs"][:3], strict=True)
            if bit == "1"
        ]
        assert row["flips"] == sorted(expected + extra)
        if a:
            assert row["record"] == baseline[arm]["record"]
        assert (sent[3] == returned[1] == 0) == (arm == "000")

        # The whole chosen route must end at exactly the first blocked gate.
        # On the double control, all later pairs are single-single.
        if a or root == "double":
            stop = 4 * (arm + "1").index("1")
            path = [[0, 1, 1, 0]] * stop
            if stop < 12:
                path += [[0, 1, 0, 1]] + [[1, 1, 1, 1]] * (11 - stop)
            assert row["path"] == path
        if not a and root == "double":
            # The vacancy stays for both full writes and leaves late for 495.
            local = [
                at(494, s) for s in range(slot(494, 495, 199), slot(494, 489, 201) + 1)
            ]
            assert local == [[0, 1, 0, 1]] * 6 + [
                [0, 1, 1, 0],
                [1, 1, 1, 1],
                [1, 1, 1, 1],
            ]
        elif not a:
            # Follow every intervening appointment, including all holds.
            home = 494
            hops = []
            s = slot(494, 495, 199)
            # Each move restarts at the receiver's next local slot.
            for _ in range(9):
                assert s // 3 < 201
                u, v, _, y = at(home, s)
                assert (u, v) == (0, 1)
                if y == 0:
                    peer = log["partners"][home][s % 3]
                    t = s // 3 + 1
                    hops.append((t, peer))
                    home, s = peer, slot(peer, home, t)
                    if home == 494:
                        break
                s += 1
            if root == "settlements":
                assert hops == [(199, 489), (200, 491), (201, 489), (201, 494)]
            else:
                assert hops == [(200, 489), (201, 494)]
            assert s == slot(494, 489, 201)
