"""Test the order proof, then independently read the public contact index when supplied."""

from hashlib import sha256
import gzip
import json
from pathlib import Path
import sys

import numpy as np
import pytest

from . import eligible as el


def test_guard_and_order():
    # The native service rule resolves enrolment before the load test. Adjacent
    # visits update the same rank accumulator, forcing a strictly later value.
    seen = set()
    for home in (0, 2):
        for first in (False, True):
            for lower in (False, True):
                load = home
                statuses = []
                for leaf in ("H", "B") if first else ("B", "H"):
                    other = 2 - home if leaf == "H" else 0
                    strict = {load, other} == {2, 0}
                    statuses.append((leaf, load, strict))
                    if strict:
                        load = 1
                if not all((leaf == "H") == strict for leaf, _, strict in statuses):
                    assert home == 2 and not first
                    with pytest.raises(ValueError):
                        el.classify(home, -3 * lower, 2)
                    continue
                gate = next(x for leaf, x, _ in statuses if leaf == "B")
                m = int(el.classify(home, -3 * lower, gate))
                seen.add(m)
                for x in ((m, 0), (m + 1, -1)):
                    panel = long_data()["panels"][f"panel_{x[0]:02d}"]
                    assert panel["birth_first"] == first
                    assert panel["charge_A"] == -3 * lower
                    assert panel["write_AH"] == 3 * (home == 2) - 3 * lower
                    assert panel["gate_reference"] == x[1]
    assert seen == set(range(0, 12, 2))
    for gate in (2, 4, 16, 255):
        with pytest.raises(ValueError):
            el.classify(0, 0, gate)


def long_data():
    return json.loads((el.BASE / "long_13952.json").read_bytes())


def test_examples():
    receipt = json.loads((el.HERE / "eligible.json").read_bytes())
    assert receipt["manifest_sha256"] == el.PIN
    counts = receipt["counts"]
    assert (
        counts["all_three_core"]
        == sum(counts[f"settled_B_{i}"] for i in range(3))
        == 1605211
    )
    assert counts["formed_core_issuers"] == sum(
        counts[k]
        for k in (
            "outside_receiver",
            "core_original_partner",
            "third_with_H_outside",
            "all_three_core",
        )
    )
    size = 0
    for i, group in enumerate(receipt["issuer_index"]["groups"]):
        assert group["byte_offset"] == size and group["count"] > 0
        size += 4 * group["count"]
        a = group["example"]
        charge = a["settled_charges"][0]
        assert int(el.classify(a["loads"][0], charge, a["gate_byte"])) == 2 * i
        assert a["booked"] == [-charge, charge]
        assert a["strict_write"] == charge + 3 * (a["loads"][0] == 2)
    assert size == receipt["issuer_index"]["bytes"] == 4 * counts["settled_B_0"]
    for a in long_data()["examples"]:
        d, h = a["priority"]
        assert d != h
        m = int(el.classify(a["arrival"][0][2], -a["booked"][0], int(d < h)))
        assert a["panels"] == [f"panel_{m:02d}", f"panel_{m + 1:02d}"]


def verify_directory(work):
    # Start at the booking groups selected in the LDC directory by signed change.
    # Use the recipient's copy, initial vacancy and the partner's home load.
    meta = json.loads((work / "directory.json").read_bytes())
    assert meta["manifest_sha256"] == el.PIN
    _, core, r, g, back, _ = el.inputs(work)
    all_rows = [[] for _ in range(6)]
    total = 0
    with (work / "contacts.bin").open("rb") as f:
        for name, group in meta["groups"].items():
            if not name.startswith("formed_to_third/"):
                continue
            delta = int(name.split("/")[1])
            for offset, n, size, digest in group["pages"]:
                f.seek(offset)
                blob = f.read(n)
                assert sha256(blob).hexdigest() == digest
                codes = (
                    np.frombuffer(gzip.decompress(blob), "u1").reshape(4, size).T.copy()
                )
                x, t = np.divmod(np.cumsum(codes.view("<u4").ravel()), 3)
                b, h = g[x, t], g[x, r[x, 3]]
                take = (core[h] == 1) & (r[b, 0] == 0)
                total += int((core[h] == 1).sum())
                if not take.any():
                    continue
                assert delta in (0, 3)
                x, t, b, h = (v[take] for v in (x, t, b, h))
                gate = r[b, 4 + back[x, t]]
                assert np.isin(gate, [0, 4]).all()
                m = np.where(
                    gate == 0,
                    0 if delta else 1,
                    np.where(r[h, 0] == 0, 3 if delta else 4, 5 if delta else 2),
                )
                for i in range(6):
                    all_rows[i].append(x[m == i])
    assert total == 1605211
    groups = json.loads((el.HERE / "eligible.json").read_bytes())["issuer_index"][
        "groups"
    ]
    for rows, group in zip(all_rows, groups, strict=True):
        rows = np.sort(np.concatenate(rows)).astype("<u4")
        assert len(rows) == group["count"]
        assert sha256(rows.tobytes()).hexdigest() == group["sha256"]
    print("Contact index independently reproduces every sorted issuer list.")


if __name__ == "__main__":
    assert __debug__
    verify_directory(Path(sys.argv[1]))


def test_native_examples():
    from . import eligible_native as native

    doc = json.loads((el.HERE / "eligible.json").read_bytes())
    for group in doc["issuer_index"]["groups"]:
        q = group["example"]
        keys = np.array(q["owners"], dtype="<u4")
        s, u = q["strict_slots"]
        t, w = q["gate_slots"]
        rows = np.zeros((3, 18), "u1")
        rows[:, 0] = q["loads"]
        rows[0, 3], rows[0, 11] = s, t
        rows[0, 4 + t] = q["gate_byte"]
        back = np.zeros((3, 3), "u1")
        back[0, s], back[0, t] = u, w
        electric = np.zeros((3, 8), "i1")
        electric[:, 6] = q["settled_charges"]
        rows[0, 12] = native.choice(keys[:1], 32, 157)[0]
        rows[0, 13] = (
            native.choice(keys[:1], 52, 3) + 4 * native.choice(keys[:1], 53, 3)
        )[0]
        rows[0, 14:16] = [(q["incoming"] >> 1) & 1, q["incoming"] & 1]
        arg = tuple(np.array([i]) for i in range(3)) + (
            keys,
            rows,
            None,
            back,
            electric,
        )
        assert native.verify(*arg) == q["gate_byte"]
        rows[0, 4 + t] ^= 1
        with pytest.raises(ValueError, match="ballot"):
            native.verify(*arg)
        rows[0, 4 + t] ^= 1
        electric[0, 6] = -3 - electric[0, 6]
        with pytest.raises(ValueError, match="opening"):
            native.verify(*arg)
