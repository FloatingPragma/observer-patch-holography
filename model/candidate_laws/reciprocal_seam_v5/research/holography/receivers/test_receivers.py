"""Small independent checks of the pin, witnesses, sign convention and exact inverses."""

import json
import subprocess

import numpy as np

from . import assess, atlas, four, glue
from .stream import HERE, PANEL, PIN, ROW, decode, inputs


def report(k):
    return json.loads((HERE / f"{k}.json").read_text())


def test_inputs_and_witnesses():
    _, d, hist = inputs()
    assert np.array_equal(report("survey")["distances"], d)
    assert set(hist) == set(PANEL)
    for name in ["survey", "four", "glue", "near", "axis", "central"]:
        assert report(name)["manifest_sha256"] == PIN
    assert report("glue")["common_extrema"] == 7 * report("survey")["origins"]
    x = report("four")["witness"]["1"]
    y = report("four")["witness"]["6"]
    assert x["key"] == 1426063360 and x["versions"][:5] == [
        9131,
        9130,
        9132,
        9132,
        7395,
    ]
    assert y["key"] == 1378093056 and y["versions"][:5] == [
        11901,
        11902,
        11900,
        11900,
        10237,
    ]
    assert (x["versions"][0] - x["versions"][4]) - (
        d[0, 4] - y["versions"][0] + y["versions"][4]
    ) / 2 == 704
    v = report("survey")["examples"]["deficit"]["versions"]
    assert v[0] + v[5] + d[0, 5] + d[1, 3] == 18404
    assert d[0, 1] + d[0, 3] + v[1] + v[3] + d[1, 5] + d[3, 5] == 18402


def test_fibres():
    s = report("survey")
    m = s["largest_menu"]
    assert 2**11 < m["distinct_b"] <= 2**12
    a, b = s["collision"]
    assert a["load"] == b["load"]
    assert a["ports"][:4] == b["ports"][:4]
    assert a["versions"][:4] == b["versions"][:4]
    assert b["versions"][4] - a["versions"][4] == 644
    small = report("spheres")["levels"]
    assert sum(row["counts"]["chart_recovered"] for row in small) == 19336076
    assert all(item["counts"]["defects"] == 0 for item in small)


def test_coding():
    rows = np.zeros(243, dtype=ROW)
    rows["lags"] = np.arange(243)
    assert len(set(zip(*decode(rows), strict=True))) == 243
    rows["reports"] = 0b1110010001101101
    assert assess.record(rows[0])["ports"] == [3, 2, 1, 0, 1, 2, 3]
    saved = report("atlas")
    for h, score in zip(saved["counts"], saved["errors"], strict=True):
        assert atlas.scores([h.get(str(i), 0) for i in range(256)]) == score
        assert min(score) == 0 and max(score) > 0


def test_signed_roundtrip_and_ambiguity():
    records = report("four")
    roads = report("glue")
    rows = [
        *records["near_b"],
        *records["witness"].values(),
        *report("survey")["examples"].values(),
        *[item[0] for item in report("central")["report"]],
    ]
    t = np.array([z["versions"] for z in rows]).T
    ports = np.array([z["ports"] for z in rows]).T
    lead = (t[0] + 1 - t[1:4]) // 2
    s = glue.signs(ports[4], ports[6])
    assert set(s) == set(range(4))
    a = glue.chart(t[0], t[4], lead, s)
    b = glue.wide(a, t[0], t[4], lead, s, 1674)
    c = np.array(roads["anchors"])
    d = np.array(roads["other_anchors"])
    initial = four.lift(t[0], t[4], lead, s)
    for j, r in enumerate(t):
        assert np.array_equal(four.diff(initial, four.ANCHOR[j]), r)
        for k in [0, 1, 3, 4]:
            y = (4 - k) * (a - c[j, :, None]) + k * (b - d[j, :, None])
            pos = glue.contrasts(y)
            assert np.array_equal(np.max(abs(y), axis=0), 4 * r)
            assert np.array_equal(glue.invert(pos, 4 * r, j < 4), y)
            assert np.array_equal(
                pos + glue.contrasts(((4 - k) * c + k * d).T)[:, j, None],
                glue.contrasts((4 - k) * a + k * b),
            )
    assert [np.ptp(z[4]) / 2 for z in (c, d)] == [2, 837]
    assert not np.array_equal(glue.invert(glue.contrasts(a), t[0], False), a)


def test_central():
    rows = report("central")["pairs"]
    assert len(rows) == 21
    assert all((d == 1) == (mode != "abstain") for _, _, mode, _, d, _, _ in rows)
    assert sum(t == 0 for _, _, mode, _, _, t, _ in rows if mode != "abstain") == 4
    assert sum(q[-1] == False for q in rows) == 12


def test_contacts():
    a = report("contacts")
    b = report("lines")
    assert b["inputs"] == a["inputs"]
    assert b["pairs"] == a["pairs"] == 228615615
    assert sum(r[-1] for r in a["cross"]) == b["pairs"]
    assert sum(r[-1] for r in a["cross"] if r[0] and r[2] == 2) == 9908
    assert all(r[1] == 1 for r in a["cross"] if r[0])
    assert b["profiles"]["lines"] == report("resolution")["lines"]
    assert sum(k > 0 for k in b["profiles"]["lines"]) == 6
    assert sum(map(sum, b["distance"][1:])) == 201848905
    assert all(not any(row[:7]) and row[-1] == 0 for row in b["distance"][1:])
    assert sum(b["distance"][0][7:22]) == 19422946
    assert sum(row[0] for row in b["equal_gain"][1:]) == 173726209


def test_second_map_exact_inverse():
    from . import lines

    _, d, _ = inputs()
    examples = [v[0] for v in report("lines")["examples"].values()]
    examples.extend(report("four")["near_b"])
    t = np.hstack((d, np.array([k["versions"] for k in examples]).T)).astype(np.int64)
    anchors = lines.position(d)
    x = lines.position(t)
    for j, own in enumerate(t):
        rel = x - anchors[:, j, None]
        assert np.array_equal(lines.recover(j, own, rel, anchors), t)
        assert (np.max(abs(rel), axis=0) <= 21 * own).all()
    assert np.array_equal(
        anchors[:, 1:4] - anchors[:, 0, None], 21 - 28 * np.eye(3, dtype=int)
    )
    assert abs(round(np.linalg.det(anchors[:, 1:4] - anchors[:, 0, None]))) == 80 * 7**3


def test_history_names_are_only_aliases():
    from . import identity as h

    rng = np.random.default_rng(492)
    for n in (1, 2, 35, 84, 159):
        labels = rng.integers(0, 6, size=n, dtype=np.int32)
        edges = rng.integers(-1, n, size=(n, 3), dtype=np.int32)
        classes, unknown, stats, _ = h.divide(labels)
        direct = list(map(int, labels))
        for _step in range(5):
            equivalence = np.equal.outer(classes[:n], classes[:n])
            expected = np.equal.outer(direct, direct)
            assert np.array_equal(equivalence, expected)
            assert stats == [
                len(set(direct)),
                int((expected.sum(axis=1) == 1).sum()),
                int(expected.sum(axis=1).max()),
            ]
            if not len(unknown):
                break
            words = [
                (x, *(direct[j] if j >= 0 else -1 for j in row))
                for x, row in zip(direct, edges, strict=True)
            ]
            catalog = {x: i for i, x in enumerate(sorted(set(words)))}
            direct = [catalog[x] for x in words]
            unknown, stats, _ = h.refine(classes, unknown, edges[unknown])


def test_return_slot():
    from .reciprocal import slots

    graph = np.array([[1, 2, 3], [0, 3, 3], [0, 3, 3]], dtype=np.uint32)
    tape = np.array([[1, -1, -128], [-1, -128, -128], [1, -128, -128]], dtype=np.int8)
    keys = np.arange(3, dtype=np.int32)
    back = slots(keys, keys, graph, tape)
    assert back.tolist() == [[0, 0, 3], [0, 3, 3], [1, 3, 3]]
    tape[1, 0] = 0
    with np.testing.assert_raises(AssertionError):
        slots(keys, keys, graph, tape)


def test_identity():
    s = report("identity")
    t = report("early")
    assert s["inputs"] == t["inputs"] == report("contacts")["inputs"]
    assert s["origins"] == t["origins"] == 152773440
    assert (
        s["trace"][-2]["counts"]
        == s["trace"][-1]["counts"]
        == [152760903, 152748366, 2]
    )
    assert s["check"]["common_peer"] == s["check"]["different_slot"] == 12454
    assert s["check"]["pairs"] == 12537
    assert t["trace"][-2]["counts"] == [152773438, 152773436, 2]
    assert t["trace"][-1]["counts"] == [152773440, 152773440, 1]
    assert t["trace"][-1]["round"] == 5
    x, y = s["initial"]
    assert x["current"] != y["current"]
    assert all(x[k] == y[k] for k in ("load", "versions", "ports"))


def test_surface_comparisons_and_rings():
    from .surface import PLAN, digest

    study = report("surface")
    assert study["plan"] == PLAN == digest(HERE / "SURFACE_PLAN.md")
    assert study["manifest_sha256"] == PIN
    assert study["receivers"] == list(PANEL)
    n = study["results"]["rows"]
    assert n == 152773440
    stock = report("stock")
    assert stock["joined_sha256"] == study["inputs"]["source"]
    assert stock["table"] == np.diag([21818714, 109125040, 21829686]).tolist()
    first = study["results"]
    assert first["inner_edges"] == 201848905 and first["open_slots"] == 39506
    assert (n - first["interface"]) * 7 == 1069226865
    assert first["anonymous"][8:] == [[n - 1, n - 2, 2], [n, n, 1]]
    assert all(
        a[0] < b[0]
        for a, b in zip(first["anonymous"][:-1], first["anonymous"][1:], strict=True)
    )
    for j, (local, measured) in enumerate(first["panels"]):
        assert not local["boundary"] and measured["boundary"]
        assert (
            local["port_errors"]
            == measured["port_errors"]
            == measured["version_errors"]
            == 0
        )
        assert local["version_errors"] == (759 if j < 4 else 0)
        assert local["interior_either"] == (191 if j < 4 else 0)
        assert (
            local["positive_minima"]
            == local["outside_supplied_first"]
            == (497 if j < 4 else 0)
        )
    layers = [n, 29832, 29810, 29944, 29802, 29772]
    assert sum(layers[1:]) == 149160 and n * 7 == 1069414080
    for width, name in [(4, "collar4"), (5, "collar5"), (64, "collar")]:
        other = report(name)
        for key in ("inputs", "receivers", "manifest_sha256"):
            assert other[key] == study[key]
        row = other["results"]
        assert row["layers"][:6] == layers[: width + 1]
        assert len(row["layers"]) == width + 1 and len(row["panels"]) == 7
        for j, answer in enumerate(row["panels"]):
            assert answer["versions"] == int(width == 4 and j < 4)
            assert answer["ports"] == 0
            assert sum(answer["both"]) == sum(answer["counts"]) == n
            if width >= 5:
                expect = [152772681, 568, 144, 30, 16, 1] if j < 4 else [n]
                assert (
                    answer["both"]
                    == answer["counts"]
                    == expect + [0] * (width + 1 - len(expect))
                )
                assert answer["required"] == (5 if j < 4 else 0)
                if j < 4:
                    assert answer["witness"] == 1986912345


def test_tiny_contact_replay_and_tied_ingress(tmp_path):
    # Seven receivers in a tree, plus one exterior home joining leaves 1 and 5.
    # The shortcut ties both paths from 0 to 5. Only the exterior route uses slot 0.
    links = [[1, 2, 3], [0, 7], [0], [0, 4], [3, 5, 6], [4, 7], [4], [1, 5]]
    edges = np.full((8, 3), 2**32 - 1, dtype="<u4")
    charge = np.full((8, 8), -128, dtype="i1")
    distance = np.full((8, 8), 99, dtype=int)
    np.fill_diagonal(distance, 0)
    for x, peers in enumerate(links):
        edges[x, : len(peers)] = peers
        charge[x, : len(peers)] = 0
        distance[x, peers] = 1
    # All-pairs dynamic programming independent of the forecast kernel.
    for x in range(8):
        distance = np.minimum(distance, distance[:, x, None] + distance[None, x, :])
    assert distance[0, 5] == 3 and distance[1, 5] == 2
    edges.tofile(tmp_path / "neighbors.u32")
    charge.tofile(tmp_path / "electric.i8")
    np.array([*range(7), -1], dtype="<i4").tofile(tmp_path / "index.i32")
    rows = np.zeros(7, dtype=ROW)
    for x in range(7):
        d = distance[x]
        marks = 0
        for j in range(7):
            slot = (
                3
                if j == x
                else min(s for s, y in enumerate(links[j]) if d[y] + 1 == d[j])
            )
            marks |= slot << (2 + 2 * j)
        lag = sum(
            3**i * (1 + d[0 if j < 4 else 4] - d[j])
            for i, j in enumerate([1, 2, 3, 5, 6])
        )
        rows[x] = (x, d[0], d[4], lag, marks)
    rows.tofile(tmp_path / "rows")

    def run(kernel, mode):
        exe = tmp_path / kernel
        if not exe.exists():
            subprocess.run(
                ["c++", "-std=c++17", str(HERE / f"{kernel}.cpp"), "-o", str(exe)],
                check=True,
            )
        return json.loads(
            subprocess.check_output(
                [
                    str(exe),
                    str(tmp_path / "rows"),
                    str(tmp_path),
                    "7",
                    "8",
                    mode,
                    *map(str, range(7)),
                ],
                text=True,
            )
        )

    result = run("surface", "all")
    assert result["interface"] == 2
    bare, imports = result["panels"][0]
    assert bare["version_errors"] == 0 and bare["port_errors"] == 1
    assert bare["positive_minima"] == 0 and bare["outside_supplied_first"] == 1
    assert not imports["version_errors"] and not imports["port_errors"]
    minimal = run("collar", "0")
    assert minimal["panels"][0]["ports"] == 1 and minimal["panels"][1]["versions"] == 1
    replay = run("collar", "1")
    assert replay["layers"] == [7, 1]
    assert all(p["versions"] == p["ports"] == 0 for p in replay["panels"])
    assert replay["panels"][0]["counts"] == [7, 0]
    assert replay["panels"][0]["both"] == [6, 1]
    # A changed target field must change the score while leaving the forecast fixed.
    rows[5]["reports"] ^= 1 << 2
    rows.tofile(tmp_path / "rows")
    changed = run("collar", "1")
    replay["panels"][0]["ports"] = 1
    assert changed == replay


def test_all_certified_first_entries():
    from .prefix import compare

    saved = report("prefix")
    assert saved["manifest_sha256"] == PIN
    assert compare(saved) == saved["histories_sha256"]
    h = saved["pattern"]
    assert sum(h.values()) == saved["size"] == 296040529
    assert h["112"] == 4539 and h["127"] == 152773440
    assert saved["size"] - h["0"] == 284104348
    assert (
        sum(int(k).bit_count() * n for k, n in h.items())
        == saved["total"]
        == 1594628602
    )
    for j, record in enumerate(saved["panels"]):
        assert record["receiver"] == PANEL[j]
        assert record["last"] + 1 == record["cut"]
        assert sum(n for k, n in h.items() if int(k) & (1 << j)) == record["origins"]
        assert (
            record["outside_c"] == record["need_more_than_c"] == (0 if j < 4 else 4539)
        )
        assert (
            record["max_radius"]
            == record["route_radius"]
            == (13952 if j < 4 else 13954)
        )


def test_later_public_reports():
    from hashlib import sha256
    from struct import pack

    from .decisions import draws

    n = report("loads")
    assert n["manifest_sha256"] == PIN and n["inputs"] == report("surface")["inputs"]
    c = n["counts"]
    assert sum(c["vacancy"] + c["double"]) == c["selected"] == 12571851
    assert (
        sum(
            (i + 2) * (x + y)
            for i, (x, y) in enumerate(zip(c["vacancy"], c["double"], strict=True))
        )
        == c["peers"]
    )
    d = report("decisions")
    assert d["manifest_sha256"] == PIN
    s = d["stars"]
    assert (
        s["stay"] + s["exchange"] == s["read_peer"] + s["read_center"] == c["selected"]
    )
    assert s["wrong"] > 0 and s["impossible"] > 0
    for x in s["examples"]:
        i, j = x["peer"], x["partner"]
        bit = (
            sha256(draws(d["seed"], d["shot"]) + pack("<QQ", *sorted((i, j)))).digest()[
                0
            ]
            & 1
        )
        other = (
            x["before"]
            if x["next_reader"] == j
            else (x["next_load"] if x["exchange"] else None)
        )
        if other is not None:
            assert (((other + 1) // 2 + (bit ^ (i > j))) != 1) == x["exchange"]
        assert (x["before"] != x["next_load"]) == x["exchange"]
    a = d["internal"]
    assert a["internal"] == 201848905 and a["exits"] == 39506
    m = a["matches_by_successors"]
    assert m == list(map(sum, a["by_successors"]))
    assert all(x > 0 for x in m)
    assert sum(m) + a["equal"] + a["strict"] == a["internal"]
    assert a["read_lo"] + a["read_hi"] == sum(m[1:])
    assert a["supplement"] == m[0] and a["wrong"] > 0 and a["impossible"] > 0


def test_final_tie_has_exactly_two_indistinguishable_placements(tmp_path):
    from struct import iter_unpack

    from .loads import count_paths

    n = 4
    rows = np.zeros(n, dtype=ROW)
    rows["k"] = np.arange(n)
    rows["reports"] = [1, 0, 1, 2]
    path = tmp_path / "rows"
    rows.tofile(path)
    np.arange(n, dtype="<i4").tofile(tmp_path / "index.i32")
    edges = np.full((n, 3), 2**32 - 1, dtype="<u4")
    meter = np.full((n, 8), -128, dtype="i1")
    readings = np.zeros((n, 10), dtype="u1")
    # First contact exchanges. The middle pair then sees two singles.
    # Both sides of the last tie have no further service.
    for rank, (x, y, l, r) in enumerate([(0, 1, 1, 0), (1, 2, 1, 1), (2, 3, 1, 2)], 1):
        for a, b, u, v in [(x, y, l, r), (y, x, r, l)]:
            s = int(np.sum(meter[a, :3] != -128))
            edges[a, s] = b
            meter[a, s] = 0
            readings[a, s] = u + 4 * v
            readings[a, 3 + 2 * s] = rank
    edges.tofile(tmp_path / "neighbors.u32")
    meter.tofile(tmp_path / "electric.i8")
    output = tmp_path / "result"
    exe = tmp_path / "placements"
    subprocess.run(
        ["c++", "-std=c++17", str(HERE / "placements.cpp"), "-o", str(exe)], check=True
    )
    for bit in (0, 1):
        readings[:, 9] = [0, 1, 1 + bit, 2 - bit]
        readings.tofile(tmp_path / "offers.bin")
        report = json.loads(
            subprocess.check_output(
                [str(exe), str(path), str(tmp_path), "4", "4", str(output)], text=True
            )
        )
        assert report["internal"] == 3 and report["supplement"] == 1
        assert list(iter_unpack("<IIBB", output.read_bytes())) == [
            (0, 1, 1, 0),
            (2, 3, 0, bit),
        ]
    answer = count_paths(tmp_path, path, n, n, output)
    assert answer["selected"] == 1
    assert list(iter_unpack("<3I4B", output.read_bytes())) == [(1, 0, 1, 0, 1, 1, 1)]
