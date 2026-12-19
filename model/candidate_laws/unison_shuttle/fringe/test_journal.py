"""Check the extra readings and the native seal separately on real deliveries."""

from copy import deepcopy
from hashlib import sha256
import json

import numpy as np
import pytest
from scipy.sparse.csgraph import shortest_path

from . import journal


def sample(key):
    native = journal.ORIGINAL / key
    log = json.loads((native / "home.json").read_bytes())
    with (
        np.load(native / "pass.npz") as t,
        np.load(native / "versions.npz") as b,
        np.load(journal.ROOT / key / "counts.npz") as c,
    ):
        return log, dict(t), dict(b), dict(c)


def check_journal(log, tape, book, reports, receipt):
    """Recompute each origin's extra chain using the received side order."""
    n, T = len(log["faces"]), log["passes"]
    assert set(reports) == {"misses", "dark", "roots"}
    for k, shape, dtype in (
        ("misses", (T, 120, 2), "<u2"),
        ("dark", (T, 42), "<u2"),
        ("roots", (T, n, 32), "u1"),
    ):
        assert reports[k].shape == shape and reports[k].dtype == dtype
    faces = np.array(log["faces"])
    # Build side ids independently by sorting pairs of corners.
    edges = [[tuple(sorted((f[i], f[(i + 1) % 3]))) for i in range(3)] for f in faces]
    index = {e: i for i, e in enumerate(sorted({e for row in edges for e in row}))}
    slots = np.array([[index[e] for e in row] for row in edges])
    links = np.asarray(log["neighbors"])
    native = journal.versions.audit(log, tape, book)
    tag = b"shuttle-fringe-v1:4096:3,2:5"
    prev = [sha256(root.tobytes() + tag).digest() for root in native[0]]
    for t, row in enumerate(native[1:]):
        misses = reports["misses"][t, slots]
        dark = reports["dark"][t, faces]
        prev = [
            sha256(
                prev[h]
                + b"".join(prev[j] for j in links[h])
                + row[h].tobytes()
                + misses[h].tobytes()
                + dark[h].tobytes()
            ).digest()
            for h in range(n)
        ]
        assert b"".join(prev) == reports["roots"][t].tobytes()
    assert sha256(b"".join(prev)).hexdigest() == receipt["extra"]


def check_receivers(info, book, receipt):
    """Recover arrival sets from graph distances and use each owner's own bit."""
    n, T = len(info["faces"]), info["passes"]
    adj = np.zeros((n, n), int)
    adj[np.arange(n)[:, None], info["neighbors"]] = 1
    dist = shortest_path(adj, directed=True, unweighted=True).astype(int)
    common = sha256(book["active_root"].tobytes()).digest()
    assert common.hex() == receipt["native"]
    assert set(receipt["receivers"]) == {str(h) for h in range(n)}
    for h, times in enumerate(dist):
        stop = max(times) + 1
        assert T + stop == book["seal"][h]
        root = book["active_root"][h].tobytes()
        for k in range(1, stop + 1):
            arrivals = np.packbits(times == k, bitorder="little").tobytes()
            sign = book["hand"][T + k - 1, h]
            assert abs(sign) == int(k == stop)
            packet_root = common if k == stop else bytes(32)
            root = sha256(root + arrivals + sign.tobytes() + packet_root).digest()
        assert root == book["local_root"][h].tobytes()
        # This receipt adds a reference to the extra report after the
        # native seal. That report was never part of the native hand.
        bound = sha256(root + bytes.fromhex(receipt["extra"])).hexdigest()
        assert [T + stop, bound] == receipt["receivers"][str(h)]


def test_all_deliveries():
    meta = journal.manifest()
    payload = (journal.ROOT / "receipts.json").read_bytes()
    receipts = json.loads(payload)
    published = json.loads((journal.HERE / "result.json").read_bytes())
    assert published["receipts"] == sha256(payload).hexdigest()
    assert set(meta["cases"]) == set(receipts) and len(receipts) == 32
    for key in receipts:
        info, tape, counts, receipt = journal.receive(meta, key, all_homes=True)
        assert receipt == receipts[key] and "seed" not in info
        log, original, book, reports = sample(key)
        for k, arr in tape.items():
            np.testing.assert_array_equal(arr, original[k])
        for k in ("misses", "dark"):
            np.testing.assert_array_equal(counts[k], reports[k])
        check_journal(log, tape, book, reports, receipt)
        check_receivers(info, book, receipt)


@pytest.fixture(scope="module")
def inbox():
    key = "shuttle/L1-840003/a"
    log, tape, book, reports = sample(key)
    local = list(journal.packets(log, tape, book, reports))
    actual, _ = journal.delivery.receive(log, local, 37)
    # Reorder the delivered references. Their origin ids fix the addresses.
    info, _, counts, native, extra = journal.decode(actual[::-1])
    assert len(actual) == 80
    saved = json.loads((journal.ROOT / "receipts.json").read_bytes())[key]
    assert native == saved["native"] and extra == saved["extra"]
    for pkt in actual:
        assert len(pkt["hand"]) == info["passes"]
        assert not {"seed", "seal", "local_root"}.intersection(pkt)
    for k in counts:
        np.testing.assert_array_equal(counts[k], reports[k])
    return actual


@pytest.mark.parametrize("kind", ["misses", "dark"])
@pytest.mark.parametrize("every_copy", [False, True])
def test_changed_shared_counts(inbox, kind, every_copy):
    # Copy packets apart, so mutating one cannot alter a second by aliasing.
    packets = deepcopy(inbox)
    first = packets[0]
    copies = []
    for p in packets:
        if kind == "misses":
            if p is first:
                copies.append((p, 0))
            elif p["home"] == first["neighbors"][0]:
                copies.append((p, p["neighbors"].index(first["home"])))
        elif first["face"][0] in p["face"]:
            copies.append((p, p["face"].index(first["face"][0])))
    assert len(copies) == 2 if kind == "misses" else len(copies) in (5, 6)
    for p, i in copies if every_copy else copies[:1]:
        index = (-1, i, 1) if kind == "misses" else (-1, i)
        p[kind][index] = (int(p[kind][index]) + 1) % 4097
    problem = "uncommitted count" if every_copy else "shared counts disagree"
    with pytest.raises(ValueError, match=problem):
        journal.decode(packets)


def test_bad_columns_and_missing_origins(inbox):
    for v in (inbox[:-1], [inbox[0], *inbox[:-1]]):
        with pytest.raises(ValueError, match="incomplete delivery"):
            journal.decode(v)
    first = inbox[0]
    invalid = first["dark"].copy()
    invalid[0, 0] = 4097
    for col in (invalid, first["dark"][:-1], first["dark"].astype(float)):
        with pytest.raises(ValueError, match="invalid count"):
            journal.decode([dict(first, dark=col), *inbox[1:]])
    roots = first["probe_roots"].copy()
    roots[0, 0] ^= 1
    with pytest.raises(ValueError, match="uncommitted count"):
        journal.decode([dict(first, probe_roots=roots), *inbox[1:]])


@pytest.mark.parametrize(
    ("change", "reason"),
    [
        ("origin", "missing origin"),
        ("arrival", "does not match packets"),
        ("seal", "wrong seal or header"),
    ],
)
def test_interior_receipt(monkeypatch, change, reason):
    """The two endpoint receivers still receive the original reports."""
    receive = journal.delivery.receive

    def altered(log, local, h):
        data, routes = receive(log, local, h)
        if h == 37:
            if change == "origin":
                data.pop()
            elif change == "arrival":
                routes[1][1] += 1
            else:
                routes[-1][1] -= 1
        return data, routes

    monkeypatch.setattr(journal.delivery, "receive", altered)
    with pytest.raises(ValueError, match=reason):
        journal.receive(journal.manifest(), "shuttle/L1-840003/a", all_homes=True)


def test_probe_chain_format(inbox):
    # The same extra row or converted bytes on every packet should
    # never turn into a valid prefix by ignoring the extra material.
    for change in (
        lambda x: np.vstack([x, x[-1]]),
        lambda x: x.astype(int),
        lambda x: None,
    ):
        altered = [dict(p, probe_roots=change(p["probe_roots"])) for p in inbox]
        with pytest.raises(ValueError, match="invalid probe roots"):
            journal.decode(altered)


def test_detector_archive_shape(monkeypatch):
    # Inject malformed arrays at deserialization in memory. Keep the
    # original files and the independent file digest check untouched.
    from contextlib import nullcontext

    key = "shuttle/L1-840003/a"
    counts = sample(key)[-1]
    target = journal.ROOT / key / "counts.npz"
    load = np.load
    meta = journal.manifest()
    for malformed in (
        dict(counts, additional=counts["dark"]),
        dict(counts, misses=counts["misses"][:, :-1]),
        dict(counts, roots=counts["roots"].astype(float)),
        {k: v for k, v in counts.items() if k != "dark"},
    ):

        def deserialize(path, value=malformed):
            return nullcontext(value) if path == target else load(path)

        monkeypatch.setattr(journal.np, "load", deserialize)
        with pytest.raises(ValueError, match="invalid detector archive"):
            journal.receive(meta, key)
