"""Independent finite contact-graph and weighted astronomical reductions."""

import gzip
from hashlib import sha256
import json
import math
import struct

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


def digest(data):
    return sha256(data).hexdigest()


def components(n, left, right):
    graph = coo_matrix(
        (np.ones(len(left), dtype=np.uint8), (left, right)), shape=(n, n)
    ).tocsr()
    _, ids = connected_components(graph, directed=False)
    sizes = np.bincount(ids)
    return int(max(sizes)), float(np.dot(sizes, sizes) / n)


def project_contacts(raw):
    boards = {}
    offset = 0
    fmt = np.dtype([("a", "<u4"), ("b", "<u4"), ("tag", "u1")])
    while offset < len(raw):
        n, count = struct.unpack_from("<II", raw, offset)
        offset += 8
        edges = np.frombuffer(raw, dtype=fmt, offset=offset, count=count)
        offset += edges.nbytes
        left, right = edges["a"], edges["b"]
        assert (np.bincount(np.r_[left, right], minlength=n) == 3).all()
        assert (
            len(
                np.unique(
                    np.minimum(left, right).astype(np.uint64) * n
                    + np.maximum(left, right)
                )
            )
            == count
        )
        allowed = np.isin(edges["tag"], [0, 3])
        full, _ = components(n, left, right)
        m, mean = components(n, left[allowed], right[allowed])
        assert full == n
        boards[n] = dict(
            contacts=count,
            equal=int(allowed.sum()),
            largest=m,
            uniform_receiver_mean=mean,
            all_open_largest=full,
        )
    assert offset == len(raw)
    return boards


def physical_contacts(usb):
    # Refine the oriented three sides. A corner j touches the central child in
    # slot 1; its other two sides cross the corresponding parent side.
    meta = json.loads((usb / "manifest.json").read_bytes())["files"]
    cfg = json.loads((usb / "protocol.json").read_bytes())
    adj = np.array(cfg["root_neighbor"])
    back = np.array(cfg["root_reciprocal_slot"])
    chunks = []
    receipts = {}
    for level in range(7):
        n = len(adj)
        if level in (0, 1, 2, 6):
            arrays = {}
            for part, cols in (
                ("gates", 3),
                ("internal", 9),
                ("external", 3),
                ("external2", 3),
            ):
                f = f"L{level}.{part}"
                raw = (usb / f).read_bytes()
                receipts[f] = digest(raw)
                assert receipts[f] == meta[f]["sha256"]
                arrays[part] = np.frombuffer(raw, dtype=np.uint8).reshape(n, cols)
            own = arrays["gates"] & 15
            other = arrays["gates"] >> 4
            assert np.all(np.diff(np.sort(own, axis=1).astype(int), axis=1) > 0)
            assert np.array_equal(other, own[adj, back])
            for part in ("external", "external2"):
                words = arrays[part] & 15
                assert np.array_equal(words, words[adj, back])
            sector = np.unpackbits(arrays["internal"][:, :2], axis=1, bitorder="little")
            own_sector = np.take_along_axis(sector, own, axis=1)
            all_faces, slots = np.nonzero(np.arange(n)[:, None] < adj)
            peers = adj[all_faces, slots]
            ids = np.random.default_rng(8736101).permutation(n)
            records = bytearray(struct.pack("<II", n, len(peers)))
            for a, b, t in zip(
                ids[all_faces],
                ids[peers],
                own_sector[all_faces, slots]
                + 2 * own_sector[peers, back[all_faces, slots]],
            ):
                records.extend(struct.pack("<IIB", a, b, t))
            chunks.append(records)
        if level < 6:
            new = np.empty((4 * n, 3), dtype=int)
            rev = np.empty_like(new)
            for corner in range(3):
                ids = 4 * np.arange(n) + corner
                mid = 4 * np.arange(n) + 3
                j = (corner + 2) % 3
                new[ids, 1], rev[ids, 1] = mid, j
                new[mid, j], rev[mid, j] = ids, 1
                for slot, parent_side, peer_slot, advance in (
                    (0, corner, 2, 1),
                    (2, j, 0, 0),
                ):
                    new[ids, slot] = (
                        4 * adj[:, parent_side] + (back[:, parent_side] + advance) % 3
                    )
                    rev[ids, slot] = peer_slot
            adj, back = new, rev
            assert np.all(adj[adj, back] == np.arange(len(adj))[:, None])
    return b"".join(chunks), receipts


def population_measure(projected, depth=202):
    weight = projected[:, 1]
    h = projected[:, 2] * 1e3 / 3.0856775814913673e22
    vacuum = projected[:, 3]
    values = 3 * vacuum * ((1.616255e-35 * 1e61) * h / 299792458) ** 2
    expected = 3 * math.pi * 1e122 / (5 * 1.6309682414 * 4**depth)
    ave = np.average(values, weights=weight)
    sd = np.sqrt(np.average((values - ave) ** 2, weights=weight))
    order = np.argsort(values)
    cdf = weight[order].cumsum()
    ci = values[
        order[np.searchsorted(cdf, [0.025 * cdf[-1], 0.975 * cdf[-1]])]
    ].tolist()
    return dict(
        n=len(values),
        weight=int(weight.sum()),
        mean=ave,
        sd=sd,
        ci=ci,
        offset=(expected - ave) / sd,
        tail_weight=int(weight[values <= expected].sum()),
        screen=expected,
        H0=np.average(projected[:, 2], weights=weight),
    )


def sky(path, cache):
    files = {
        "base": path.parent / "bao-cmb-columns.txt.gz",
        "base_omegak": path / "curvature.txt.gz",
    }
    used = {}
    for branch, p in files.items():
        arr = np.loadtxt(p)
        if cache:
            src = json.loads((path / "desi-source.json").read_bytes())
            manifest = next(cache.glob("*.sha256sum"))
            assert digest(manifest.read_bytes()) == src["manifest_sha256"]
            authoritative = {
                line.split()[1].lstrip("*"): line.split()[0]
                for line in manifest.read_text().splitlines()
            }
            for i in (1, 2, 3, 4):
                chain = cache / f"{branch}.{i}.txt"
                key = next(
                    k
                    for k in src["members"]
                    if f"cobaya/{branch}/" in k and k.endswith(f".{i}.txt")
                )
                assert (
                    digest(chain.read_bytes())
                    == src["members"][key]
                    == authoritative[key]
                )
                with chain.open() as f:
                    columns = f.readline().lstrip("#").split()
                wanted = ["weight", "H0", "omegal"] + (
                    ["omk"] if branch == "base_omegak" else []
                )
                actual = np.loadtxt(chain, usecols=[columns.index(k) for k in wanted])
                assert np.array_equal(arr[arr[:, 0] == i, 1:], actual)
        used[branch] = population_measure(arr)
        discard = np.vstack(
            [grp[len(grp) // 4 :] for grp in (arr[arr[:, 0] == i] for i in range(1, 5))]
        )
        used[branch]["drop_first_quarter_offset"] = population_measure(discard)[
            "offset"
        ]
        if branch == "base_omegak":
            mean = np.average(arr[:, 4], weights=arr[:, 1])
            dev = math.sqrt(np.average((arr[:, 4] - mean) ** 2, weights=arr[:, 1]))
            used[branch]["omega_k_mean_sd"] = [mean, dev]
    return used


def assess(path, usb=None, cache=None):
    raw = gzip.decompress((path / "contacts.bin.gz").read_bytes())
    hashes = {}
    if usb:
        readback, hashes = physical_contacts(usb)
        assert readback == raw
    boards = project_contacts(raw)
    astro = sky(path, cache)
    n = 20 * 4**202
    r = 2 * (math.isqrt(n) + 1)
    # Expected early vertices / n, then root survival for the remainder.
    upper = (1 + 1.5 * (r - 1)) / n + 6 / (r + 3)
    needed = (
        1.6309682414
        / (4 * math.log(2))
        * astro["base"]["screen"]
        / astro["base"]["ci"][1]
    )
    # Each side can remain independently fair at a single edge even when the
    # same global fair XOR bit blinds or opens every edge of the whole board.
    same_edge_pairs = [(u, u ^ g) for u in (0, 1) for g in (0, 1)]
    demonstrator = dict(one_edge_pairs=same_edge_pairs, all_open_probability=0.5)
    published = json.loads((path / "comparator.json").read_bytes())
    controls = {
        k: (v[1]["minus"] - v[0]["minus"]) / published["trials_per_arm"]
        for k, v in published["arms"].items()
    }
    return dict(
        boards=boards,
        contacts_sha256=digest(raw),
        input_usb_sha256=hashes,
        posterior=astro,
        independently_fair=dict(
            mean_fraction_bound=upper,
            min_fraction=needed,
            any_receiver_bound=upper / needed**2,
        ),
        correlated_herald_counterexample=demonstrator,
        changed_comparator_contrasts=controls,
        finite_past_illustrated_density=(
            astro["base"]["mean"] - astro["base"]["screen"]
        )
        / astro["base"]["mean"],
    )
