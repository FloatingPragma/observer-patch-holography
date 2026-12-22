"""Independent cycle, finite label-channel, acquisition-clock and weighted sky tests."""

from fractions import Fraction
import gzip
from hashlib import sha256
import json
import math
import struct

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree
from scipy.stats import binom
from scipy.special import xlogy


def info_norm(a, b):
    p = np.array(a, dtype=float)
    q = np.array(b, dtype=float)
    p /= p.sum()
    q /= q.sum()
    m = (p + q) / 2
    ok = m > 0
    return float(
        0.5 * (xlogy(p[ok], p[ok] / m[ok]) + xlogy(q[ok], q[ok] / m[ok])).sum()
    )


def archived_signs(root, usb):
    data = gzip.decompress((root / "gate-records.bin.gz").read_bytes())
    start = 0
    training = []
    witness = {}
    if usb:
        cfg = json.loads((usb / "protocol.json").read_bytes())
        adj = np.array(cfg["root_neighbor"])
        back = np.array(cfg["root_reciprocal_slot"])
        source = json.loads((root / "measurements.json").read_bytes())["inputs"]
    for level in range(7):
        if level in (0, 1, 2, 6):
            n, m = struct.unpack_from("<II", data, start)
            table = np.frombuffer(
                data,
                dtype=[("a", "<u4"), ("b", "<u4"), ("tag", "u1"), ("sign", "u1")],
                count=m,
                offset=start + 8,
            )
            start += 8 + 10 * m
            if usb:
                fields = {}
                for part, width in [
                    ("internal", 9),
                    ("gates", 3),
                    ("external", 3),
                    ("external2", 3),
                ]:
                    name = f"L{level}.{part}"
                    b = (usb / name).read_bytes()
                    assert sha256(b).hexdigest() == source[name]
                    fields[part] = np.frombuffer(b, np.uint8).reshape(n, width)
                ports = fields["gates"] % 16
                tag = np.take_along_axis(
                    np.unpackbits(fields["internal"][:, :2], axis=1, bitorder="little"),
                    ports,
                    axis=1,
                )
                sign = fields["external"] % 16 + 16 * (fields["external2"] % 16)
                assert np.array_equal(sign[adj, back], sign)
                i, j = np.where(np.arange(n)[:, None] < adj)
                peer = adj[i, j]
                ids = np.random.default_rng(8736101).permutation(n)
                assert all(
                    np.array_equal(table[name], vals)
                    for name, vals in [
                        ("a", ids[i]),
                        ("b", ids[peer]),
                        ("sign", sign[i, j]),
                        ("tag", tag[i, j] + 2 * tag[peer, back[i, j]]),
                    ]
                )
            lbl = (table["tag"] & 1) ^ (table["tag"] >> 1)
            neg = np.bitwise_count(table["sign"])
            if level < 6:
                training.append(np.bincount(9 * lbl + neg, minlength=18).reshape(2, 9))
            else:
                counts = np.sum(training, axis=0) + 0.5
                call = np.argmax(counts / counts.sum(1, keepdims=True), axis=0)
                acc = {}
                for name, truth, read in [
                    ("actual", lbl, neg),
                    ("neighbor_tags", np.roll(lbl, -1), neg),
                    ("copied", lbl, 8 * (table["sign"] & 1)),
                ]:
                    c = np.bincount(2 * truth + call[read], minlength=4).reshape(2, 2)
                    acc[name] = float(np.diag(c / c.sum(1, keepdims=True)).mean())
                first = np.array(
                    [
                        (int(v) & -int(v)).bit_length() - 1 if v else 8
                        for v in table["sign"]
                    ]
                )
                h = np.bincount(9 * lbl + first, minlength=18).reshape(2, 9)
                waiting_formation = info_norm(*h)
            # Kruskal's ordered tree by lexicographic edge rank, then compute all
            # fundamental syndromes with one tree traversal and edgewise XOR.
            left = np.minimum(table["a"], table["b"])
            right = np.maximum(table["a"], table["b"])
            rank = np.empty(m, dtype=np.int64)
            rank[np.lexsort((right, left))] = np.arange(1, m + 1)
            graph = coo_matrix((rank, (left, right)), shape=(n, n)).tocsr()
            tree = minimum_spanning_tree(graph).tocoo()
            edge_idx = np.empty(m + 1, dtype=int)
            edge_idx[rank] = np.arange(m)
            neigh = [[] for _ in range(n)]
            for i, j, k in zip(tree.row, tree.col, tree.data):
                v = int(lbl[edge_idx[int(k)]])
                neigh[i].append((j, v))
                neigh[j].append((i, v))
            tags = np.full(n, -1, dtype=np.int8)
            tags[0] = 0
            pending = [0]
            while pending:
                u = pending.pop()
                for v, z in neigh[u]:
                    if tags[v] < 0:
                        tags[v] = tags[u] ^ z
                        pending.append(v)
            mismatch = tags[left] ^ tags[right] ^ lbl
            assert (tags >= 0).all()
            witness[n] = [m - n + 1, int(mismatch.sum())]
            if level == 6:
                loop = [2211, 38928, 1688, 52849, 2098, 64202, 2211]
                changes = [
                    int(
                        lbl[np.flatnonzero((left == min(a, b)) & (right == max(a, b)))][
                            0
                        ]
                    )
                    for a, b in zip(loop, loop[1:])
                ]
                assert sum(changes) == 5
        if usb and level < 6:
            m0 = len(adj)
            new = np.zeros((m0 * 4, 3), int)
            rev = np.zeros_like(new)
            for corner in range(3):
                ids = 4 * np.arange(m0) + corner
                mid = 4 * np.arange(m0) + 3
                prev = (corner + 2) % 3
                new[ids, 1] = mid
                rev[ids, 1] = prev
                new[mid, prev] = ids
                rev[mid, prev] = 1
                for slot, j, k, extra in [(0, corner, 2, 1), (2, prev, 0, 0)]:
                    new[ids, slot] = 4 * adj[:, j] + (back[:, j] + extra) % 3
                    rev[ids, slot] = k
            adj, back = new, rev
    assert start == len(data)
    return dict(
        accuracy=acc,
        cycle_basis_and_odd=witness,
        actual_witness_changes=changes,
        held_waiting_info=waiting_formation,
    )


def parity_errors(k):
    # Separate rational sums. The matching-label law has probabilities C(k,j)*2^(k-j)/3^k.
    t = (4**k // 3**k).bit_length() - 1
    coeff = 1
    mass_a = 0
    mass_b = 0
    for j in range(k + 1):
        if j <= t:
            mass_b += coeff
        else:
            mass_a += coeff << (k - j)
        coeff = coeff * (k - j) // (j + 1)
    return (Fraction(mass_a, 3**k) + Fraction(mass_b, 2**k)) / 2


def screen_channels(root):
    per = {}
    for k in [1, 8, 23, 24, 64, 128]:
        j = np.arange(k + 1)
        p = binom.pmf(j, k, 1 / 3)
        q = binom.pmf(j, k, 0.5)
        per[k] = dict(
            nats_per_triangle=1.5 * info_norm(p, q),
            optimal_single_error=float(np.minimum(p, q).sum() / 2),
        )
    totals = {}
    n = 30 * 4**202
    for k in (19572, 19573):
        e = parity_errors(k)
        # Compare exact rational fourth/fifth Bonferroni polynomials on expected errors.
        terms = [math.comb(n, j) * (-e) ** j for j in range(6)]
        lower = sum(terms)
        upper = sum(terms[:5])
        target = Fraction(99, 100)
        assert upper < target if k == 19572 else lower > target
        totals[k] = [float(e), float(lower), float(upper)]
    ret = readjson(root / "waiting.json")
    h = np.arange(128)
    distrib = [np.r_[p * (1 - p) ** h, (1 - p) ** 128] for p in (1 / 3, 0.5)]
    clock = 1.5 * info_norm(*distrib)
    fresh_censored = copy_censored = 0
    for lab in ret["banks"].values():
        fresh_censored += sum(row[-1] for row in lab["fresh"])
        copy_censored += sum(row[-1] for row in lab["copied"])
    # Swapping fixed-sector labels at one address can flip neighboring loop
    # relations with a consistent endpoint log but no single cell tag.
    # Sharing a single underlying global bit for all gates breaks the product
    # condition required for all-parity success to be (1-e)^m.
    return dict(
        iid_channel_by_K=per,
        exact_independent_screen_success=totals,
        stopping_clock_nats_per_triangle=clock,
        missing_tail_bound=0.75 * ((2 / 3) ** 128 + (0.5) ** 128) * math.log(2),
        fresh_and_copied_censored=[fresh_censored, copy_censored],
        shared_bit_whole_vector_error_upper_using_one_gateway=per[1][
            "optimal_single_error"
        ],
    )


def readjson(p):
    return json.loads(p.read_bytes())


def astro(root, cache):
    cfg = readjson(root / "sky-source.json")
    target = 3 * math.pi * 1e122 / (5 * 1.6309682414 * 4**202)
    mpc = 3.0856775814913673e22
    lp = 1.616255e-35
    c = 299792458
    Htarget = c * mpc / 1000 / (lp * 1e61) * math.sqrt(target / 3)
    models = {}
    for model in ("base", "base_mnu", "base_mnu059"):
        a = np.loadtxt(root / f"{model}.txt.gz")
        text = (
            (root / f"{model}.yaml")
            .read_text()
            .split("\n  mnu:\n")[1]
            .split("\n  nnu:")[0]
        )
        assert (
            "value: 0.06" in text
            if model == "base"
            else (
                "max: 5.0" in text
                and (
                    "min: 0.0\n" in text
                    if model == "base_mnu"
                    else "min: 0.059\n" in text
                )
            )
        )
        if cache:
            checks = readjson(root / "sky-source.json")["members"]
            manifest = next(cache.glob("*.sha256sum")).read_bytes()
            assert sha256(manifest).hexdigest() == cfg["manifest_sha256"]
            official = {
                t[1].lstrip("*"): t[0]
                for line in manifest.splitlines()
                for t in [line.decode().split()]
            }
            for item, expected in checks.items():
                if not item.startswith(f"cobaya/{model}/"):
                    continue
                chain = item.rsplit("/", 1)[-1]
                local = cache / (
                    f"{model}.yaml"
                    if chain.endswith("yaml")
                    else model + chain.removeprefix("chain")
                )
                raw = local.read_bytes()
                assert sha256(raw).hexdigest() == expected == official[item]
                if chain.endswith("yaml"):
                    assert raw == (root / f"{model}.yaml").read_bytes()
                    continue
                idx = int(chain.split(".")[1])
                header = raw.split(b"\n", 1)[0].decode().lstrip("#").split()
                fields = ["weight", "H0", "omegal", "rdrag"] + (
                    ["mnu"] if model != "base" else []
                )
                vals = np.loadtxt(local, usecols=[header.index(v) for v in fields])
                if model == "base":
                    vals = np.column_stack((vals, np.full(len(vals), 0.06)))
                assert np.array_equal(vals, a[a[:, 0] == idx, 1:])
        rows, weight, h, omega, rd, mass = a.T
        vacuum = 3 * omega * (h * 1000 / mpc * lp * 1e61 / c) ** 2
        need = 3 * math.pi * 1e122 / (20 * 4**202 * vacuum)

        def z(v, w):
            mean = np.average(v, weights=w)
            sd = np.sqrt(np.average((v - mean) ** 2, weights=w))
            return (target - mean) / sd

        ix = np.argsort(need)
        cw = weight[ix].cumsum()
        cut = np.concatenate(
            [
                np.flatnonzero(rows == i)[int((rows == i).sum()) // 4 :]
                for i in range(1, 5)
            ]
        )
        models[model] = dict(
            rows=len(a),
            total_weight=int(weight.sum()),
            tail=int(weight[vacuum <= target].sum()),
            mean_neutrino_mass=np.average(mass, weights=weight),
            offset=z(vacuum, weight),
            post_burn_offset=z(vacuum[cut], weight[cut]),
            price_central95=need[
                ix[np.searchsorted(cw, cw[-1] * np.array([0.025, 0.975]))]
            ].tolist(),
            rd_Mpc=[
                np.average(rd, weights=weight),
                np.average(rd * h * np.sqrt(omega) / Htarget, weights=weight),
            ],
        )
    return dict(H_vacuum_conditional=Htarget, branches=models)
