"""Read-only OW-04 replay. Only the supplied Level 1 archive and counts are used."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import betaincinv
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

DATA = Path(__file__).resolve().parent / "data"
CATALOGUE = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
ARCHIVE = "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e"
RECORD = "96455cc52871de12178d466783a4d9542bc4d0a9dc0df5a4821fdbea15f86289"
HELD = (0, 13, 150, 151, 256, 1024)
H, KAPPA = 1 / 3, 18
SHOTS, SEED = 2**28, 2026121204
TAIL, WEIGHT = 0.01 / (67 * 6 * 7 * 2), 8 * np.exp(-0.5) - 2


def require(ok, what):
    if not ok:
        raise ValueError(what)


def same(a, b, label, limit=2e-9):
    require(np.allclose(a, b, rtol=0, atol=limit), label)


def inputs():
    cat = (DATA / "manifest.json").read_bytes()
    raw = (DATA / "readings.json").read_bytes()
    require(sha256(raw).hexdigest() == RECORD, "unrecognized readings")
    require(sha256(cat).hexdigest() == CATALOGUE, "unrecognized run list")
    records, manifest = json.loads(raw), json.loads(cat)
    require(
        manifest["release"] == "20261203-electric-seams-v1"
        and records["catalogue"] == CATALOGUE,
        "release",
    )
    (run,) = [
        r for r in manifest["runs"] if r["level"] == 1 and r["seed"] == 2026120113
    ]
    path = DATA / run["archive"]
    require(
        sha256(path.read_bytes()).hexdigest() == run["archive_sha256"] == ARCHIVE,
        "sphere",
    )
    require(
        records["seed"] == SEED
        and records["launches_per_bank"] == SHOTS
        and records["one_sided_tail"] == TAIL,
        "sampling",
    )
    return path, records["level1"]


def components(n, i, j):
    graph = coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n))
    return connected_components(graph, directed=False)


def chart(path):
    # Directed ports. Turn at the next owner and also join the two faces at each missing seam.
    with np.load(path, allow_pickle=False) as z:
        peer = z["neighbors"].astype(int).ravel()
        back = z["reverse"].astype(int).ravel()
        live = ((z["primary_rows"][:, 4:7] >> 4) != 3).ravel()
    i = np.arange(len(peer))
    owner = i // 3
    reverse = 3 * peer + back
    require(
        np.array_equal(reverse[reverse], i) and np.array_equal(live[reverse], live),
        "reciprocity",
    )
    require(
        len(i) == 240 and components(80, owner[live], peer[live])[0] == 1,
        "complete chart",
    )
    turn = 3 * peer + (back + 1) % 3
    n, f = components(len(i), np.r_[i, i[~live]], np.r_[turn, reverse[~live]])
    area = np.bincount(f) / 6
    side = i[live & (owner < peer)]
    edges = list(zip(owner[side].tolist(), peer[side].tolist()))
    left, right = f[side], f[reverse[side]]
    C = np.eye(n)[left] - np.eye(n)[right]
    require(C.shape == (105, 27) and len(set(edges)) == 105, "seams")
    return C, area, edges, left, right


def rims(C, edges, left, right):
    for face, col in enumerate(C.T):
        ids = np.flatnonzero(col)
        if len(ids) != 6 or np.count_nonzero((left == face) | (right == face)) != 6:
            continue
        follow = dict(edges[i][:: int(col[i])] for i in ids)
        if len(follow) != 6 or set(follow.values()) != set(follow):
            continue
        for first in sorted(follow):
            path = [first]
            for _ in range(5):
                path.append(follow[path[-1]])
            require(len(set(path)) == 6 and follow[path[-1]] == first, "cycle")
            yield face, path


def norm2(x):
    return np.vdot(x, x).real


def check_counts(record, rng, herald, ports, probs):
    """Replay sampled counts. Compute limits again using inverse incomplete beta."""

    def lower(k, n):
        return betaincinv(k, n + 1 - k, TAIL) if k else 0.0

    def upper(k, n):
        return 1 - lower(n - k, n)

    n = rng.binomial(SHOTS, herald)
    split = record["split"]
    require(
        n == record["heralds"] == sum(split) > 0
        and rng.multinomial(n, ports).tolist() == split,
        "splitter counts",
    )
    one = max(0, 1 - upper(split[0], n) - 2 * upper(split[3], n))
    same(one, record["one_min"], "total lower bound", 1e-10)
    bounds = []
    for (hits, lo, hi, total), p in zip(record["quadratures"], probs, strict=True):
        require(
            total == rng.binomial(SHOTS, herald) > 0
            and hits == rng.binomial(total, (1 + p / WEIGHT) / 2),
            "quadrature counts",
        )
        low = max(0, WEIGHT * (2 * lower(hits, total) - 1))
        high = min(1, WEIGHT * (2 * upper(hits, total) - 1))
        same([low, high], [lo, hi], "sign limits", 1e-10)
        bounds.append((low, high))
    joint = max(0, one + bounds[0][0] - 1)
    same(joint, record["joint_min"], "joint lower bound", 1.1e-10)
    return one, joint


def launch(C, area, edges, route, spectators):
    """Move +1 on two copies, leaving compensators untouched. No mode coordinates here."""
    e, flux = np.zeros((len(edges), 2)), np.zeros((len(area), 2))
    paths = (route, route[:1] + route[:0:-1])
    words = np.zeros((80, 2), dtype=int)
    words[route[0]] = 1
    words[spectators] = np.array([1, 1, -3])[:, None]
    before = words.copy()
    require(not np.any(words.sum(axis=0)), "neutral source")
    for step in range(70):
        if step % 7 == 6:
            j = step // 7
            for col, walk in enumerate(paths):
                pos = j if j < 6 else 10 - j
                a, b = walk[pos], walk[(pos + 1) % 6]
                delta = words[b, col] - words[a, col]
                words[a, col], words[b, col] = words[b, col], words[a, col]
                e[edges.index(tuple(sorted((a, b)))), col] += delta if a < b else -delta
        flux -= H * (C.T @ e)
        e += H * (C @ (flux / area[:, None]))
    require(np.array_equal(words, before), "source did not return")
    return e, flux


def verify(path, records):
    C, area, edges, left, right = chart(path)
    B = C / np.sqrt(area)
    eig, V = np.linalg.eigh(B.T @ B)
    require(
        abs(eig[0]) < 1e-10 and eig[1] > 1e-6 and eig[-1] <= 9 + 1e-10, "mode stability"
    )
    k, V = eig[1:], V[:, 1:]
    U = B @ V
    nu = np.sqrt(k * (1 - H * H * k / 4))
    phase = 1 - H * H * k / 2 - 1j * H * nu
    same(abs(phase), 1, "unit rotation", 1e-13)
    readout = U / np.sqrt(nu)
    length = np.linalg.norm(readout, axis=1, keepdims=True)
    readout = readout / np.where(length > 0, length, 1)

    def mode(e, p):
        return (
            (nu - 0.5j * H * k) * (U.T @ e / k) + 1j * (V.T @ (p / np.sqrt(area)))
        ) / np.sqrt(2 * KAPPA * nu)

    rng = np.random.default_rng(SEED)
    intervals = []
    require(len(records) == 66, "whole launch family")
    for (j, route), row in zip(rims(C, edges, left, right), records, strict=True):
        extra = sorted(set(range(80)) - set(route))[:3]
        require(
            (j, route[0], route, extra)
            == (row["face"], row["station"], row["rim_owners"], row["spectators"]),
            "eligible launch",
        )
        E, P = launch(C, area, edges, route, extra)
        a, b = (mode(e, p) for e, p in zip(E.T, P.T))
        s = norm2(a - b) / 4
        r = np.exp(-2 * s)
        Z = 2 * (1 - r)
        inner = np.vdot(a, b)
        align = np.exp(-1j * inner.imag)
        w = (np.exp(-norm2(a) / 2) * a - align * np.exp(-norm2(b) / 2) * b) / np.sqrt(Z)
        same(
            [s, Z / 4, norm2(w), norm2((a + b) / 2)],
            [row["s"], row["herald"], row["one"], row["common_route_norm_squared"]],
            "raw launch",
        )
        require(
            norm2(w) > 0.9942 and 0.0244 < Z / 4 < 0.0436, "one-quantum preparation"
        )
        g = H * k / (2 * nu)
        mu = 1 + 1j * g

        def shear(x):
            return x / mu * np.exp(-0.5 * (norm2(x) + np.sum(1j * g / mu * x**2)))

        miss = norm2(shear(a) - align * shear(b)) * np.prod(1 / abs(mu)) / Z
        same(miss, row["omitted_return"], "changed first step")
        require(miss < 0.084, "changed law fails to discriminate")

        def ports(tag, efficiency=1.0):
            def silent(z):
                total = np.exp(-z * norm2(a)) + np.exp(-z * norm2(b))
                cross = 2 * r * np.exp(-z * inner).real
                if tag == "marked":
                    return total / 2
                if tag == "even":
                    return (total + cross) / (2 * (1 + r))
                if tag == "dark":
                    return 1.0
                if tag == "matched":
                    mean = (norm2(a) + norm2(b) - 2 * r * inner.real) / Z
                    return np.exp(-z * mean)
                return (total - cross) / Z

            d, side = silent(efficiency), silent(efficiency / 2)
            return np.array([d, side - d, side - d, 1 - 2 * side + d])

        odd = ports("odd")
        same(1 - odd[0] - 2 * odd[-1], row["split_min"], "splitter")
        for tag in ("marked", "even", "matched", "dark"):
            same(ports(tag), row["splitter_controls"][tag], tag)
        same(ports("odd", 0.5), row["half_loss"], "loss")
        require(
            ports("marked")[0] > 0.90
            and ports("matched")[-1] > 0.14
            and ports("odd", 0.5)[0] > 0.45,
            "unresolved controls",
        )
        near = edges.index(tuple(sorted(route[:2])))
        away = next(
            i
            for i, pair in enumerate(edges)
            if set(pair).isdisjoint(route) and np.any(C[i])
        )
        require(
            [list(edges[i]) for i in [near, away]] == row["meters"], "terminal seams"
        )
        f = (a - b) / (2 * np.sqrt(s))
        e, p = (E[:, 0] - E[:, 1]) / 2, (P[:, 0] - P[:, 1]) / 2
        require({int(t) for t in row["banks"]} == set(HELD), "waits")
        for t in range(max(HELD) + 1):
            if t <= 151 or t in HELD:
                same(mode(e, p), np.sqrt(s) * f * phase**t, "real propagation")
            if t in HELD:
                bank = row["banks"][str(t)]
                template = mode(e, p) / np.linalg.norm(mode(e, p))
                u, v = a * phase**t, b * phase**t
                exact = abs(np.vdot(template, w * phase**t)) ** 2
                same(exact, bank["exact_template"], "packet")
                require(exact > 0.9942, "lost packet identity")
                same(
                    2 * e[[near, away]],
                    bank["signed_arm_difference"],
                    "signed differences",
                )
                probs = []

                # Exact Laguerre integral for one in the selected mode, with any other occupancy.
                def count(z):
                    return (z * np.exp(-z)).real

                for meter in (
                    template,
                    f,
                    f * phase ** (-t),
                    readout[near],
                    readout[away],
                ):
                    x, y = np.vdot(meter, u), np.vdot(meter, v)
                    probs.append(
                        (
                            count(abs(x) ** 2)
                            + count(abs(y) ** 2)
                            - 2 * r * count(x.conjugate() * y)
                        )
                        / Z
                    )
                intervals.append(check_counts(bank, rng, Z / 4, odd, probs))
                if t == 150:
                    require(
                        max(b[2] for b in bank["quadratures"][1:3]) < 0.34,
                        "wrong direction unresolved",
                    )
            p -= H * (C.T @ e)
            e += H * (C @ (p / area))
    one, joint = np.min(intervals, axis=0)
    require(one > 0.9938 and joint > 0.9863, "simultaneous occupancy")
    print("80 owners, 105 seams, 27 faces, 26 modes, 66 launches")
    print(
        f"{len(intervals)} source–wait pairs, {6 * len(intervals)} detector banks verified"
    )
    print(
        "count-zero splitter heralds:",
        sum(r["banks"]["0"]["heralds"] for r in records),
        "of",
        SHOTS * len(records),
    )
    print(f"99% simultaneous lower bounds   total {one:.9f}   joint {joint:.9f}")
    for key in ("herald", "one", "omitted_return"):
        values = [row[key] for row in records]
        print(f"{key:15s} {min(values):.9f} .. {max(values):.9f}")


if __name__ == "__main__":
    verify(*inputs())
