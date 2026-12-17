"""Bounded OW-04 replay for Reciprocal Seam v5. Python 3.10+, standard library."""

import json
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise, permutations
from pathlib import Path
from struct import pack, unpack, unpack_from

DATA = Path(__file__).resolve().parent / "data"
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
JOIN = "3a599b0734dccb36c7b883f4596f3f28225eeebbaa343ae7e8cdcb4375cf5387"
C, A, F, H, T, X = (1597150000 + k for k in (1118, 1119, 1117, 1114, 1115, 1161))
GUARD = (C, A, F, H)
LOAD = (0, 1, 1, 1, 1, 1, 2)
Q = (0, 1, 1, 1, 0, -3, -3)  # thirds
SEED = 2026120202
TOL = 3e-12


def require(ok, message):
    if not ok:
        raise ValueError(message)


def addressed(domain, i, j):
    return sha256(domain + b"\0" + pack("<4Q", SEED, 0, i, j)).digest()[0]


def stock(load, k):
    if load != 1:
        return 3 * load
    trial = 0
    while (r := addressed(b"reciprocal-seam-electric-stock", k, trial)) == 255:
        trial += 1
    return 1 + r % 5


def sharp(x, y, bit):
    """One contact. Sum over any unused collar bit on sharp copies."""
    if LOAD[x] == LOAD[y]:
        return x, y
    if abs(LOAD[x] - LOAD[y]) == 2:
        return 5 - bit, 4 + bit
    left = (LOAD[x] + LOAD[y]) // 2 + bit
    return (x, y) if left == LOAD[x] else (y, x)


def primary(panel, central, custody):
    require(panel["manifest"] == PIN and panel["join_pin"] == JOIN, "extract source")
    ranks, ballots, visits, links, initial, code = {}, {}, {}, {}, {}, {}
    for key, rec in panel["homes"].items():
        k = int(key)
        row = bytes.fromhex(rec["row24"])
        visits[k] = bytes.fromhex(rec["visits"])
        initial[k] = stock(row[0], k)
        require(initial[k] == visits[k][0], "initial stock")
        code[k], ballots[k] = row[22], int.from_bytes(row[14:22], "little")
        currents = unpack("8b", bytes.fromhex(rec["electric"]))
        for s, j in enumerate(rec["neighbors"]):
            depth = unpack_from("<H", row, 8 + 2 * s)[0]
            require(
                (depth == 0) == (row[4 + s] >> 4 == 3) == (currents[s] == -128),
                "abstention",
            )
            ranks[k, j] = depth
            links[k, j] = (visits[k][2 + s], visits[k][5 + s], currents[s])

    versions = {}
    for name, (_, raw) in panel["first"].items():
        k, c, b, lag, reports = unpack("<IHHBH", bytes.fromhex(raw))
        require(int(name) == k and (reports & 3) == LOAD[initial[k]], "joined load")
        signs = [lag // 3**s % 3 - 1 for s in range(5)]
        versions[name] = [
            c,
            *(c - d for d in signs[:3]),
            b,
            *(b - d for d in signs[3:]),
        ]
    require(versions == custody["first_versions"], "initial deliveries")

    # Only earlier appointments at an incident home can affect a comparison.
    pending, needed = [(k, 65536) for k in GUARD], set()
    while pending:
        k, before = pending.pop()
        for j in panel["homes"][str(k)]["neighbors"]:
            pair = min(k, j), max(k, j)
            depth = ranks[k, j]
            if 0 < depth < before and pair not in needed:
                require(depth == ranks[j, k], "unmatched depth")
                needed.add(pair)
                pending.extend((i, depth) for i in pair)
    require(set(initial) == {i for p in needed for i in p}, "predecessor closure")
    require(
        len(needed) == custody["contacts"] == 23
        and len(initial) == custody["homes"] == 22,
        "panel size",
    )
    order = sorted(
        needed, key=lambda p: sorted(map(ballots.get, p), reverse=True), reverse=True
    )
    for k in initial:
        local = [ranks[p] for p in order if k in p]
        require(local == sorted(set(local)), "incident priority")
    require([j for i, j in order if i == H] == [T, X, F], "arrival order")

    word, currents = initial.copy(), []
    for a, b in order:
        if (a, b) == (H, X):
            early = LOAD[word[H]]
        odd = abs(LOAD[word[a]] - LOAD[word[b]]) == 1
        domain = b"reciprocal-seam-v5-odd" if odd else b"reciprocal-seam-electric"
        u, v = sharp(word[a], word[b], addressed(domain, a, b) & 1)
        flux = Q[u] - Q[word[a]]
        require(
            links[a, b] == (word[a], u, flux) and links[b, a] == (word[b], v, -flux),
            "primary labels or flux",
        )
        if (a, b) in ((H, T), (H, F)):
            currents.append([a, b, flux])
        word[a], word[b] = u, v
    for p in ((H, T), (H, F), (F, A), (C, A)):
        require(
            p in needed
            and (ranks[p], links[p][2]) == (central[p]["depth"], central[p]["flux"]),
            "central contact",
        )
    for k, peers in ((F, {A, H}), (A, {C, F})):
        require(
            {j for (i, j), d in ranks.items() if i == k and d} == peers,
            "extra enrolled contact",
        )
    guard = [word[k] for k in GUARD]
    require(
        guard == [visits[k][1] for k in GUARD] == [6, 2, 1, 6] and links[F, A][2] == 0,
        "sharp guard",
    )
    receipt = {
        "currents": currents,
        "guard_C_A_F_H": guard,
        "early": early,
        "appointment_F_A": [code[F], code[A]],
    }
    require(receipt == custody["shot_zero"] and early == 1, "shot zero")
    return initial, order, receipt


def fresh(initial, order, tag):
    """All equally weighted effective bits, including the unused bit at equal loads."""
    word = dict(initial)
    word[T] = tag
    idx = {k: i for i, k in enumerate(word)}
    # The origin index audits substitutions. It never enters the observer's guard.
    states = {(tuple(word.values()), None, None, idx[T]): 1}
    for a, b in order:
        i, j = idx[a], idx[b]
        nxt = Counter()
        for (w, early, link, origin), weight in states.items():
            if (a, b) == (H, X):
                early = LOAD[w[i]]
            for bit in (0, 1):
                u, v = sharp(w[i], w[j], bit)
                z = list(w)
                z[i], z[j] = u, v
                fa = Q[u] - Q[w[i]] if (a, b) == (F, A) else link
                # A positive single is never consumed by double-vacancy repair.
                pos = origin
                if origin in (i, j) and u != w[i]:
                    pos = j if origin == i else i
                nxt[tuple(z), early, fa, pos] += weight
        states = nxt
    den = 2 ** len(order)
    require(sum(states.values()) == den, "unaccounted attempts")
    out = Counter()
    for (w, early, link, origin), weight in states.items():
        c, a, f, h = (w[idx[k]] for k in GUARD)
        if c == h == 6 and Q[a] == Q[f] == 1:
            require(link == 0, "FA link at release")
            require((origin == idx[F]) == (early == 1), "source of accepted tag")
            out[early, f, a] += weight
    return [[*key, str(Fraction(n, den))] for key, n in sorted(out.items())]


def evolve(order, start, rounds, size=None):
    """One distinct colour on equal-charge stock. Gaussian integers / common denominator."""
    if size is None:
        size = len(order) + 1
    z = [(int(i == start), 0) for i in range(size)]
    den = 1
    for n in range(rounds + 1):
        squares = [x * x + y * y for x, y in z]
        require(sum(squares) == den**2, "one-tag norm")
        yield z, den, [Fraction(t, den**2) for t in squares]
        if n == rounds:
            break
        for i in order:
            x, y = z[i]
            u, v = z[i + 1]
            # Keep the symmetric amplitude, rotate the antisymmetric one by -i.
            z = [(2 * r, 2 * s) for r, s in z]
            z[i] = (x + u + y - v, y + v - x + u)
            z[i + 1] = (x + u - y + v, y + v + x - u)
            den *= 2


def witness(p11, p12, p21, p22):
    return abs(p21 - p12) - p11 - p22


def release(custody, success):
    cols = [list(evolve([0], i, 4)) for i in (0, 1)]
    for i, col in enumerate(cols):
        for n in (2, 4):
            z, den, _ = col[n]
            require(z[i ^ (n == 2)] == (den, 0), "two visits swap, four restore")
    cycle = [row[2][1] for row in cols[0][:4]]
    require(cycle == [0, Fraction(1, 2), 1, Fraction(1, 2)], "FA cycle")
    samples = custody["release"]
    require(
        [n for n, _ in samples] == [*range(9), 37, 1024, 1025, 1026], "terminal stops"
    )
    require(
        all(abs(p - float(cycle[n % 4])) <= TOL for n, p in samples),
        "terminal probabilities",
    )
    witnesses = []
    for n in (1, 3):  # both odd residues; n+1 is one further free visit
        ((x, y), (u, v)), den, prior = cols[0][n]
        final = cols[0][n + 1][2]
        signed = final[1] - final[0]
        require(signed == Fraction(2 * (x * v - y * u), den**2), "coherence sign")
        copied = [sum(prior[i] * cols[i][1][2][j] for i in (0, 1)) for j in (0, 1)]
        # Both arms have zero 11 and 22 rates, so |P21-P12| is the witness.
        require(
            abs(signed) == 1 and copied == [Fraction(1, 2)] * 2, "copied order control"
        )
        require(
            witness(0, *final, 0) == 1 and witness(0, *copied, 0) == 0, "pair witness"
        )
        witnesses.append(str(success * signed))
    return {
        "tag_at_A": list(map(str, cycle)),
        "signed_odd_1_3_all_starts": witnesses,
        "copied_witness": "0",
        "sign_error_strictly_below": str(success / 4),
    }


def routes(central):
    """Directed simple routes in the enrolled component containing observer 0."""
    adj = defaultdict(set)
    for (a, b), rec in central.items():
        if rec["depth"] > 0:
            adj[a].add(b)
            adj[b].add(a)
    reached, pending = set(), [C]
    while pending:
        i = pending.pop()
        if i not in reached:
            reached.add(i)
            pending.extend(adj[i] - reached)
    require(len(reached) == 15, "central component")
    stack = [(i,) for i in reached]
    while stack:
        path = stack.pop()
        for j in adj[path[-1]].difference(path):
            route = (*path, j)
            stack.append(route)
            depths = [central[tuple(sorted(pair))]["depth"] for pair in pairwise(route)]
            yield sorted(range(len(depths)), key=depths.__getitem__)


def endpoint(sequence, start, finish):
    _, (_, _, p) = evolve(sequence, start, 1, size=4)
    return p[finish]


def guides(central, checks):
    census = defaultdict(Counter)
    for order in routes(central):
        n = len(order) + 1
        *_, (_, _, probs) = evolve(order, 0, 12)
        census[str(n)][str(probs[0])] += 1
    require(
        checks["manifest"] == PIN and census == checks["end_return_per_length"],
        "all-length census",
    )
    require(
        census["4"] == {"1": 62} and census["5"] == {"176069/2097152": 82},
        "length control",
    )
    table, floor = [], Fraction(1)
    for order in permutations(range(3)):
        for start in range(4):
            home, gaps = [], []
            for z, den, p in evolve(order, start, 12):
                home.append(str(p[start]))
                gaps.append(1 - sum(t * t for t in p))
            # Unit norm and the exact amplitude imply identity on each basis vector.
            require(z[start] == (den, 0), "12-period identity")
            # After the first incident visit the two occupied branches have
            # weight 1/2 each. Ignore the order record and continue the suffix.
            first = next(i for i, e in enumerate(order) if start in (e, e + 1))
            peer = 2 * order[first] + 1 - start
            tail = (order * 12)[first + 1 :]
            copied = sum(endpoint(tail, i, start) for i in (start, peer)) / 2
            require(copied == Fraction(1, 2), "first split control")
            floor = min(floor, min(max(i, j) for i, j in pairwise(gaps)))
            table.append(["".join(map(str, order)), start, home, list(map(str, gaps))])
    require(table == checks["order_start_homeprob_gap"], "four-home histories")
    require(str(floor) == checks["least_two_stop_gap"] == "1/2", "two-stop bound")
    reset = endpoint((0,) + ((0, 1, 2) * 12)[:-1], 0, 0)
    require(reset < Fraction(999, 1000), "resetting the interrupted order")
    return {
        "first_split_copied_return": str(copied),
        "example_012_reset_return": str(reset),
        "four_routes": 62,
        "order_start_cases": len(table),
        "least_two_stop_gap": str(floor),
        "example_012_start_0_home": table[0][2],
        "five_site_end_return": next(iter(census["5"])),
        "directed_routes": sum(c.total() for c in census.values()),
    }


def replay():
    manifest = (DATA / "manifest.json").read_bytes()
    run = json.loads(manifest)
    require(
        sha256(manifest).hexdigest() == PIN and (run["seed"], run["shot"]) == (SEED, 0),
        "manifest",
    )
    raw = (DATA / "central.json").read_bytes()
    require(
        sha256(raw).hexdigest()
        == run["files"][run["run"] + "/catalogue/central.json"]["sha256"],
        "central digest",
    )
    central = {tuple(r["owners"]): r for r in json.loads(raw)}
    panel, custody, checks = (
        json.loads((DATA / f"{key}.json").read_bytes())
        for key in ("panel", "custody", "returns")
    )
    initial, order, shot = primary(panel, central, custody)
    counts = {str(tag): fresh(initial, order, tag) for tag in (1, 3)}
    require(counts == custody["fresh_by_launch_colour"], "fresh guard bins")
    bad, good = (Fraction(row[-1]) for row in counts["1"])
    require(
        counts
        == {str(t): [[0, 3, 2, "21/16384"], [1, t, 2, "219/8192"]] for t in (1, 3)},
        "arrival control",
    )
    return {
        "shot_zero": shot,
        "fresh_by_launch_colour": counts,
        "replacement_given_terminal": str(bad / (good + bad)),
        "terminal_absent": str(1 - good - bad),
        "true_arrival": str(good),
        "release": release(custody, good),
        "guides": guides(central, checks),
    }


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, sort_keys=True))
