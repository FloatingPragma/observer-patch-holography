"""Primary-rate calibration and a sharp locality test on the 98 paired fields."""

import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import log
from pathlib import Path

from ...... import dynamics as law

HERE = Path(__file__).resolve().parent
COMMON = HERE.parents[1]
ARCHIVE = HERE.parents[4] / "cloud/receipts/level202-r13952"
SHA = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
BASE = 1597150000
INSIDE = {785, 790, 1106, 1107, 1113, 1117, 1118, 1119}
FORK = (7, 9, 10, 11)
WITNESS = ((132, 124, 6), (144, 140, -6), (178, 172, 1), (192, 184, -3), (204, 200, 2))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def replay():
    manifest = ARCHIVE / "manifest.json"
    central = ARCHIVE / "catalogue/central.json"
    ceiling = COMMON / "stationarity/ceiling.json"
    public = COMMON / "consensus/public.json"
    reg = json.loads(ceiling.read_text())
    known = json.loads(public.read_text())
    assert digest(manifest) == SHA == reg["manifest"]
    assert digest(central) == reg["catalogue"]
    records = {
        (r["depth"], *(s - BASE for s in r["owners"])): r
        for r in json.loads(central.read_text())
        if r["depth"]
    }
    sites, order = reg["sites"], reg["order"]
    contacts = [records[tuple(k)] for k in order]
    start = {}
    for (_, u, v), r in zip(order, contacts, strict=True):
        for site, a, q in zip((u, v), r["incoming"], r["charges_in"], strict=True):
            start.setdefault(
                site, next(i for i in range(7) if (law.LOADS[i], law.Q[i]) == (a, q))
            )
    assert [start[s] for s in sites] == reg["labels"]
    assert [r["flux"] for r in contacts] == reg["observed"]
    words = [tuple(f) for f, _ in reg["words"]]
    index = {f: i for i, f in enumerate(words)}
    edges = [(sites.index(u), sites.index(v)) for _, u, v in order]
    rows = defaultdict(list)
    counts = defaultdict(Counter)
    for (final, f, tape), amp in law.primary(reg["labels"], edges, [0] * 16).items():
        z = list(reg["labels"])
        logs = {s: [] for s in sites}
        weight = 16384
        for k, (i, j, r, s, t) in enumerate(tape):
            a, b = z[i], z[j]
            assert (i, j) == edges[k] and (r, s) == (law.LOADS[a], law.LOADS[b])
            choices = law.write(a, b)
            assert weight % len(choices) == 0
            weight //= len(choices)
            [e] = [e for e in choices if (e.flux, e.collar) == (f[k], t)]
            assert abs(abs(e.amplitude) ** 2 * len(choices) - 1) < 1e-14
            z[i], z[j] = e.left, e.right
            for n in (i, j):
                logs[sites[n]].append((a, b, e.left, e.right, t))
        assert tuple(z) == final and abs(abs(amp) ** 2 - weight / 16384) < 1e-14
        line = "".join(str(v) for _, _, a, b, _ in tape for v in (a, b)) + "".join(
            str(law.LOADS[u]) for u in final
        )
        counts[index[f]][line] += weight
        rows[index[f]].append(
            (line, {s: tuple(log) for s, log in logs.items()}, weight)
        )
    assert sum(c.total() for c in counts.values()) == 16384
    for i, cell in enumerate(known):
        assert counts[i] == {r: 2 * n for r, n, *_ in cell.values()}
        assert counts[i].total() == 2 * reg["words"][i][1]
    assert len(words) == len(rows) == len(known) == 432
    return (
        reg,
        words,
        rows,
        {p.name: digest(p) for p in (manifest, central, ceiling, public)},
    )


def single(row):
    return tuple(k for k in FORK if row[2 * k + (k == 11)] == "1")


def holding(words, rows):
    """Infer from three signs. Check distinct conditional frequencies in the load rows."""
    index = {f: i for i, f in enumerate(words)}
    pairs, controls, checks = [], Counter(), Counter()
    probabilities = {}
    for i, f in enumerate(words):
        if f[4] != 3:
            controls["other_fields"] += 1
            controls["other_fields_with_nonunique_single"] += any(
                len(single(r)) != 1 for r, _, _ in rows[i]
            )
            continue
        tally = Counter()
        for line, _, w in rows[i]:
            [t] = single(line)
            assert all(
                line[2 * k : 2 * k + 2]
                == ("11" if k == t else "12" if k == 11 else "21")
                for k in FORK
            )
            tally[t] += w
        zeros = {k for k in FORK if not f[k]}
        assert set(tally) == zeros and len(set(tally.values())) == 1
        probabilities[i] = {k: F(tally[k], tally.total()) for k in FORK}
        if not f[11]:
            d = 4 - sum(bool(f[k]) for k in FORK[:-1])
            y = index.get(f[:11] + (-3,) + f[12:])
            if d == 1:
                assert y is None and tally[11] == tally.total()
                controls["closed_gate"] += 1
            else:
                assert y is not None
                pairs.append((i, y, d))
    assert len(pairs) == 98 and len(probabilities) == 208
    for x, y, d in pairs:
        p, q = probabilities[x], probabilities[y]
        assert p[11] == F(1, d) and not q[11]
        for k in FORK[:-1]:
            if not words[x][k]:
                assert q[k] / p[k] == F(d, d - 1) == (1 - q[11]) / (1 - p[11])
                checks[str(k)] += 1
    return pairs, controls, checks


def minimal(words, pairs):
    def predicts(subset):
        table = {}
        for i, _, d in pairs:
            key = tuple(words[i][k] for k in subset)
            if table.setdefault(key, d) != d:
                return False
        return True

    others = sorted(set(range(16)) - {11})
    return [s for n in range(4) for s in combinations(others, n) if predicts(s)]


def mixture(rows, words, part, orientation):
    mass = Counter()
    hits = F(0)
    for x, y, c in WITNESS:
        i = x if orientation * c > 0 else y
        div = sum(t[2] for t in rows[i])
        for r, logs, w in rows[i]:
            p = F(abs(c) * w, 18 * div)
            mass[tuple(logs[a] for a in part)] += p
            if r[32] == "1" and words[i][11]:
                hits += p
    assert mass.total() == 1
    return mass, hits


def sharp(reg, words, rows, pairs):
    parts = [(s,) for s in reg["sites"]]
    assert reg["sites"][0] == 785
    active = [
        k
        for k, (_, a, b) in enumerate(reg["order"])
        if (a in INSIDE) != (b in INSIDE) and k not in (0, 6)
    ]
    assert active == [7, 11, 13, 14, 15]
    parts += [tuple(reg["order"][k][1:]) for k in active]
    for part in parts:
        assert mixture(rows, words, part, 1)[0] == mixture(rows, words, part, -1)[0]
    u, p = mixture(rows, words, (785, 796), 1)
    v, q = mixture(rows, words, (785, 796), -1)
    assert u != v and (p, q) == (F(1, 3), F(5, 18))
    size = {(x, y): d for x, y, d in pairs}
    ratio = F(1)
    for x, y, c in WITNESS:
        d = size[x, y]
        ratio *= F(d, d - 1) ** c
    assert ratio == F(256, 243) ** 3
    delta = log(256 / 243)
    eps = delta / 6
    errors = {}
    for x, y, d in pairs:
        a = log(8 / 9) - eps + 4 * log(3 / 2) / d
        err = a - log(d / (d - 1))
        assert abs(err - (eps if d == 3 else -eps)) < 1e-14
        errors[str(d)] = err
        # One extra common reading across the parked pair 785–796.
        diff = F(0)
        for i, sgn in ((x, 1), (y, -1)):
            div = sum(t[2] for t in rows[i])
            for r, _, w in rows[i]:
                j = bool(words[i][11])
                z = not words[i][7]
                h = r[14] == "1"
                diff += F(sgn * w, div) * (F(1, 2) * (not j) * z - 3 * h + 2 * h * j)
        assert diff == F(d == 4, 12)
        assert (
            abs(
                3 * log(3 / 2)
                - 2 * log(2)
                + 6 * log(4 / 3) / d
                + 6 * delta * diff
                - log(d / (d - 1))
            )
            < 1e-14
        )
    return {
        "signed_pairs": WITNESS,
        "rim": active,
        "equal_marginals": len(parts),
        "joint_control_785_796": [str(p), str(q)],
        "ratio": str(ratio),
        "minimax_nat": eps,
        "additive_errors": errors,
        "exact_joint_slopes": len(pairs),
    }


def evaluate():
    reg, words, rows, inputs = replay()
    pairs, controls, checks = holding(words, rows)
    triple = minimal(words, pairs)
    assert triple == [FORK[:-1]]
    return {
        "sha256": inputs,
        "raw": sum(map(len, rows.values())),
        "public": sum(len({r for r, _, _ in bank}) for bank in rows.values()),
        "archive": words.index(tuple(reg["observed"])),
        "signed_pairs": len(pairs),
        "d_counts": Counter(str(d) for x, y, d in pairs),
        "independent_rate_checks": checks,
        "controls": controls,
        "unique_signed_predictor_up_to_size_three": triple,
        "certificate": sharp(reg, words, rows, pairs),
    }


if __name__ == "__main__":
    report = evaluate()
    (HERE / "sharp.json").write_text(json.dumps(report, indent=2) + "\n")
    print(report)
