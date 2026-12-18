"""Count the fair gate of the Unison Arc law on the journals that home 0 receives.

Every comparison of two neighbouring homes is written into both of their journals as
one base-three byte: own load before, other load before, own load after, other load
after. R = 1 records an odd incoming total, so one unit is spare. J = 1 records that
the repair reversed the order of the two loads. Home 0 pools every journal through
the law's own delivery (observer.delivered), which checks both copies, the commitment
chain and the seal. Only that inbox enters the count. No simulator state is read.

Run on the twenty settled spheres of release 20261218-spectra-v1:

    python -I model/candidate_laws/unison/entropy/gate.py TAPES MANIFESTS

TAPES holds the folders L{level}-{seed} with home.json, pass.npz, versions.npz and
result.json. MANIFESTS holds the top manifest.json and one manifest.json per run.
"""

from __future__ import annotations

import argparse
import base64
from hashlib import sha256
import json
import math
from pathlib import Path
import sys
import zlib

if __package__ in (None, ""):
    # Run as a file under python -I: put the repository root on the path.
    sys.path.insert(0, str(Path(__file__).resolve().parents[4]))

import numpy as np
from scipy import stats

from model.candidate_laws.chime import memory, sphere
from model.candidate_laws.unison import observer, versions
from model.candidate_laws.unison.round_screen import law

RELEASE = "20261218-spectra-v1"
TOP_SHA256 = "a16924a79d171568b4d6d84876bbc6272068f22a7ab90d16cfe354e6851d75c8"
RUNS = [(level, b + 1 + level) for level in range(5) for b in (1800, 2800, 3800, 41000)]
FILES = ("home.json", "pass.npz", "versions.npz", "result.json")
Z95 = float(stats.norm.ppf(0.975))
CELLS = ("R0J0", "R0J1", "R1J0", "R1J1")
# Stated biases of the two control gates, as probabilities on an odd total.
REVERSAL = 0.02  # the spare passes to the lighter home with probability 1/2 + 0.02
ENDPOINT = 0.05  # the lower-numbered home takes the spare with probability 1/2 + 0.05

# Strata recorded before each comparison. Never the comparison's own split readings.
STRATA = {
    "holder": (
        "which home brings the spare unit",
        ["lower-numbered home", "higher-numbered home"],
    ),
    "kind": (
        "odd total of one unit (vacancy meets single) or three (single meets double)",
        ["one unit", "three units"],
    ),
    "slot": (
        "position of the comparison among the lower home's three contacts of the pass",
        ["first", "second", "third"],
    ),
    "previous_split": (
        "on the same seam the previous pass's split readings favoured the home that is "
        "lighter, or heavier, at this comparison",
        ["first pass", "favoured the lighter", "favoured the heavier"],
    ),
    "previous_close": (
        "sign of the previous pass's closing reading on the seam, in the split convention, "
        "agrees or disagrees with the side of the lighter home",
        ["first pass", "agrees", "disagrees"],
    ),
    "neighbours": (
        "non-single loads among the four other neighbours of the two homes, as committed "
        "in their previous versions",
        ["0", "1", "2 or more"],
    ),
    "pass": (
        "active version of the comparison",
        ["1", "2 to 10", "11 to 100", "101 or more"],
    ),
}


def key(level, seed):
    return f"L{level}-{seed}"


def digest(path):
    h = sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def release(tapes, manifests):
    """Check the top manifest, each run manifest and each file. Return the digests."""
    top_path = Path(manifests) / "manifest.json"
    if digest(top_path) != TOP_SHA256:
        raise ValueError("top manifest digest")
    top = json.loads(top_path.read_text())
    if top["release"] != RELEASE or sorted(top["runs"]) != sorted(key(*r) for r in RUNS):
        raise ValueError("release or runs")
    out = {}
    for level, seed in RUNS:
        name = key(level, seed)
        path = Path(manifests) / name / "manifest.json"
        entry = top["runs"][name]
        if digest(path) != entry["sha256"] or path.stat().st_size != entry["bytes"]:
            raise ValueError(name + " manifest digest")
        run = json.loads(path.read_text())
        files = {}
        for f in FILES:
            local = Path(tapes) / name / f
            files[f] = digest(local)
            if files[f] != run["files"][f]["sha256"]:
                raise ValueError(name + " " + f)
        out[name] = dict(
            manifest_sha256=entry["sha256"], files=files, receipts=run["receipts"]
        )
    return out


def load(folder):
    folder = Path(folder)
    log = json.loads((folder / "home.json").read_text())
    with np.load(folder / "versions.npz", allow_pickle=False) as f:
        book = dict(f)
    with np.load(folder / "pass.npz", allow_pickle=False) as f:
        tape = dict(f)
    return log, tape, book


def receive(log, tape, book, who=0):
    """Deliver every origin's packet to one home. Return only what its inbox holds."""
    rec, data, _, receipt = observer.delivered(log, tape, book, who, corner_bundle=True)
    return rec, data, receipt


def comparisons(rec):
    """One row per seam from the lower home's journal, checked against the other copy.

    The arrays a, b, x, y have shape (passes, seams): loads of the lower and the
    higher home before, then after. Seams are ordered by (lower home, higher home).
    """
    T = rec["passes"]
    codes = sphere._codes(rec).reshape(len(rec["faces"]), T, 3).astype(np.int16)
    peers = np.asarray(rec["partners"])
    n = len(peers)
    home = np.repeat(np.arange(n), 3)
    slot = np.tile(np.arange(3), n)
    other = peers[home, slot]
    back = np.array([rec["partners"][j].index(i) for i, j in zip(home, other)])
    keep = home < other
    u, v, su, sv = home[keep], other[keep], slot[keep], back[keep]
    order = np.lexsort((v, u))
    u, v, su, sv = u[order], v[order], su[order], sv[order]
    mine = codes[u, :, su].T
    theirs = codes[v, :, sv].T
    a, b, x, y = (mine // m % 3 for m in (27, 9, 3, 1))
    if not np.array_equal(theirs, 27 * b + 9 * a + 3 * y + x):
        raise ValueError("the two journals of a comparison disagree")
    side = memory.chart(rec)[2]
    seam = np.array([side[i, rec["neighbors"][i].index(j)] for i, j in zip(u, v)])
    return dict(u=u, v=v, slot=su, seam=seam, a=a, b=b, x=x, y=y)


def gate(rows):
    """R: odd incoming total. J: the order of the two loads is reversed."""
    a, b, x, y = rows["a"], rows["b"], rows["x"], rows["y"]
    return (a + b) % 2 == 1, (a - b) * (x - y) < 0


def cells(R, J):
    return {
        f"R{r}J{j}": int(np.count_nonzero((R == r) & (J == j)))
        for r in (0, 1)
        for j in (0, 1)
    }


def wilson(k, n, z=Z95):
    if not n:
        return None
    centre = (k + z * z / 2) / (n + z * z)
    half = z * math.sqrt(k * (n - k) / n + z * z / 4) / (n + z * z)
    return [centre - half, centre + half]


def exact(k, n):
    """Clopper-Pearson 95% interval."""
    if not n:
        return None
    lo = 0.0 if k == 0 else float(stats.beta.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(0.975, k + 1, n - k))
    return [lo, hi]


def fairness(k, n):
    """K reversals among n odd totals, against one half."""
    if not n:
        return dict(odd=0, reversed=0)
    return dict(
        odd=n,
        reversed=k,
        share=k / n,
        wilson95=wilson(k, n),
        exact95=exact(k, n),
        z=(k - n / 2) / math.sqrt(n / 4),
        p_two_sided=float(stats.binomtest(k, n, 0.5).pvalue),
    )


def sides(n00, n01, n10, n11):
    """q_j, m_j, c_j = q_j m_j, the left side H(q) + sum_j q_j(-ln m_j) and its ceiling."""
    N = n00 + n01 + n10 + n11
    q = np.array([n00 + n10, n01 + n11]) / N
    m = np.array([n10 / (n00 + n10), n11 / (n01 + n11)])
    left = float(-(q * np.log(q)).sum() + (q * -np.log(m)).sum())
    return q, m, q * m, left, float(np.log((1 / m).sum()))


def identity(c):
    """Both sides of H(p) + sum p_j(-ln m_j) = -ln c - D(p||q) at p = q, from four counts.

    A calculation on recorded frequencies. q_j is the share of J = j and m_j the share
    of R = 1 given J = j. With q_0 m_0 = q_1 m_1 = c the left side at p = q equals -ln c
    and the ceiling ln(1/m_0 + 1/m_1). The defect ln(c_0/c_1) is the exact residual of
    the Lean statement Proofs.LogGate.defect. It is also the first change of the left
    side at p = q per unit of weight moved from J = 0 to J = 1. The 95% bands move the
    reversed count across the Wilson interval of the share at fixed N and N(R = 1).
    """
    n00, n01, n10, n11 = (c[k] for k in CELLS)
    odd = n10 + n11
    N = n00 + n01 + odd
    if not (n10 and n11):
        return None
    q, m, (c0, c1), left, ceiling = sides(n00, n01, n10, n11)
    fair = -math.log(odd / (2 * N))
    ends = []
    for f in wilson(n11, odd):
        _, _, (e0, e1), e_left, e_ceiling = sides(n00, n01, odd * (1 - f), odd * f)
        ends.append((e_left - fair, math.log(e0 / e1), e_ceiling - e_left))
    if wilson(n11, odd)[0] <= 0.5 <= wilson(n11, odd)[1]:
        ends.append((0.0, 0.0, 0.0))

    def band(i):
        return [min(e[i] for e in ends), max(e[i] for e in ends)]

    return dict(
        q=q.tolist(),
        m=m.tolist(),
        c0=float(c0),
        c1=float(c1),
        c0_wilson95=wilson(n10, N),
        c1_wilson95=wilson(n11, N),
        left_at_q=left,
        right_with_c0=float(-math.log(c0)),
        right_with_c1=float(-math.log(c1)),
        right_with_fair_c=fair,
        left_minus_fair_right=left - fair,
        left_minus_fair_right_95=band(0),
        defect=math.log(n10 / n11),
        defect_95=band(1),
        ceiling=ceiling,
        ceiling_minus_left=ceiling - left,
        ceiling_minus_left_95=band(2),
    )


def summary(c):
    return dict(
        cells=c,
        comparisons=sum(c.values()),
        forbidden=c["R0J1"],
        fairness=fairness(c["R1J1"], c["R1J0"] + c["R1J1"]),
        identity=identity(c),
    )


def labels(rec, data, rows):
    """Stratum index of every row, from records written before the comparison."""
    a, b = rows["a"], rows["b"]
    T, E = a.shape
    lighter_low = a < b
    out = dict(
        holder=(a < b).astype(np.int8),
        kind=(a + b == 3).astype(np.int8),
        slot=np.broadcast_to(rows["slot"].astype(np.int8), (T, E)),
    )
    seam = rows["seam"]
    split = np.zeros((T, E), np.int8)
    close = np.zeros((T, E), np.int8)
    if T > 1:
        favoured_low = data["lo"][:-1, seam] > data["hi"][:-1, seam]
        split[1:] = np.where(favoured_low == lighter_low[1:], 1, 2)
        positive = data["close"][:-1, seam] > 0
        close[1:] = np.where(positive == lighter_low[1:], 1, 2)
    out["previous_split"] = split
    out["previous_close"] = close
    nb = np.asarray(rec["neighbors"])
    u, v = rows["u"], rows["v"]
    others_u = nb[u][nb[u] != v[:, None]].reshape(E, 2)
    others_v = nb[v][nb[v] != u[:, None]].reshape(E, 2)
    codes = sphere._codes(rec).reshape(len(nb), T, 3)
    start = (codes[:, :, 0] // 27).T  # load of each home when its pass begins
    busy = (start != 1).astype(np.int8)
    count = busy[:, others_u].sum(-1, dtype=np.int8) + busy[:, others_v].sum(
        -1, dtype=np.int8
    )
    out["neighbours"] = np.minimum(count, 2)
    stage = np.digitize(np.arange(1, T + 1), [2, 11, 101]).astype(np.int8)
    out["pass"] = np.broadcast_to(stage[:, None], (T, E))
    return out


def stratify(rec, data, rows):
    """Odd totals and reversals per stratum: [[odd, reversed], ...] per family."""
    R, J = gate(rows)
    rev = J[R]
    result = {}
    for family, label in labels(rec, data, rows).items():
        lab = label[R]
        result[family] = [
            [int(np.count_nonzero(lab == i)), int(np.count_nonzero((lab == i) & rev))]
            for i in range(len(STRATA[family][1]))
        ]
    return result


def add(total, part):
    for family, rows in part.items():
        if family not in total:
            total[family] = [list(r) for r in rows]
        else:
            for acc, row in zip(total[family], rows):
                acc[0] += row[0]
                acc[1] += row[1]
    return total


def stratum_table(counts):
    """Fairness per stratum and the joint chi-square of the stratum z values."""
    out = {}
    for family, rows in counts.items():
        meaning, names = STRATA[family]
        table = []
        chi2 = 0.0
        dof = 0
        for name, (n, k) in zip(names, rows):
            row = dict(stratum=name, **fairness(k, n))
            if n:
                chi2 += row["z"] ** 2
                dof += 1
            table.append(row)
        out[family] = dict(
            meaning=meaning,
            strata=table,
            chi2=chi2,
            dof=dof,
            p=float(stats.chi2.sf(chi2, dof)) if dof else None,
        )
    return out


def read(log, tape, book, who=0):
    """Counts and strata from the inbox of one receiver."""
    rec, data, receipt = receive(log, tape, book, who)
    rows = comparisons(rec)
    R, J = gate(rows)
    return rec, receipt, cells(R, J), stratify(rec, data, rows)


# A copy of the Arc law in which one recorded split reading can be offset.
# Offset 0 is the law: settle() must reproduce the stored records byte for byte.


def _appointments(log):
    ranks = log["ballots"]
    rows = log["neighbors"]
    order = [(i, j) for i, row in enumerate(rows) for j in row if i < j]
    order.sort(
        key=lambda e: tuple(sorted((ranks[a] for a in e), reverse=True)), reverse=True
    )
    visits = [[] for _ in rows]
    for i, j in order:
        visits[i].append(j)
        visits[j].append(i)
    sides, area, slots, _ = memory.chart(log)
    ind = np.array([slots[i, rows[i].index(j)] for i, j in order])
    if not np.array_equal(np.sort(ind), np.arange(len(sides))):
        raise ValueError
    return visits, order, ind, sides, area


def _split(loads, layers, lo, hi, ind, offset, toward):
    """The repair pass of chime.sphere._pass with the coin read from the split readings.

    Where the incoming total is odd, the recorded reading of one home is raised by
    offset before the comparison: the lighter home (toward='lighter') or the lower
    numbered home (toward='lower'). With offset 0 this is the law's pass.
    """
    lo, hi = lo.copy(), hi.copy()
    codes = np.empty((len(loads), 3), dtype=np.uint8)
    for ids, u, v, us, vs in layers:
        a, b = loads[u], loads[v]
        total = a + b
        if offset:
            odd = (total & 1).astype(bool)
            if toward == "lighter":
                lo[ind[ids[odd & (a < b)]]] += offset
                hi[ind[ids[odd & (b < a)]]] += offset
            elif toward == "lower":
                lo[ind[ids[odd]]] += offset
            else:
                raise ValueError(toward)
        coins = (lo[ind[ids]] > hi[ind[ids]]).astype(np.uint8)
        x = total // 2 + (total & coins)
        y = total - x
        codes[u, us] = 27 * a + 9 * b + 3 * x + y
        codes[v, vs] = 27 * b + 9 * a + 3 * y + x
        loads[u], loads[v] = x, y
    return codes, lo, hi


def settle(level, seed, *, launches=((1, None, law.PULSE),), offset=0.0, toward="lighter"):
    """candidate.simulate with the Arc meter and the launch of spectra/campaign.py.

    Returns (home log, meter tape, commitments) in the release format.
    """
    meter = law.Arc(launches)
    rng = np.random.default_rng(seed)
    faces = sphere.sphere(level).tolist()
    n = len(faces)
    initial = np.array([0, 1, 1, 1, 1, 1, 2], dtype=np.uint8)[rng.integers(7, size=n)]
    log = dict(
        level=level,
        seed=seed,
        faces=faces,
        neighbors=sphere.adjacency(faces),
        ballots=rng.permutation(n).tolist(),
        initial_loads=initial.tolist(),
    )
    visits, order, ind, sides, area = _appointments(log)
    log["partners"] = visits
    layers = [sphere._layers(order, visits, rev) for rev in [False, True]]
    lower = np.array([i for i, j in order])
    position = np.array([visits[i].index(j) for i, j in order])
    loads = initial.copy()
    check = initial.copy()
    flood = sphere._flood(log["neighbors"])

    def stop_word():
        return sphere._consent(
            loads, np.asarray(log["neighbors"]).T, flood["latest_seal_version"]
        )

    flags = [stop_word()]
    writes = versions.Versions(log, flags[0], np.random.default_rng([seed, 637]))
    edge_count = len(sides)
    x, p = np.sqrt(1.5) * rng.normal(size=(2, len(area)))
    h = 1 / 3
    area, root_weight, s = meter.open(log, sides)
    readings = {k: [] for k in ["lo", "hi", "rate", "close"]}
    journal = []
    while flags[-1] == 3:
        delta = root_weight * memory.differences(x, sides, area)
        lo, hi = delta + np.sqrt(2 / s) * rng.normal(size=(2, edge_count))
        if np.any(lo == hi):
            raise ArithmeticError("unresolved comparator tie")
        codes, lo_one, hi_one = _split(loads, layers[0], lo, hi, ind, offset, toward)
        again, lo_two, hi_two = _split(check, layers[1], lo, hi, ind, offset, toward)
        if not (
            np.array_equal(codes, again)
            and np.array_equal(lo_one, lo_two)
            and np.array_equal(hi_one, hi_two)
        ):
            raise ValueError("order dependence")
        lo, hi = lo_one, hi_one
        code = codes[lower, position].astype(int)
        flux = np.empty(edge_count)
        flux[ind] = code // 3 % 3 - code // 27
        p += memory.divergence(
            root_weight
            * (flux - h / 2 * delta + np.sqrt(s / 4) * rng.normal(size=edge_count)),
            sides,
            area,
        )
        opening, impulse = meter.kick(x, p, len(journal) + 1, True)
        rate = p + rng.normal(size=len(p)) / np.sqrt(2 * s)
        x += h * p + np.sqrt(s / 2) * rng.normal(size=len(x))
        delta = root_weight * memory.differences(x, sides, area)
        close = delta + rng.normal(size=edge_count) / np.sqrt(s)
        p += memory.divergence(
            root_weight
            * (-h / 2 * delta + np.sqrt(s / 4) * rng.normal(size=edge_count)),
            sides,
            area,
        )
        final, _ = meter.kick(x, p, len(journal) + 1, False)
        rate = np.column_stack((opening, rate, final, impulse))
        flag = stop_word()
        writes.repair(codes, lo, hi, rate, close, flag, None)
        meter.commit_rate(rate[:, 1])
        journal.append(codes)
        for name, value in zip(readings, [lo, hi, rate, close]):
            readings[name].append(value)
        flags.append(flag)
    passes = len(journal)
    raw = np.concatenate(journal, axis=1).tobytes() if journal else b""
    log.update(
        passes=passes,
        comparisons_per_observer=3 * passes,
        records=base64.b64encode(zlib.compress(raw)).decode(),
        records_sha256=sha256(raw).hexdigest(),
        stop_flags=flags,
        final_loads=loads.tolist(),
        schedules_checked=2,
        strict_repairs=int(min(np.sum(initial == 0), np.sum(initial == 2))),
        flood=flood,
    )
    log["last_pass_gain"] = sphere.last_pass_gain(log).tolist()
    sphere.verify(log)
    tape = {
        k: np.asarray(v).reshape(
            (passes, len(area), 4) if k == "rate" else (passes, edge_count)
        )
        for k, v in readings.items()
    }
    book = writes.finish()
    versions.audit(log, tape, book)
    return log, tape, book


def same_records(log, tape, book, folder):
    """Byte comparison of a rerun with stored records: home.json bytes and every array."""
    _, stored_tape, stored_book = load(folder)
    text = json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"

    def arrays(mine, theirs):
        return set(mine) == set(theirs) and all(
            mine[k].dtype == theirs[k].dtype
            and mine[k].shape == theirs[k].shape
            and mine[k].tobytes() == theirs[k].tobytes()
            for k in mine
        )

    return dict(
        home_json=text.encode() == (Path(folder) / "home.json").read_bytes(),
        pass_arrays=arrays(tape, stored_tape),
        versions_arrays=arrays(book, stored_book),
    )


def offset_for(bias, s=law.S):
    """Reading offset that moves the split probability from 1/2 to 1/2 + bias.

    The two split readings carry independent noise of variance 2/s each, so their
    contrast has variance 4/s.
    """
    return float(math.sqrt(4 / s) * stats.norm.ppf(0.5 + bias))


def controls(tapes, levels=(0, 1, 2)):
    """Fair copy against the stored records, then two biased gates on the same reader."""
    runs = [(level, seed) for level, seed in RUNS if level in levels]
    copy = []
    for level, seed in runs:
        log, tape, book = settle(level, seed)
        same = same_records(log, tape, book, Path(tapes) / key(level, seed))
        if not all(same.values()):
            raise ValueError(key(level, seed) + " rerun differs from the stored records")
        copy.append(dict(run=key(level, seed), **same))
    out = dict(copy=copy)
    for name, toward, bias in (
        ("reversal", "lighter", REVERSAL),
        ("endpoint", "lower", ENDPOINT),
    ):
        offset = offset_for(bias)
        spheres = []
        total = {k: 0 for k in CELLS}
        strata = {}
        for level, seed in runs:
            log, tape, book = settle(level, seed, offset=offset, toward=toward)
            _, _, c, st = read(log, tape, book)
            spheres.append(dict(run=key(level, seed), passes=log["passes"], **summary(c)))
            for k in CELLS:
                total[k] += c[k]
            add(strata, st)
        out[name] = dict(
            toward=toward,
            stated_bias=bias,
            offset=offset,
            spheres=spheres,
            pooled=summary(total),
            strata=stratum_table(strata),
        )
    return out


def run(tapes, manifests):
    digests = release(tapes, manifests)
    spheres = []
    total = {k: 0 for k in CELLS}
    by_level = {}
    strata = {}
    for level, seed in RUNS:
        name = key(level, seed)
        rec, receipt, c, st = read(*load(Path(tapes) / name))
        if receipt != digests[name]["receipts"]["first"] or (
            receipt["active_sha256"] != digests[name]["receipts"]["last"]["active_sha256"]
        ):
            raise ValueError(name + " receipt")
        spheres.append(
            dict(
                run=name,
                level=level,
                seed=seed,
                homes=len(rec["faces"]),
                passes=rec["passes"],
                receipt=receipt,
                **summary(c),
                strata_counts=st,
            )
        )
        lev = by_level.setdefault(str(level), {k: 0 for k in CELLS})
        for k in CELLS:
            total[k] += c[k]
            lev[k] += c[k]
        add(strata, st)
        print(name, c, flush=True)
    zs = np.array([s["fairness"]["z"] for s in spheres])
    pooled = summary(total)
    n_odd = pooled["fairness"]["odd"]
    small = sum(c["R1J0"] + c["R1J1"] for lv, c in by_level.items() if int(lv) <= 2)
    return dict(
        law="Unison Arc",
        release=RELEASE,
        top_manifest_sha256=TOP_SHA256,
        receiver=0,
        records=(
            "home 0's inbox after delivery: per origin the journal bytes "
            "27*own_before + 9*other_before + 3*own_after + other_after, three per "
            "active version, with the partner order; both copies of each comparison "
            "checked equal"
        ),
        digests=digests,
        spheres=spheres,
        by_level={lv: summary(c) for lv, c in by_level.items()},
        pooled=pooled,
        spread=dict(
            sum_z2=float((zs**2).sum()),
            dof=len(zs),
            p=float(stats.chi2.sf((zs**2).sum(), len(zs))),
        ),
        resolution=dict(
            # Calculations from the counts: the share's standard error at one half,
            # and the z expected for the stated reversal bias at two sample sizes.
            standard_error_of_share=0.5 / math.sqrt(n_odd),
            three_standard_errors=1.5 / math.sqrt(n_odd),
            odd_levels_0_to_2=small,
            reversal_z_at_levels_0_to_2=2 * REVERSAL * math.sqrt(small),
            reversal_z_at_all_twenty=2 * REVERSAL * math.sqrt(n_odd),
        ),
        strata=stratum_table(strata),
        controls=controls(tapes),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("tapes", type=Path)
    parser.add_argument("manifests", type=Path)
    args = parser.parse_args()
    result = run(args.tapes, args.manifests)
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    pooled = result["pooled"]
    print(pooled["cells"], pooled["fairness"], pooled["identity"], sep="\n")
