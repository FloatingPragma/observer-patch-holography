"""Certify open sets of continuous Thread draws realizing measured gain prefixes."""

from pathlib import Path
import json
from io import BytesIO
import sys
from typing import NamedTuple

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from flint import arb, ctx

from . import analytic, commuting, packet, return_packet, reply
from .run import BASE, CASES, HERE, s
from ..clock_past.certify import check

SLOTS = HERE / "feasible.npz"
LAST = 198
SWAPS = {k: tuple(CASES[k][:3]) for k in ("b15", "b109")} | {
    "reply": tuple(reply.REPLY)
}


class Branch(NamedTuple):
    delta: np.ndarray
    slot: np.ndarray
    gain: np.ndarray
    wins: np.ndarray
    initial: np.ndarray
    rank: np.ndarray
    pair: np.ndarray


def encode(before, after):
    # Each row is a permutation. Two of the three slot indices identify it.
    inds = (after[:, :, :, None] == before[:, :, None, :]).argmax(3)
    encoded = (3 * inds[:, :, 0] + inds[:, :, 1] - 1).astype("u1")
    np.testing.assert_array_equal(decode(before, encoded), after)
    return encoded


def decode(before, encoded):
    first, second = divmod(encoded.astype(int) + 1, 3)
    check(np.all((first <= 2) & (first != second)), "bad permutation")
    indices = np.stack([first, second, 3 - first - second], axis=2)
    return np.take_along_axis(before, indices, axis=2)


def extract(root, outgoing, incoming, dest):
    """Read sealed deliveries. Keep slot changes, offer signs and the ballot draw."""
    for key, folder, view in [
        (BASE, root, packet.baseline.HERE / "view"),
        (BASE + "-b15", outgoing, packet.VIEW),
        (BASE + "-reply", incoming, return_packet.VIEW),
    ]:
        check(
            s.digest(folder / "manifest.json") == s.digest(view / "manifest.json"), key
        )
    info, actual = packet.baseline.load()
    before = packet.receive(root, BASE)
    head, tape, signs = before
    check(all(head[k] == v for k, v in info.items()), "ballot chart")
    _, words, gain, _ = packet.extract(before)
    np.testing.assert_array_equal(words, actual["words"])
    np.testing.assert_array_equal(tape["lab"], actual["labels"])
    np.testing.assert_array_equal(signs, actual["sign"])
    np.testing.assert_array_equal(words[0, :, 0] // 27, head["initial_loads"])
    with np.load(analytic.LEDGER) as ledger:
        np.testing.assert_array_equal(gain[:LAST], ledger["gain"][:LAST])
    winners = np.packbits(tape["lo"][:LAST] > tape["hi"][:LAST])
    entries = dict(ballots=np.array(head["ballots"], dtype="<i2"), winners=winners)
    outgoing_data, _ = packet.load()
    incoming_data, _ = return_packet.load()
    for name, swap in SWAPS.items():
        folder = incoming if name == "reply" else outgoing
        key = BASE + "-" + name
        record = json.loads((folder / "manifest.json").read_bytes())["cases"][key]
        check(record["swaps"] == [list(swap)], "swap")
        after = packet.receive(folder, key)
        _, row = packet.row(before, after, name)
        saved = (incoming_data | outgoing_data)[name]
        np.testing.assert_array_equal(row["diff"], saved["diff"])
        entries[name] = encode(tape["lab"][:LAST], after[1]["lab"][:LAST])
    buf = BytesIO()
    np.savez_compressed(buf, **entries)
    dest.write_bytes(buf.getvalue())


def load():
    info, data = packet.baseline.load()
    mesh = packet.response.reader.layout(info)
    pair = mesh.pair
    left, right = pair.T
    n, m = len(info["faces"]), len(pair)
    ids = np.zeros((n, n), int) - 1
    ids[left, right] = ids[right, left] = np.arange(m)
    with np.load(SLOTS) as archive, np.load(analytic.LEDGER) as ledger:
        raw = dict(archive)
        current = ledger["gain"][:LAST].astype(int)
    ballots = raw["ballots"].tolist()
    check(sorted(ballots) == list(range(n)), "ballot")
    peers, _, indices, *_ = packet.response.law.appointments(
        dict(info, ballots=ballots)
    )
    np.testing.assert_array_equal(peers, data["labels"][0])
    rank = np.argsort(indices)
    winners = np.unpackbits(raw["winners"]).reshape(LAST, m).astype(bool)
    initial = data["words"][0, :, 0].astype(int) // 27
    out = {}
    records = packet.load()[0] | return_packet.load()[0]
    for name in ("base", *SWAPS):
        labels = data["labels"][:LAST].copy()
        gain = current.copy()
        wins = winners.copy()
        if name != "base":
            t, h, j = SWAPS[name]
            wins[t - 1, ids[h, j]] ^= True
            labels = decode(labels, raw[name])
            gain += records[name]["diff"][:LAST]
        check(
            np.array_equal(
                np.sort(labels, axis=2), np.sort(data["labels"][:LAST], axis=2)
            ),
            "peers",
        )
        slot = ids[np.arange(n)[None, :, None], labels]
        check(np.all(slot >= 0), "unknown edge")
        motion = gain[np.arange(LAST)[:, None, None], slot] * np.where(
            np.arange(n)[None, :, None] < labels, 1, -1
        )
        start = np.vstack([initial, initial + motion.sum(axis=2).cumsum(axis=0)[:-1]])
        branch = Branch(
            start[:, left] - start[:, right], slot, gain, wins, start, rank, pair
        )
        out[name] = branch
    return out


def constraints(path, write, relaxed=False):
    d = path.delta[write - 1]
    row = path.slot[write - 1]
    j, k = row[:, [0, 1, 0]].ravel(), row[:, [1, 2, 2]].ravel()
    if relaxed:
        g = path.gain[write - 1]
        keep = (g[j] != 0) | (g[k] != 0)
        j, k = j[keep], k[keep]
    mask = (d[j] != 0) | (d[k] != 0)
    check(np.all(path.rank[j[~mask]] < path.rank[k[~mask]]), "broken structural tie")
    j, k = j[mask], k[mask]
    return j, k, d[j], d[k]


def order(base, arm, write, difference, relaxed=False):
    """A @ N < b, where N is the whole base closing, prior to this write."""
    x, y = constraints(base, write, relaxed), constraints(arm, write, relaxed)
    j, k, d, h = map(np.concatenate, zip(x, y, strict=True))
    a, b, u, v = y
    rhs = (abs(h) - abs(d)) / 2
    rhs[len(x[0]) :] += u * difference[a] - v * difference[b]
    rows = np.arange(len(j))
    mat = coo_matrix(
        (np.r_[-d, h], (np.r_[rows, rows], np.r_[j, k])), shape=(len(j), len(base.pair))
    ).tocsr()
    mat.eliminate_zeros()
    return mat, rhs


def find(A, b):
    trial = linprog(np.zeros(A.shape[1]), A_ub=A, b_ub=b - 1e-5, bounds=(-1000, 1000))
    return trial.x if trial.success else None


def replay(path):
    """Check the full local order against each gain and winner without any field values."""
    m, n = path.gain.shape
    left, right = path.pair.T
    idx = np.arange(m)[:, None, None]
    row = path.slot
    check(np.all(np.diff(path.rank[row[0]], axis=1) > 0), "first service")
    check(
        np.all((path.initial.min(1) == 0) & (path.initial.max(1) == 2)), "early consent"
    )
    low = left[row] == np.arange(path.initial.shape[1])[None, :, None]
    move = path.gain[idx, row] * np.where(low, 1, -1)
    before = path.initial[:, :, None] + move.cumsum(axis=2) - move
    i, j = np.arange(m)[:, None], np.arange(n)[None, :]
    low_slot = np.argmax(row[:, left] == np.arange(n)[None, :, None], axis=2)
    high_slot = np.argmax(row[:, right] == np.arange(n)[None, :, None], axis=2)
    a = before[i, left[j], low_slot[i, j]].reshape(m, n)
    b = before[i, right[j], high_slot[i, j]].reshape(m, n)
    check(np.all((0 <= before) & (before <= 2)), "invalid opening")
    check(
        np.array_equal(a + path.gain, (a + b) // 2 + ((a + b) & path.wins)),
        "gain or winner",
    )


def opposite(mat, rhs):
    """Two reversed rows with strictly negative combined upper bound."""
    seen = {}
    for i, b in enumerate(rhs):
        lo, hi = mat.indptr[i : i + 2]
        row = tuple(
            (int(j), int(x))
            for j, x in zip(mat.indices[lo:hi], mat.data[lo:hi], strict=True)
        )
        rev = tuple((j, -x) for j, x in row)
        if rev in seen:
            gap = rhs[seen[rev]] + b
            if gap < 0:
                return dict(
                    rows=[seen[rev], i],
                    second_coefficients=[list(v) for v in row],
                    sum_rhs=gap.str(12),
                )
        if row not in seen or b < rhs[seen[row]]:
            seen[row] = i
    raise ValueError("no certified contradiction")


def certificate(base, arm, t, difference, relaxed):
    """Find a candidate with HiGHS. Verify with exact integers and Arb only."""
    mat, rhs = order(base, arm, t, np.array([float(x) for x in difference]), relaxed)
    found = find(mat, rhs)
    j, k, d, h = constraints(arm, t, relaxed)
    where = len(rhs) - len(j)
    exact = [arb(v) for v in rhs[:where].tolist()]
    for p, q, u, v in zip(j.tolist(), k.tolist(), d.tolist(), h.tolist(), strict=True):
        exact.append(arb(abs(v) - abs(u)) / 2 + u * difference[p] - v * difference[q])
    if found is None:
        return opposite(mat, exact)
    scale = 2**32
    nums = np.rint(found * scale).astype(np.int64)
    check(np.all(np.abs(nums) <= 1100 * scale), "closing range")
    lhs = mat @ nums
    check(
        all(
            v - arb(u) / scale > arb(1) / 2**20
            for u, v in zip(lhs.tolist(), exact, strict=True)
        ),
        "insufficient strict slack",
    )
    return None


def common(base, last):
    """Until the launch, the two arms admit identical closing scores."""
    for t in range(2, last + 1):
        check(
            certificate(base, base, t, [arb(0)] * len(base.pair), False) is None,
            "common order",
        )


def prefix(data, cycles, key, last, z=(), relaxed=False):
    """One conditional pair only. No cross-pair sharing of chosen witnesses."""
    base, arm = data["base"], data[key]
    first = SWAPS[key][0]
    check(first < last <= LAST, "target")
    for name in ("gain", "wins", "slot"):
        n = first if name == "slot" else first - 1
        np.testing.assert_array_equal(getattr(base, name)[:n], getattr(arm, name)[:n])

    def evolution(path):
        g = path.gain[: last - 1]
        return commuting.exact(g, cycles, z) if z else analytic.centre(g, cycles)

    outcome = dict(last_tested=last, relaxed=relaxed)
    for t, (a, b) in enumerate(zip(evolution(base), evolution(arm), strict=True), 2):
        if t <= first:
            continue
        gap = certificate(
            base, arm, t, [y - x for x, y in zip(a, b, strict=True)], relaxed
        )
        if gap:
            return dict(outcome, through=t - 1, contradiction=gap)
    return dict(outcome, through=last)


def report():
    data = load()
    for branch in data.values():
        replay(branch)
    cycles = analytic.rings(packet.baseline.load()[0])
    proof = dict(
        bits=775,
        archive=s.digest(SLOTS),
        ledger=s.digest(analytic.LEDGER),
        view=s.digest(packet.VIEW / "hashes.json"),
        incoming=s.digest(return_packet.VIEW / "hashes.json"),
        local_order_slack_above="2^-20",
    )
    with ctx.workprec(proof["bits"]):
        common(data["base"], 174)
        for key, last in (("b15", 37), ("b109", 131), ("reply", 198)):
            print("checking", key, file=sys.stderr, flush=True)
            proof[key] = dict(identity=prefix(data, cycles, key, last))
            if key in ("reply", "b109"):
                proof[key]["identity_relaxed"] = prefix(
                    data, cycles, key, last, relaxed=True
                )
            if key == "reply":
                proof[key]["three_radians_1882_relaxed"] = prefix(
                    data, cycles, key, last, [(1882, 3)], relaxed=True
                )
            if key == "b109":
                proof[key]["one_radian_728"] = prefix(
                    data, cycles, key, last, [(728, 1)]
                )
            if key == "b15":
                zfile = HERE / "b15_phases.json"
                proof[key]["commuting"] = dict(
                    prefix(data, cycles, key, last, json.loads(zfile.read_bytes())),
                    phases=s.digest(zfile),
                )
    return proof


if __name__ == "__main__":
    if len(sys.argv) > 1:
        extract(*map(Path, sys.argv[1:]))
    else:
        print(json.dumps(report(), indent=1))
