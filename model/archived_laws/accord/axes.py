"""How much frame information travels with an Accord register?"""

import gzip
import json
from hashlib import sha256
import numpy as np
from .runner import gates, sector
from .memory import directions, HERE, reduce


def read():
    raw = gzip.decompress((HERE / "observer0.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest() == json.loads((HERE / "audit.json").read_text())["pin"]
    )
    book = json.loads(raw)["result"]["delivered"]
    pos = list(range(20))
    seq = [[] for _ in pos]
    idx = [0] * 20
    for _ in range(sum(len(d["records"]) for d in book) // 2):
        for h, row in enumerate(book):
            if idx[h] == len(row["records"]):
                continue
            a = row["records"][idx[h]]
            i, j = [s // 12 for s in a["seam"]]
            if a["version"] == [idx[i] + 1, idx[j] + 1]:
                break
        else:
            raise ValueError("no common predecessor")
        for side, owner in enumerate((i, j)):
            seq[pos[owner]].append((owner, a["axis"][side], a["mark"][side]))
            idx[owner] += 1
        if a["before"] != a["after"]:
            pos[i], pos[j] = pos[j], pos[i]
    return [(d["j"], int(d["cost"] > 2), w) for d, w in zip(book, seq, strict=True)]


def mark(K, rho, u, y):
    a = K[u, y]
    b = a @ rho @ a.conj().T
    p = np.trace(b).real
    return b / p, p


def main():
    K = gates()
    axes = directions()
    # A proper order-three turn cycles Cartesian coordinates in this frame.
    r = np.argmax(axes[:, [1, 2, 0]] @ axes.T, axis=1)
    assert np.max(abs(axes[r] - axes[:, [1, 2, 0]])) < 1e-12
    scores = []
    M = {j: reduce(K, j)[0] for j in (1, 2)}
    # Finite conditional prediction independently of trial frequencies.
    tests = []
    for j in (1, 2):
        for hi in (0, 1):
            state = sector(j, hi)[2]
            for y in (0, 1):
                A = np.array(
                    [
                        [mark(K, mark(K, state, u, y)[0], v, 1)[1] for v in range(12)]
                        for u in range(12)
                    ]
                )
                bydot = {}
                for x in np.unique(np.round(axes @ axes.T, 7)):
                    group = A[np.isclose(axes @ axes.T, x)]
                    assert np.ptp(group) < 2e-12
                    bydot[str(x)] = group.mean()
                tests.append(dict(j=j, high=hi, answer=y, probability=bydot))
    for index, (j, hi, seq) in enumerate(read()):
        state = turned = cut = sector(j, hi)[2]
        b = np.eye(2)[hi]
        last = None
        twist = index % 3
        turn = np.arange(12)
        for _ in range(twist):
            turn = r[turn]
        chart = np.arange(12)
        for h, u, y in seq:
            changed = last is not None and h != last[0]
            if changed:
                chart = r[chart]
            state, p = mark(K, state, u, y)
            turned, other = mark(K, turned, turn[u], y)
            cut, broken = mark(K, cut, chart[u], y)
            # Price prior just BEFORE the preceding answer, retaining only
            # its measured direction. All older directions marginalized.
            if last is None:
                short = p
            else:
                _, old, prev, prior = last
                mix = sum(prior[t] * sector(j, t)[2] for t in (0, 1))
                short = mark(K, mark(K, mix, old, prev)[0], u, y)[1]
            last = (h, u, y, b)
            b = b @ M[j][y]
            price = b.sum()
            b = b / price
            scores.append(
                (
                    h,
                    changed,
                    np.log(p / price),
                    np.log(p / short),
                    np.log(p / broken),
                    abs(p - other),
                )
            )
    scores = np.array(scores)
    assert np.max(scores[:, -1]) < 1e-10
    groups = {}
    for label, t in [
        ("shared", scores),
        ("zero", scores[scores[:, 0] == 0]),
        ("first_after_move", scores[scores[:, 1] == 1]),
    ]:
        groups[label] = dict(
            count=len(t),
            vs_prices=t[:, 2].sum(),
            vs_previous_axis=t[:, 3].sum(),
            vs_turn_at_each_move=t[:, 4].sum(),
            max_whole_rotation_error=t[:, 5].max(),
        )
    print(groups, tests[:2])
    HERE.joinpath("axes.json").write_text(
        json.dumps(dict(tests=tests, groups=groups), indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
