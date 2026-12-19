"""Verify all electric contrasts at receiver 1279 from the higher-address words."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix

from ...chime import memory, sphere
from . import surveys

HERE = Path(__file__).parent


def geometry(info):
    ends, _, slots, _ = memory.chart(info)
    owners = np.argsort(slots.ravel(), kind="stable").reshape(-1, 2) // 3
    assert (owners[:, 0] < owners[:, 1]).all()
    # Orient each edge as it occurs in its lower triangle. Reversing
    # any whole ring leaves the products of two signs unchanged.
    rank = np.argsort(slots.ravel(), kind="stable")[::2] % 3
    x = np.array(info["faces"])[owners[:, 0], rank]
    signs = np.where(ends == x[:, None], 1.0, -1.0)
    C = csr_matrix((signs.ravel(), ends.ravel(), np.arange(len(ends) + 1) * 2))
    L = -(C.multiply(6 / np.bincount(ends.ravel())) @ C.T).tocsr()
    return owners, ends, L


def records(info, tape, owners):
    n = info["passes"]
    words = sphere._codes(info).reshape(-1, n, 3).transpose(1, 0, 2)
    lo, hi = owners.T
    f = np.empty((n, len(lo)), dtype=np.int8)
    occur = np.empty_like(f)
    for t in range(n):
        lab = tape["lab"][t]
        idx = np.argmax(lab[hi] == lo[:, None], axis=1)
        high = words[t, hi, idx].astype(int)
        f[t] = high // 27 - high // 3 % 3
        last = (idx == 2) & (lab[lo, -1] == hi)
        opposite = 2 * (high % 3) - high // 9 % 3 - high // 27
        assert (abs(opposite) <= 1).all()
        occur[t] = last * opposite
    occur[0] = 0
    return f, occur


def compare(entries, row, skip, h, writes):
    times, signed, uses = map(np.asarray, zip(*entries, strict=True))
    complete = times + h + 1 < writes
    assert row["eligible"] == len(entries)
    assert row["complete"] == int(complete.sum())
    assert row["target_uses"] == int(uses[complete].sum())
    assert row["tested"] == int(np.sum(complete & (uses > 0)))
    a = np.bincount(times[complete], signed[complete], minlength=writes)
    b = np.bincount(times[complete], signed[complete] ** 2, minlength=writes)
    rates = 0.5 ** np.arange(1, 10)
    rates = np.r_[rates, -rates]
    logs = np.outer(a, rates) - np.outer(b, rates**2 / 2)
    if h:
        logs = np.log((1 + 15 * np.exp(logs)) / 16)
        logs[times[~complete]] = -np.log(16)
    subtotal = np.asarray([logs[j::skip].sum(0) for j in range(skip)])
    peak = subtotal.max()
    value = peak + np.log(np.mean(np.exp(subtotal - peak)))
    err = np.array([row["signed_sum"], row["squares"], row["log_e"]]) - [
        a.sum(),
        b.sum(),
        value,
    ]
    np.testing.assert_allclose(err, 0, atol=1e-8)
    return max(abs(err))


def verify(info, tape, rows):
    owners, ends, L = geometry(info)
    f, selected = records(info, tape, owners)
    n = len(f)
    y = (tape["lo"] + tape["hi"]) / 2
    histories = {k: [] for k in rows}
    specs = {"direct": 0, "same": 0, "next": 1, "remote": 1, "four": 4, "eight": 8}
    for t in np.flatnonzero(np.any(selected, axis=1)):
        choices = np.flatnonzero(selected[t])
        blocked = np.zeros(len(info["faces"]), bool)
        blocked[owners[choices]] = True
        local = np.zeros(ends.max() + 1, bool)
        local[ends[choices]] = True
        for e in choices:
            sign = selected[t, e]
            ans = (y[t + 1, e] - y[t, e]) * sign / 2.45
            histories["direct"].append((t, ans, 1))
            cut = slice(L.indptr[e], L.indptr[e + 1])
            near = L.indices[cut]
            keep = ~blocked[owners[near]].any(1)
            near, coeff = near[keep], L.data[cut][keep] * sign / 6
            far = (near + len(ends) // 2) % len(ends)
            ok = ~(blocked[owners[far]].any(1) | local[ends[far]].any(1))
            for k in ("same", "next", "remote", "four", "eight"):
                h = specs[k]
                i, j = t + (h > 0), t + h + 1
                tar, w = (far[ok], coeff[ok]) if k == "remote" else (near, coeff)
                val = 0
                if j < n:
                    val = w @ (y[j, tar] - y[i, tar] - f[i:j, tar].sum(0))
                histories[k].append((t, val, len(tar)))
    return max(
        compare(histories[k], rows[k], 1 if h < 4 else h + 1, h, n)
        for k, h in specs.items()
    )


def run(*roots):
    result = json.loads((HERE / "electric.json").read_bytes())
    marker = b"<!-- End of fixed comparison -->\n"
    plan = (HERE / "ELECTRIC.md").read_bytes().split(marker)[0] + marker
    assert result["plan"] == sha256(plan).hexdigest()
    assert result["threshold"] == 2400
    for k, root in zip(("717002", "818010", "919006", "1020040"), roots, strict=True):
        info, tape, digest = surveys.open_survey(root, 1279)
        assert digest == result[k]["manifest"]
        assert result[k]["writes"] == info["passes"]
        err = verify(info, tape, result[k]["tests"])
        print(k, "six tests at 1279, maximum absolute difference", err, flush=True)


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
