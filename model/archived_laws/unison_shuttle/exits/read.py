"""First departures from isolated homes. Use only delivered observations."""

import json
from pathlib import Path
import numpy as np
from scipy.stats import binom

from ...chime import sphere
from ...unison_loom import balance


HERE = Path(__file__).parent
SIGNS = {"all": 0, "vacancy": -1, "double": 1}


def isolated(info, tape, adaptive):
    """Find radius-two isolation before each pass. Read only first departures."""
    T, n = info["passes"], len(info["faces"])
    if T < 2:
        raise ValueError("no second pass")
    peers = np.asarray(info["partners"])
    edge, orientation = balance.endpoints(info)
    words = sphere._codes(info).reshape(n, T, 3).transpose(1, 0, 2).astype(int)
    loads = words[:-1, :, -1] // 3 % 3
    np.testing.assert_array_equal(loads, words[1:, :, 0] // 27)
    active = loads != 1
    near = active[:, peers].sum(2)
    isolated = active & (near == 0) & (near[:, peers] == 1).all(axis=2)
    t, i = np.nonzero(isolated)
    t += 1
    q = loads[t - 1, i] - 1
    lab = tape["lab"][t, i]
    order = (lab[:, :, None] == peers[i, None, :]).argmax(axis=2)
    np.testing.assert_array_equal(
        np.sort(order, axis=1), np.broadcast_to(np.arange(3), order.shape)
    )
    slots = edge[i[:, None], order]
    cc = orientation[i[:, None], order] * q[:, None]
    previous = cc * tape["close"][t[:, None] - 1, slots]
    current = cc * (tape["lo"][t[:, None], slots] + tape["hi"][t[:, None], slots]) / 2
    if adaptive:
        np.testing.assert_array_equal(
            order,
            np.argsort(
                -q[:, None] * orientation[i] * tape["close"][t[:, None] - 1, edge[i]],
                axis=1,
                kind="stable",
            ),
        )
    word = words[t, i]
    eligible = word // 9 % 3 == 1
    moved = word // 3 % 3 == 1
    positive = previous > 0.5
    count = positive.sum(1)
    rank = np.where(moved, np.arange(1, 4), 4).min(1)
    if adaptive:
        # A positive spoke has no earlier appointment at the partner.
        left, right = np.nonzero(positive)
        np.testing.assert_array_equal(
            tape["lab"][t[left], lab[left, right], 0], i[left]
        )
        assert np.all(eligible[positive])
        assert np.all(word[left, right] // 27 == 1 + q[left] * (right < rank[left]))
    return dict(
        t=t,
        home=i,
        q=q,
        slot=slots[:, 0],
        side=cc[:, 0],
        k=count,
        rank=np.where(rank <= count, rank, 0),
        eligible=eligible[:, 0],
        depart=eligible[:, 0] & moved[:, 0],
        opened=current[:, 0] - current[:, 1:].mean(axis=1),
        earlier=previous[:, 0] - previous[:, 1:].mean(axis=1),
    )


def summary(rows, adaptive):
    def one(sign):
        keep = rows["q"] == sign if sign else np.ones(len(rows["q"]), bool)
        hit = keep & rows["depart"]
        n = int(hit.sum())
        out = dict(
            starts=int(keep.sum()),
            single=int((keep & rows["eligible"]).sum()),
            moves=n,
            earlier=float(rows["earlier"][hit].sum()),
            opened=float(rows["opened"][hit].sum()),
        )
        if n:
            out.update(
                earlier_mean=out["earlier"] / n,
                opening_mean=out["opened"] / n,
                se=np.sqrt(4.5 / n),
                z=out["opened"] / np.sqrt(n * 4.5),
            )
        if adaptive:
            table = np.zeros((4, 4), dtype=int)
            np.add.at(table, (rows["k"][keep], rows["rank"][keep]), 1)
            na, nb = table[2:, 1:3].sum(0)
            out["prefix"] = table.tolist()
            out["log_equal"] = float(na * np.log(4 / 3) + nb * np.log(2 / 3))
        return out

    return {k: one(q) for k, q in SIGNS.items()}


def second(info, tape, star):
    D, _ = balance.design(info)
    J = balance.loops(info, D).sum(axis=1)
    if np.any(D @ J) or np.any(~np.isin(J, (-2, 0, 2))):
        raise ValueError("unexpected circulation")
    tag = star["t"] == 1
    data = {k: v[tag] for k, v in star.items()}
    data.update(
        J=J,
        mean=(tape["lo"][1] + tape["hi"][1]) / 2,
        first=tape["close"][0],
        ordering=(tape["lo"][1] > tape["hi"][1]),
    )
    return data


def reversal(cases):
    sh = [cases["shuttle", s] for s in ("plus", "minus")]
    st = [cases["spindle", s] for s in ("plus", "minus")]
    a, b = sh
    for item in [b, *st]:
        for k in ("J", "home", "ordering", "q"):
            np.testing.assert_array_equal(a[k], item[k])
    for plus, minus in (sh, st):
        for m in ("first", "mean"):
            np.testing.assert_allclose(
                plus[m] - minus[m], 2 * a["J"], rtol=0, atol=2.0e-13
            )
    keep = (a["k"] > 0) & (b["k"] > 0)
    np.testing.assert_array_equal(st[0]["slot"], st[1]["slot"])
    np.testing.assert_array_equal(st[0]["depart"], st[1]["depart"])

    def coeff(x):
        return (x["side"] * x["J"][x["slot"]] / 2).astype(int)

    def observed(x, y):
        return int(((coeff(x) * x["depart"] - coeff(y) * y["depart"])[keep]).sum())

    equal = keep & (a["slot"] == b["slot"])
    np.testing.assert_array_equal(a["depart"][equal], b["depart"][equal])
    change = keep & ~equal
    high, low = coeff(a)[change], coeff(b)[change]
    if np.any(high <= low):
        raise ValueError("winner failed monotone shift")
    return dict(
        starts=len(keep),
        both=int(keep.sum()),
        different=int(change.sum()),
        positive=int((high == 1).sum()),
        negative=int((low == -1).sum()),
        shuttle=observed(a, b),
        spindle=observed(*st),
    )


def combine(items):
    sums = {k: sum(x[k] for x in items) for k in items[0]}
    n = sums["positive"] + sums["negative"]
    z = sums["shuttle"]
    if not 0 <= z <= n:
        raise ValueError("invalid pulse total")
    return dict(
        **sums,
        attempts=n,
        expected=n / 2,
        se=np.sqrt(n) / 2,
        tail=float(min(1, 2 * binom.cdf(min(z, n - z), n, 0.5))),
    )


def run(cases):
    collected = {k: [] for k in ["spindle", "shuttle"]}
    quiet = {}
    pulses = {}
    for key, info, tape in cases:
        law, name, setting = key.split("/")
        adaptive = law == "shuttle"
        star = isolated(info, tape, adaptive)
        if setting == "quiet":
            quiet[key] = summary(star, adaptive)
            collected[law].append(star)
        else:
            pulses.setdefault(name, {})[law, setting] = second(info, tape, star)
    paired = {key: reversal(rows) for key, rows in pulses.items()}
    merged = {
        k: summary(
            {m: np.concatenate([x[m] for x in rows]) for m in rows[0]}, k == "shuttle"
        )
        for k, rows in collected.items()
    }
    if len(quiet) != 16 or len(paired) != 8:
        raise ValueError("incomplete sample")
    return dict(
        quiet=quiet,
        pooled=merged,
        reversed=paired,
        pulse=combine(list(paired.values())),
    )


if __name__ == "__main__":
    from ..records import cases

    out = run(cases())
    (HERE / "scores.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    print(out["pooled"])
    print(out["pulse"])
