"""Additional checks proposed after seeing the primary table."""

import json
from itertools import groupby

import numpy as np

from ..seat_clock import pulse
from . import receipt, read


def changes(words, labels, t, b, a):
    """Read B's other contacts strictly between the two shared comparisons."""
    gap = []
    for s in [t, t + 1]:
        idx = list(labels[s, b]).index(a)
        for slot in range(idx + 1, 3) if s == t else range(idx):
            code = int(words[s, b, slot])
            gap.append([s + 1, int(labels[s, b, slot]), code // 27, code // 3 % 3])
    return gap


def remote(words, labels, gate):
    """A alone puts a lower bound on B's other changes. Then compare at seal."""
    # Rows are changes proved, columns are changes seen in the sealed report.
    table = [[0] * 5 for _ in range(3)]
    home_zero = []
    local_returns = [0] * 5
    consecutive = [0] * 5
    for (t, a, b, q), (prior, *_) in zip(
        receipt.departures(words, labels), gate, strict=True
    ):
        local_code = int(words[t + 1, a, list(labels[t + 1, a]).index(b)])
        delta = (local_code // 9 % 3) - (1 + q)
        gap = changes(words, labels, t, b, a)
        if sum(after - before for _, _, before, after in gap) != delta:
            raise ValueError("uncorroborated remote change")
        moves = sum(before != after for _, _, before, after in gap)
        if abs(delta) > moves:
            raise ValueError("local lower bound failed")
        table[abs(delta)][moves] += 1
        if (
            local_code // 27 == 1
            and local_code // 9 % 3 == 1 + q
            and local_code // 3 % 3 == 1 + q
        ):
            local_returns[len(gap)] += 1
            if labels[t, a, -1] == b and labels[t + 1, a, 0] == b:
                consecutive[len(gap)] += 1
        if a == 0:
            home_zero.append(
                dict(t=t + 1, b=b, q=q, low=bool(q * prior < 0.5), delta=delta, gap=gap)
            )
    return dict(
        lower_bound_by_true_changes=table,
        zero=home_zero,
        returns_by_peer_gap=local_returns,
        consecutive_returns_by_peer_gap=consecutive,
    )


def oracle(cases):
    """Minimum training errors over all single cuts of the one available seam."""
    err = sum(r["k"] > 0 for r in cases)
    best = err

    def key(r):
        return r["signed_ba"]

    for _, block in groupby(sorted(cases, key=key), key):
        err += sum(-1 if r["k"] else 1 for r in block)
        best = min(best, err)
    return best


def contrast(rows):
    """Can a sender improve on fitting one threshold to every remote answer?"""
    return dict(
        best_seam_only=oracle(rows),
        sign_or_absence=sum(
            (r["baseline"] or r["absent"]) != bool(r["k"]) for r in rows
        ),
    )


def ordinary(h, tape, signs, words, m, cases):
    """The archived arm 00 is a cross-check of the same history."""
    path = pulse.ROOT / "manifest.json"
    if (
        pulse.s.digest(path)
        != "77455a89aac3bff84e862afc90d8d2196e4ccec6fd6f252cc58dce9da6e81240"
    ):
        raise ValueError("different pulse receipt")
    item = json.loads(path.read_bytes())["cases"]["00"]
    file = pulse.ROOT / "00.npz"
    if item["receipt"] != json.loads(receipt.packet.s.HOLD.read_bytes())["cases"][
        "1973001"
    ] or item["file"] != pulse.s.digest(file):
        raise ValueError("different reference history")
    lab = tape["lab"]
    with np.load(file, allow_pickle=False) as arm:
        n = len(lab)
        for k, original in [
            ("order", lab[:, 0]),
            ("words", words[:, 0]),
            ("sign", signs[:, 0]),
        ]:
            np.testing.assert_array_equal(arm[k][:n], original)
        np.testing.assert_array_equal(arm["source_order"], lab[20, 543])
        np.testing.assert_array_equal(arm["source_words"], words[20, 543])
        edges = receipt.memory.chart(h)[2][0]
        for (t, a, b, q), (prior, seam, *_) in zip(
            receipt.departures(words, lab), m, strict=True
        ):
            if a == 0:
                edge = edges[h["neighbors"][0].index(b)]
                idx = sorted(edges).index(edge)
                np.testing.assert_equal(arm["close"][t - 1, idx], prior)
                if q * prior < 0.5:
                    np.testing.assert_equal(arm["close"][t, idx], seam)
    (event,) = [r for r in cases if (r["a"], r["b"], r["t"]) == (543, 540, 21)]
    return dict(
        event=event,
        gap=changes(words, lab, 20, 540, 543),
        launch=int(words[20, 543, -1]),
        peer_words=[int(words[20, 540, -1]), int(words[21, 540, 0])],
    )


def audit(key):
    h, tape, signs, words = receipt.prefix(key)
    m = read.meters(key)
    cases = read.validate(h, words, tape["lab"], m)
    return dict(
        pulse00=ordinary(h, tape, signs, words, m, cases) if key == "1973001" else None,
        all_departures=remote(words, tape["lab"], m),
        all=contrast(cases),
        certified=contrast([r for r in cases if r["certified"]]),
    )


if __name__ == "__main__":
    print(json.dumps({k: audit(k) for k in read.HASH}, indent=2))
