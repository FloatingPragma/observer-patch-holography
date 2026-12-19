"""Matched exterior readings on different encounters of one delivered history."""

from concurrent.futures import ProcessPoolExecutor
import json

import numpy as np

from . import read


def panel(g, f, words):
    out = np.zeros((3, 2, 16), int)
    # Probability evaluation for the central location uses its own lookup.
    np.add.at(out, (g, f, words), 1)
    counts = np.zeros((3, 2, 16, 16), int)
    pairs = []
    for gap in range(3):
        ids = np.flatnonzero(g == gap)
        x = ids[: len(ids) // 2 * 2].reshape(-1, 2)
        pairs.extend(x.tolist())
        a, b = x.T
        np.add.at(counts, (g[a], f[a], words[a], words[b]), 1)
    if not len(pairs):
        return out, counts
    i, j = np.array(pairs).T
    assert len(set(i) & set(j)) == 0 and np.array_equal(g[i], g[j])
    return out, counts


def tables(info, tape):
    fields, d, h, key, count = read.packet(info, tape)
    _, _, _, rows = read.source.collect(info, tape)
    t, e = rows["t"], rows["e"]
    # One-sided disclosure made only after fixing the outside selection.
    sign = rows["q"] * np.where(rows["g"] < 0, -1, 1)
    f = (sign * (tape["lo"][t, e] - tape["close"][t - 1, e]) > 0).astype(int)
    assert np.array_equal(f, (np.where(rows["g"] < 0, -1, 1) * rows["z"] > 0))
    results = {}
    for name, answer in (("outside", d), ("contrast", d - h), ("blank", d + h)):
        g, words = read.observe(fields, answer)
        results[name] = panel(g, f, words)
    inner = np.zeros((3, 2, 2), int)
    np.add.at(inner, (g, f, key.astype(int)), 1)
    return inner, results


def compare(hist, c=None, *, count_only=False):
    total = dict(n=int(hist.sum()), gain=0.0, reverse=0.0)
    for g, cells in enumerate(hist):
        q = 4**g / (1 + 4**g)
        law = np.eye(2) if c is None else read.conditional(g, c)
        if count_only:
            by_count = (read.WORDS < 0).sum(1)[:, None] == np.arange(5)
            law = law @ by_count
            cells = cells @ by_count
        base = np.array([1 - q, q]) @ law
        for j, n in enumerate(cells):
            weights = np.array([1 - q, q]) * (
                1 + read.C * (2 * j - 1) * np.array([-1, 1])
            )
            flipped = np.array([1 - q, q]) * (
                1 - read.C * (2 * j - 1) * np.array([-1, 1])
            )
            pred = (weights / weights.sum()) @ law
            rival = (flipped / flipped.sum()) @ law
            ok = n > 0
            if np.any(pred[ok] <= 0):
                raise ValueError("impossible target")
            total["gain"] += float(n[ok] @ np.log(pred[ok] / base[ok]))
            total["reverse"] += float(n[ok] @ np.log(pred[ok] / rival[ok]))
    return total


def matched(matrix, c):
    disagree = (read.WORDS < 0).sum(1)
    hits = matrix.sum(3) * disagree + matrix.sum(2) * (4 - disagree)
    counts = matrix @ (disagree[:, None] == np.arange(5))

    scores = compare(counts.sum(-1), c)
    # Count the mean agreement in the reference and disagreement on the primary.
    y = ((read.WORDS < 0).sum(1)[:, None] + 4 - np.arange(5)[None, :]) / 8
    results = []
    for g, cells in enumerate(counts):
        q = 4**g / (1 + 4**g)
        law = read.conditional(g, c)
        base = np.array([1 - q, q]) @ law
        ref = np.bincount((read.WORDS < 0).sum(1), weights=base, minlength=5)
        for j, n in enumerate(cells):
            w = np.array([1 - q, q]) * (1 + read.C * (2 * j - 1) * np.array([-1, 1]))
            p = w[1] / w.sum()
            target = 0.5 + c * g * (p - q) / 8
            joint = ((w / w.sum()) @ law)[:, None] * ref[None, :]
            np.testing.assert_allclose((joint * y).sum(), target, atol=1e-14, rtol=0)
            results.append(
                dict(
                    g=g,
                    plus=j,
                    n=int(n.sum()),
                    sum=float((n * y).sum()),
                    mean=target,
                    variance=float((joint * (y - target) ** 2).sum()),
                )
            )
    scores["groups"] = results
    scores["hits_by_word"] = hits.tolist()
    assert 8 * sum(r["sum"] for r in results) == hits.sum()
    return scores


def summarize(inner, data):
    result = {"location": compare(inner)}
    for k, (hist, pairs) in data.items():
        c = 1.0 if k == "contrast" else read.C
        selected = hist.copy()
        selected[0] = 0
        result[k] = dict(
            all_rows=compare(hist, c),
            paired=matched(pairs, c),
            varying=compare(selected, c),
            count_only=compare(selected, c, count_only=True),
        )
    return result


def one(job):
    pin, info, tape = read.source.extract(job)
    return job[1], pin, tables(info, tape)


def run(data, extra, large):
    seen = {}
    pins = {}
    with ProcessPoolExecutor(max_workers=3) as pool:
        for name, pin, item in pool.map(one, read.source.jobs(data, extra, large)):
            if name in seen:
                raise ValueError("duplicate settlement")
            if pin is not None:
                pins[name] = (pin, None)
            seen[name] = item
            print(name, int(item[0].sum()), flush=True)
    read.source.replication.combine(pins, lambda z: len(z))
    old = json.loads((read.HERE / "read.json").read_bytes())
    if seen.keys() != old["cases"].keys():
        raise ValueError("missing settlement")
    panels = {}
    for level in ("L2", "L3"):
        selected = [z for k, z in seen.items() if k.startswith(level)]
        inner = sum(x[0] for x in selected)
        meters = {
            name: tuple(sum(x[1][name][i] for x in selected) for i in range(2))
            for name in selected[0][1]
        }
        panels[level] = summarize(inner, meters)
        assert (
            panels[level]["location"]["n"]
            == old["panels"][level]["data"]["outside"]["n"]
        )
    cases = {k: summarize(*z) for k, z in seen.items()}
    return dict(panels=panels, cases=cases)


if __name__ == "__main__":
    results = run(**vars(read.source.parser().parse_args()))
    (read.HERE / "match.json").write_text(
        json.dumps(results, indent=1, allow_nan=False) + "\n"
    )
