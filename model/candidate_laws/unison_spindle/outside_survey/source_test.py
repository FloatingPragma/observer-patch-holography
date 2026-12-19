"""Use an inside count to predict a separate outside count when the inside can change."""

import json

import numpy as np
from scipy.special import comb

from .read import HERE, C, WORDS, conditional

# Further exploratory comparisons. Include the earlier tests and all histories.
CUT = float(np.log(200 * 64 / 0.01))


def count_law(j, c):
    """Number of mismatches in j unrestricted and 4-j held comparisons."""
    h = (1 - c) / 2
    a = np.arange(j + 1)
    b = np.arange(5 - j)
    return np.convolve(
        comb(j, a) / 2**j, comb(4 - j, b) * h**b * (1 - h) ** (4 - j - b)
    )


def calculate(hist, c):
    answer = dict(
        n=0,
        words=0.0,
        counts=0.0,
        yes=0,
        expected=0.0,
        variance=0.0,
        small=[],
        large=[],
    )
    for g in (1, 2):
        p = 4**g / (1 + 4**g)
        pair = conditional(g, c)
        cnt = np.stack([count_law(j, c) for j in (2 - g, 2 + g)])
        lump = (WORDS < 0).sum(1)[:, None] == np.arange(5)
        np.testing.assert_allclose(cnt, pair @ lump, atol=1.0e-14, rtol=0)
        n = hist[g] @ lump
        for name, a, obs in (("words", pair, hist[g]), ("counts", cnt, n)):
            fixed = np.array([1 - p, p]) @ a
            measured = obs > 0
            if (a[measured] <= 0).any():
                raise ValueError("unreachable answers")
            answer[name] += float(
                obs[measured]
                @ np.log(a[measured] / np.broadcast_to(fixed, a.shape)[measured])
            )
        answer["n"] += int(n.sum())
        for i, z in enumerate(("small", "large")):
            j = 2 + (2 * i - 1) * g
            total = int(n[i].sum())
            y = int(n[i] @ np.arange(5))
            mean = total * (4 - (4 - j) * c) / 2
            v = total * (4 - (4 - j) * c**2) / 4
            answer["yes"] += y
            answer["expected"] += mean
            answer["variance"] += v
            answer[z].append([total, y])
    return answer


def run():
    saved = json.loads((HERE / "read.json").read_bytes())
    return {
        k: {
            name: calculate(np.array(hist), 1.0 if name == "contrast" else C)
            for name, hist in r["hist"].items()
        }
        for k, r in (saved["panels"] | saved["cases"]).items()
    }


if __name__ == "__main__":
    out = run()
    (HERE / "source.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
