"""Independent eligible-bit recount and numerical likelihood-bound checks."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from math import lgamma, log

from .mixture import sharp_interval, slope_interval
from .read import HOMES, TARGET, unpack, HERE, save


def eligible():
    # One label per hand. Certified D is lost on a non-4 single detector answer.
    c = Counter()
    raw = gzip.decompress(TARGET.read_bytes())
    for _, rows, _ in unpack(raw):
        upper = [False] + [True] * 19
        signs = {0, 1}
        for k, index, choice, mask, status, prices, final, *tags in rows:
            participants = HOMES[k][index]
            for j, i in enumerate(participants):
                if upper[i]:
                    c[prices[j], (mask >> j) & 1] += 1
            if len(tags) == 2:
                (old,) = signs.intersection(participants)
                (new,) = set(participants) - signs
                signs.remove(old)
                signs.add(new)
                upper[new], upper[old] = upper[old], tags[-1] == 4
        assert signs == {0, 1} and upper[1] and not upper[0]
    primary = json.loads((TARGET.parent / "analysis.json").read_text())
    assert primary["sha256"] == sha256(raw).hexdigest()
    for price, yes, no in primary["upper_price_ready_wait"]:
        assert c[int(2 * price), 1] == yes and c[int(2 * price), 0] == no
    return c


def check():
    c = eligible()
    for y, w in [(0, 4), (4, 0), (1, 1), (c[6, 1], c[6, 0]), (c[7, 1], c[7, 0])]:
        log_mix = (
            lgamma(y + 0.5) + lgamma(w + 0.5) - 2 * lgamma(0.5) - lgamma(y + w + 1)
        )
        for p in sharp_interval(y, w):
            if p in (0, 1):
                continue
            boundary = log_mix - y * log(p) - w * log(1 - p)
            assert abs(boundary - log(200) - 1e-6) < 5e-8
    return slope_interval(c)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    report = check()
    save(HERE / "slope.json", report)
    print(report)
