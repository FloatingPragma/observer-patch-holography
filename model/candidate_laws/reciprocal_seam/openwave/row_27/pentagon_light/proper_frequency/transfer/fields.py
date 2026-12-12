"""Independent field control from routing the load along the pole rim."""

import json
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from .measure import HERE, SOURCE, Survey, FIXED, receipt


def run():
    prior = json.loads((HERE / "readings.json").read_text())
    s = Survey(4)
    assert receipt(s)["archive_sha256"] == prior["archive_sha256"]
    ch = s.full
    assert SOURCE == prior["source"] == [256, 512, 768, 1024]
    assert set(SOURCE) | {0} == {a for i in ch.curl[0] for a in ch.seams[i]}
    i, j, val = zip(*[(i, j, v) for j, r in enumerate(ch.curl) for i, v in r.items()])
    C = coo_matrix((val, (i, j)), shape=(len(ch.seams), ch.faces), dtype=float).tocsc()
    A = C[:, 1:]
    solve = splu((A.T @ A).tocsc()).solve

    def response(path):
        flow = np.zeros(C.shape[0])
        for a, b, w in path:
            flow[ch.index[tuple(sorted((a, b)))]] += w if a < b else -w
        field = flow - A @ solve(A.T @ flow)
        assert max(abs(C.T @ field)) < 1e-11
        return field

    rim = response([(256, 512, -3), (512, 768, -2), (768, 1024, -1)])
    stars = {}
    for u in [0, 512]:
        star = response([(u, int(b), -1) for b in s.g[u]])
        assert np.count_nonzero(star) == 3 and star @ star == 3
        stars[u] = star
    rows = []
    for row in prior["rows"]:
        u, v = row["edge"]
        support = set(row["places"] + row["edge"] + FIXED)
        assert not support.intersection({512, *s.g[512]})
        k = ch.index[tuple(sorted((u, v)))]
        assert all(a[k] == 0 for a in stars.values())
        e = rim[k] * (1 if u < v else -1)
        rate = -row["step"] * e / 54
        assert abs(rate - row["raw_rate_change"]) < 6e-12
        rows.append(
            dict(
                edge=[u, v],
                rim_shift=round(float(e), 12),
                gap_change=round(float(rate), 12),
                star_shift=0,
                star_at_zero_clear=not support.intersection({0, *s.g[0]}),
            )
        )
    return dict(rim_norm_sq=round(float(rim @ rim), 12), star_norm_sq=3, checks=rows)


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
