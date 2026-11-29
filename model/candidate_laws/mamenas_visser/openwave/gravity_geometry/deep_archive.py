"""The longer eight-shot archive, including correlations at distinct physical endpoints."""

import json
import numpy as np
from common import USB, archive_json, digest, result


def joint(a, b):
    return np.bincount((2 * a + b).ravel(), minlength=4).reshape(2, 2)


def product(p):
    return np.outer(p.sum(axis=1), p.sum(axis=0))


def run():
    files = json.loads((USB / "manifest.json").read_text())["files"]
    edges = archive_json("protocol.json")["internal_seams"]
    archive = {}
    for stock in ("deep", "haar"):
        ref = None
        for level in (0, 2):
            for arm in (
                ("native", "pinch", "blank") if stock == "deep" else ("native", "pinch")
            ):
                path = USB / f"L{level}.{stock}.{arm}.npz"
                assert digest(path) == files[path.name]["sha256"]
                with np.load(path) as data:
                    word = data["words"]
                    masks = data["polarization_click_words"]
                # The primary heralded words in these files are the exact sector bits.
                labels = (word[:, None] >> np.arange(12)) & 1
                strata = []
                for p0, q0 in edges:
                    for p, q in ((p0, q0), (q0, p0)):
                        types = 2 * labels[:, p] + labels[:, q]
                        for pair in range(4):
                            ids = np.flatnonzero(types == pair)
                            if len(ids):
                                strata.append((p, q, ids))
                cases = []
                for i, (aa, bb) in enumerate(masks):
                    a = (aa[:, None] >> np.arange(12)) & 1
                    b = (bb[:, None] >> np.arange(12)) & 1
                    counts = joint(a, b)
                    p = counts / counts.sum()
                    if arm == "native" and level == 0 and i == 0:
                        assert np.min(p) > 0
                        ref = np.log(product(p) / p)
                    total = 0.0
                    different = np.zeros((2, 2), np.int64)
                    for left, right, ids in strata:
                        c = joint(a[ids, left], b[ids, right])
                        different += c
                        total += c[1, 1] - c[1, :].sum() * c[:, 1].sum() / len(ids)
                    cases.append(
                        dict(
                            sweep=i + 1,
                            same_port_counts=counts.tolist(),
                            independent_minus_common_at_reference=float(
                                ((product(p) - p) * ref).sum()
                            ),
                            same_port_covariance=float(p[1, 1] - product(p)[1, 1]),
                            distinct_port_counts=different.tolist(),
                            distinct_conditional_covariance=float(
                                total / different.sum()
                            ),
                        )
                    )
                archive[path.name] = cases
    return dict(
        comparisons=archive,
        reference="First aligned or Haar native cut at L0, held within each preparation family.",
        distinct_pairing="Every ordered internal seam, stratified by port labels and both heralded sectors. Independent pairing uses all pairs across cells within that stratum. Values are descriptive finite-archive statistics.",
    )


if __name__ == "__main__":
    result("long-archive", run())
