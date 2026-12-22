"""Compare two-pair conditional orbital purity when all single-copy sector readings agree."""

import argparse
import gzip

import numpy as np

from . import measure as m


STARTS = 2**22
SEEDS = (474727, 474731)
SERVICES = ("native", "seam", "seam_scrambled", "environment")


def local_signs(pair):
    """Literal two-copy space, ordered A B A' B', with commuting local sign operators."""
    space = np.eye(81).reshape(3, 3, 3, 3, 81)
    sa = space.transpose(2, 1, 0, 3, 4).reshape(81, 81)
    sb = space.transpose(0, 3, 2, 1, 4).reshape(81, 81)
    unit = np.eye(81)
    rho = np.kron(pair, pair)
    return np.array(
        [
            np.trace(rho @ (unit + a * sa) @ (unit + b * sb)).real / 4
            for a in (1, -1)
            for b in (1, -1)
        ]
    )


def source_law(v, edge, gate, kind):
    u = sum(m.law.seam_kraus(edge, np.sqrt(2)))
    rot = np.kron(u, u)
    inactive = m.sector_probs(m.PARITY[0] @ v)
    minus = rot @ m.PARITY[1] @ v
    anti = m.Q[np.ix_(m.SECTOR == 3, m.SECTOR == 3)] / 3
    if kind == "environment":
        active = m.environment_effects(minus)
        selected = anti
    else:
        branch = minus if kind == "native" else gate @ minus
        active = m.sector_probs(branch)
        pair = branch[m.SECTOR == 3]
        if active[3] > 1e-24:
            pure = np.outer(pair, pair.conj()) / active[3]
            np.testing.assert_allclose(3 * anti @ pure, pure, atol=2e-12)
            selected = anti if kind == "seam_scrambled" else pure
        else:
            selected = None
    one = np.r_[inactive, active]
    np.testing.assert_allclose(one.sum(), 1, atol=2e-13)
    # Keep every pair of sign and number bins, including offers with only one qualifying stock.
    both = np.outer(one, one)
    p = both[-1, -1]
    both[-1, -1] = 0
    signs = local_signs(selected) if selected is not None else np.zeros(4)
    if selected is not None:
        ref = (
            [0.5, 1 / 6, 1 / 6, 1 / 6]
            if kind in ("environment", "seam_scrambled")
            else [0.75, 0, 0, 0.25]
        )
        np.testing.assert_allclose(signs, ref, atol=4e-12)
    law = np.r_[both.ravel(), p * signs]
    np.testing.assert_allclose(law.sum(), 1, atol=4e-12)
    return one, np.maximum(0, law) / law.sum()


def acquire():
    rngs = [np.random.default_rng(s) for s in SEEDS]
    edge_gates, _ = m.symmetry.seam_conversions(m.symmetry.rotations())
    samples = {}
    for name, edge, stocks in m.specimens():
        if name == "nine_orbital_standards":
            continue
        single = {}
        banks = {}
        for arm in SERVICES:
            one, trial = source_law(stocks[0], edge, edge_gates[edge], arm)
            single[arm] = one
            banks[arm] = {
                "one_copy": one.round(13).tolist(),
                "draws": [rng.multinomial(STARTS, trial).tolist() for rng in rngs],
            }
        np.testing.assert_allclose(single["seam"], single["seam_scrambled"], atol=3e-13)
        samples[name] = banks
    return {"seeds": SEEDS, "starts": STARTS, "sources": samples}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    data = m.source.encoded(acquire())
    path = m.HERE / "purity_counts.json.gz"
    if options.write:
        path.write_bytes(gzip.compress(data, mtime=0))
    elif gzip.decompress(path.read_bytes()) != data:
        raise ValueError("Two-copy purity outcomes changed")
    print("Reproduced the complete two-copy enrollment and local SWAP comparisons.")
