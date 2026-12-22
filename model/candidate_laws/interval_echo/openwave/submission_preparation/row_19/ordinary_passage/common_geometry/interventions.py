"""Add ordinary writes and read independent stopped-energy and boundary-crossing pointers."""

import argparse
import numpy as np

from model.executable_model import federation
from .. import flight
from ..contacts import instruments
from ..measure import draw
from . import balls
from .acquire import (
    HERE,
    SOURCE,
    binomial,
    ordinary,
    publications,
    store_or_check,
    survey_readers,
)
from .readers import crossing


def boundary_clicks(rng, count, all_edges, open_edges, distances, volume):
    """Choose one addressed seam. Enrol its endpoints in the tied shell without replacement."""
    radius = sorted(distances)[volume - 1]
    shell = np.count_nonzero(distances == radius)
    take = volume - np.count_nonzero(distances < radius)
    open_set = set(map(tuple, open_edges))
    chosen = draw(rng, count, np.ones(len(all_edges)) / len(all_edges))
    grouped = {}
    for edge, n in zip(all_edges, chosen, strict=True):
        if tuple(edge) in open_set:
            kind = tuple(sorted(int(np.sign(distances[p] - radius)) for p in edge))
            grouped[kind] = grouped.get(kind, 0) + n
    clicks = grouped.get((-1, 1), 0)
    clicks += binomial(rng, grouped.get((-1, 0), 0), 1 - take / shell)
    clicks += binomial(rng, grouped.get((0, 1), 0), take / shell)
    both = grouped.get((0, 0), 0)
    if both:
        assert shell > 1
        first = binomial(rng, both, take / shell)
        clicks += binomial(rng, first, (shell - take) / (shell - 1))
        clicks += binomial(rng, both - first, take / (shell - 1))
    return int(clicks)


def run():
    seed = 19312845
    rng = np.random.default_rng(seed)
    pulse, _ = ordinary.transport.source.native_apparatus()
    _, _, _, spectra, _ = instruments(8)
    energies = [np.convolve(spectra[3 * i], spectra[3 * j]) for i, j in balls.MASKS]
    out = dict(seed=seed, starts=SOURCE, boards={})
    for level in (0, 1):
        car = federation(level)
        sites, _, _ = flight.layout(car)
        audit, observed = survey_readers(level, rng, crossing(8))
        board = balls.maps(car, sites, observed)
        arms = {}
        for arm in ("dense", "sparse", "ordinary_left", "ordinary_right"):
            pub = publications(
                rng, pulse, "dense" if arm == "dense" else "sparse", SOURCE
            )
            paid = np.zeros(4, dtype=np.int64)
            additions = 0
            for n, (i, j) in zip(np.sum(pub, axis=0), balls.MASKS, strict=True):
                left = i or arm == "ordinary_left"
                right = j or arm == "ordinary_right"
                additions += n * (int(left) - i + int(right) - j)
                paid[2 * int(left) + int(right)] += n
            # Costs read after installation, with the two mobile write loads evacuated.
            spectrum = sum(draw(rng, n, e) for n, e in zip(paid, energies, strict=True))
            boundaries = {}
            for v in (44, 48):
                clicks = sum(
                    boundary_clicks(rng, n, car.seams, es, ds[0], v)
                    for n, (es, ds) in zip(paid, board, strict=True)
                )
                boundaries[str(v)] = clicks
            arms[arm] = dict(
                by_delay=pub,
                installed=paid.tolist(),
                additional_writes=int(additions),
                energy_counts=spectrum.tolist(),
                boundary_clicks=boundaries,
            )
        # Independent reference areas for the two scalar receivers. The pointer data above never
        # sample these mean areas. Its two shell-membership bits select a literal crossing seam.
        reference = {
            str(v): [str(balls.individual_cut(es, ds[0], v)) for es, ds in board]
            for v in (44, 48)
        }
        for _, ds in board:
            for volume in (44, 48):
                assert sorted(ds[0])[volume - 1] > max(ds[0][np.array(sites).ravel()])
        out["boards"][str(level)] = dict(
            centre=0,
            scouts=audit,
            seam_count=len(car.seams),
            areas=reference,
            banks=arms,
        )
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    store_or_check(HERE / "interventions.json", run(), args.write)
    print(
        "Verified physical write additions, parked energies and sampled fixed-volume boundary links."
    )
