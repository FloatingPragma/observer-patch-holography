"""Bound the reach of an arbitrary cell-local source on the complete archived L6 formation."""

import argparse
import json
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from apparatus import HERE
from formation import mv
from wide_board import material, ball


def census():
    sector, contacts, nb, _ = material()
    a, b = contacts.T
    same = sector[a] == sector[b]
    graph = coo_matrix(
        (np.ones(same.sum(), np.uint8), (a[same], b[same])),
        shape=(len(sector), len(sector)),
    ).tocsr()
    n, labels = connected_components(graph, directed=False)
    axes0, axes1 = mv.port_vectors()
    antipodal = np.all(axes0[:, None] == -axes0[None, :], axis=-1) & np.all(
        axes1[:, None] == -axes1[None, :], axis=-1
    )
    material_contact = same & ~antipodal[a % 12, b % 12]
    active = coo_matrix(
        (
            np.ones(material_contact.sum(), np.uint8),
            (a[material_contact], b[material_contact]),
        ),
        shape=(len(sector), len(sector)),
    ).tocsr()
    live_count, live_label = connected_components(active, directed=False)
    memberships = np.unique(
        live_label.astype(np.int64) * len(nb) + np.arange(len(sector)) // 12
    )
    live_sizes = np.bincount(memberships // len(nb), minlength=live_count)
    largest = int(live_sizes.max())
    keys = np.unique(labels.astype(np.int64) * len(nb) + np.arange(len(labels)) // 12)
    sizes = np.bincount(keys // len(nb), minlength=n)
    seed_components = np.flatnonzero(sizes >= 12)
    # Each exterior ordinary contact can inject into the untouched material
    # only through its adjacent port. Including antipodal contacts here enlarges the bound.
    possible = []
    max_large = 0
    for label in seed_components:
        interior = keys[keys // len(nb) == label] % len(nb)
        neighbor_ports = np.r_[a[labels[b] == label], b[labels[a] == label]]
        origins = np.union1d(interior, neighbor_ports // 12)
        for origin in origins:
            radius = ball(nb, int(origin), len(interior))
            distances = [radius[int(target)] for target in interior]
            max_large = max(max_large, max(distances))
            far = [
                int(target)
                for target, distance in zip(interior, distances, strict=True)
                if distance >= 12
            ]
            if far:
                possible.append([int(origin), min(far)])
    return dict(
        level=6,
        cells=len(nb),
        ports=len(sector),
        components=n,
        connected_components_with_at_least_twelve_cells=len(seed_components),
        maximum_origin_to_target_in_those_components=max_large,
        smaller_component_reach_upper=11,
        possible_pairs=possible,
        excluded_cell_origins=len(nb) - len({x[0] for x in possible}),
        active_component_sizes_histogram=np.bincount(live_sizes).tolist(),
        largest_active_component_cells=largest,
        final_shared_sign_distance_upper=largest + 1,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    actual = census()
    path = HERE / "formation-emitters.json"
    if args.write:
        path.write_text(json.dumps(actual, indent=2) + "\n")
    else:
        assert actual == json.loads(path.read_text())
    print(
        f"Archived level 6: {actual['excluded_cell_origins']} of {actual['cells']} cell-local sources structurally excluded at 12 links."
    )
