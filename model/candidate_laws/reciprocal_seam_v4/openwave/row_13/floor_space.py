"""Neutral determinant splits at the fourth-matching minimum of the signed ten."""

import numpy as np

from . import escape as e


def split_rows(w, cuts, number):
    """Floor charge words with exactly number vacancies between neutral pieces."""
    electric = np.sum(cuts.astype(np.int64) ** 2, axis=1)
    middle = (w == 0) & (cuts == 0) & (np.cumsum(w == 1, axis=1) == 3)
    return np.flatnonzero((electric == 12) & (middle.sum(axis=1) == number))


def orbits(w, rows):
    """Even whole-swap eigenvectors supported entirely on the indicated words."""
    index = {tuple(w[i]): int(i) for i in rows}
    for word in sorted(index):
        i = index[word]
        # Two colours in one determinant are odd. A vacancy between the
        # teams prevents the active contact exchanging colours across teams.
        if word[5] == word[6] == 1:
            continue
        mate = word[:5] + (word[6], word[5]) + word[7:]
        if mate == word:
            yield (i,)
        elif mate in index and word < mate:
            yield (i, index[mate])


def additional(w, cuts):
    groups = orbits(w, split_rows(w, cuts, 2))
    return [g for g in groups if tuple(w[g[0], 5:7]) != (0, 0)]


def extra(w, cuts):
    """Twenty extra real orthonormal columns. Tensor each with escape.projection()[1]."""
    out = np.zeros((len(w), 20))
    groups = additional(w, cuts)
    assert len(groups) == 20
    for col, group in enumerate(groups):
        out[list(group), col] = 1 / np.sqrt(len(group))
    return out


def witness(w, rows):
    # CLCC | all orders of the three internal neutral sites | both
    # right motifs | remaining neutral. The first contact costs g.
    result = []
    for i in rows:
        v = tuple(w[i])
        if v[:4] != (1, 5, 1, 1) or v[11] not in (0, 4):
            continue
        if v[7:11] in ((1, 1, 5, 1), (1, 5, 1, 1)):
            result.append(int(i))
    assert len(result) == 6
    return result


def spelling(row):
    return "".join("_C..UL"[k] for k in row)


def evaluate(w, cuts, number):
    rows = split_rows(w, cuts, number)
    groups = list(orbits(w, rows))
    fixed = [g[0] for g in groups if len(g) == 1]
    active = [i for g in groups for i in g]
    assert np.isin(w[active, 5:7], [0, 4]).all()
    central = [i for i in fixed if tuple(w[i, 5:7]) == (0, 0)]
    # S0 either leaves the electric floor or gives -1 within a determinant.
    left = {tuple(w[i, :2]) for i in active}
    assert left <= {(0, 1), (4, 1), (1, 5), (1, 1)}
    equal = witness(w, rows)
    words = {tuple(w[i]) for i in equal}
    for k in (4, 5, 8):
        for word in words:
            mate = word[:k] + word[k : k + 2][::-1] + word[k + 2 :]
            assert mate in words and word[k : k + 2] != (1, 1)
    assert set(equal) <= set(active)
    return dict(
        internal_vacancies=number,
        electric_floor_words=len(rows),
        adjacent_vacancies=sum(
            int(np.diff(np.flatnonzero(w[i] == 0))[0] == 1) for i in rows
        )
        if number == 2
        else 0,
        singletons=len(fixed),
        central=len(central),
        even_pairs=len(groups) - len(fixed),
        fourth_dimension=len(groups),
        next_minimum_gain_in_g=1,
        equal_amplitude_example=[spelling(w[i]) for i in equal],
    )


def read(mounted=False):
    chart = e.m.route(12, mounted)
    assert chart["layers"][3] == [5] and chart["layers"][0] == [8, 4, 0]
    source = e.m.source(mounted)[0]
    (w, _, _, cuts), _, _ = e.m.sector(12)
    cost = np.sum(cuts.astype(np.int64) ** 2, axis=1)
    assert cost.min() == 12
    return dict(
        release=source["release"],
        manifest_sha256=source["manifest_sha256"],
        **chart,
        charge_words=len(w),
        electric_floor_words=int((cost == 12).sum()),
        both=evaluate(w, cuts, 2),
        one=evaluate(w, cuts, 1),
        extra_columns=[[spelling(w[i]) for i in g] for g in additional(w, cuts)],
    )


if __name__ == "__main__":
    e.cli(read, __file__)
