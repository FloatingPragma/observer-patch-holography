"""Transport every acquired charge record by its internal tile contacts and test two changed contacts."""

from functools import cache
from pathlib import Path
import argparse
import gzip
import json
import numpy as np

from ternary import BLOCK, ADDRESS, physical
from sphere202 import opposite_side
from opening import Opening, _sources

HERE = Path(__file__).resolve().parent


@cache
def chart(level, u):
    return tuple(2 * opposite_side(level, u // 2, k)[0] + 1 - u % 2 for k in range(3))


def placement(level):
    size = 4**level
    rng = np.random.default_rng(1)
    faces = rng.choice(20, 5, replace=False)
    labels = []
    for face, x in zip(faces, rng.random(5)):
        a, b = float(x).as_integer_ratio()
        labels.append(2 * (int(face) * size + a * size // b))
    if level <= 14:
        assert labels == _sources(level, 1, 20 * size)
    return labels


def protected(level):
    return {u // 2 for u in [0, chart(level, 0)[1], *placement(level)]}


def register_data():
    active = set()
    sites = set()
    histories = {}
    for key in ("books", "held", "doses", "more", "shifted", "bystanders", "turn"):
        obs = json.loads(gzip.decompress((HERE / (key + ".json.gz")).read_bytes()))
        histories[key] = len(obs["cases"])
        sites.update(obs["parked"])
        for trial in obs["cases"].values():
            stages = (
                trial
                if isinstance(trial, list)
                else [*trial["stages"], trial["task"], trial["noise"], trial["probe"]]
            )
            for stage in stages:
                if stage:
                    sites.update(stage["grants"])
                    assert (
                        set(stage["books"])
                        <= obs["rosters"][0].keys() | obs["rosters"][1].keys()
                    )
        for r, roster in enumerate(obs["rosters"]):
            for word, (doors, priority) in roster.items():
                u = int(word)
                assert tuple(doors) == chart(202, u)
                assert priority == sorted(
                    (v for v in doors if not physical.drain(v // 2)), reverse=bool(r)
                )
                sites.add(u)
                active.add(u)
                sites.update(doors)
    assert sum(histories.values()) == 508
    assert all(u // (2 * BLOCK) == ADDRESS for u in sites)
    assert not {u // 2 for u in sites} & protected(202)
    return active, sites, histories


def control_14(shift):
    """One additional credit at each of two home/lane pairs if both contacts work."""
    level = 14
    dx = 2 * BLOCK * shift
    paths = [(32676932 + dx, 32677315 + dx), (33360932 + dx, 33360935 + dx)]
    bea = chart(level, 0)[1]
    labels = placement(level)
    exempt = protected(level)

    def drain(u):
        return u // 2 % 257 == 139 and u // 2 not in exempt

    nearby = {u for pair in paths for u in pair}
    assert not {u // 2 for u in nearby} & exempt
    homes = sorted(exempt | {v // 2 for u in nearby for v in (u, *chart(level, u))})
    ids = {2 * h + b: 2 * i + b for i, h in enumerate(homes) for b in range(2)}
    sink = 2 * len(homes)
    near = np.full((sink + 1, 3), sink, dtype=np.int32)
    stock = np.zeros(sink + 1, dtype=np.int32)
    hand = np.zeros_like(stock)
    active = np.zeros_like(stock, dtype=bool)
    mask = np.zeros_like(stock, dtype=np.uint8)
    for u, i in ids.items():
        if drain(u):
            continue
        active[i] = True
        for k, v in enumerate(chart(level, u)):
            if v in ids and not drain(v):
                near[i, k] = ids[v]
    for i, u in enumerate(labels):
        mask[ids[u]] = 1 << i
    priority = np.sort(near, axis=1)
    priority[priority == sink] = -1
    for u, v in paths:
        assert not drain(u)
        stock[ids[u]] = 2
        hand[ids[u]] = chart(level, u).index(v)
    op = Opening(
        level,
        1,
        0,
        homes,
        [ids[u] for u in labels],
        ids[bea],
        near,
        sink,
        stock,
        hand,
        active,
        mask,
        priority,
        None,
    )
    bank = physical.Settlement(op).advance()
    assert bank.settled and sum(bank.debit) == 2
    result = []
    for u, v in paths:
        door = chart(level, u).index(v)
        assert chart(202, u - dx).index(v - dx) == door
        assert bank.words(ids[u]).tolist() == [door]
        assert drain(v) == (shift == 0)
        row = dict(sender=u, door=door, target=v, absorbed=drain(v))
        if drain(v):
            assert near[ids[u], door] == sink
        else:
            assert near[ids[u], door] == ids[v] and bank.credit[ids[v]] == 1
            slot = priority[ids[v]].tolist().index(ids[u])
            assert bank.words(ids[v]).tolist() == [3 + slot]
            row.update(credit=1, word=3 + slot)
        result.append(row)
    assert int(bank.stock[sink]) == 2 * (1 - shift)
    return result


def score():
    active, sites, histories = register_data()
    levels = {}
    for level in (10, 11, 12, 13, 14, 201, 202, 203, 210):
        n = 20 * 4 ** (level - 10)
        exempt = {h // BLOCK for h in protected(level)}
        tile = next((t for t in range(ADDRESS, n, 257) if t not in exempt), None)
        if tile is None:
            levels[level] = None
            continue
        step = 2 * BLOCK * (tile - ADDRESS)
        for u in active:
            assert tuple(v + step for v in chart(202, u)) == chart(level, u + step)
        for u in sites:
            assert physical.drain(u // 2) == ((u + step) // 2 % 257 == 139)
        levels[level] = dict(
            tile=tile, comparedDoors=3 * len(active), registers=len(sites)
        )
    assert levels[14]["tile"] == 15
    return dict(
        histories=histories,
        total=sum(histories.values()),
        levels=levels,
        controls=[control_14(i) for i in range(2)],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = score()
    data = json.dumps(result, sort_keys=True, indent=2) + "\n"
    out = HERE / "depth.json"
    if args.write:
        out.write_text(data)
    assert out.read_text() == data
    print(result)
