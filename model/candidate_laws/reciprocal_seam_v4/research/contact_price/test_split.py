"""Check the separation test with full signs and a second three-holder propagation."""

from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import json
from ...runner import check
from ...dynamics import Sector
from ..tie_code.study import signed, prefix
from . import release, split


def replay(m):
    x = m.read()
    check(x, json.loads(Path(m.__file__).with_suffix(".json").read_text()))
    return x


def test_work():
    data = replay(split)
    assert data["empty"] == 447
    for p, label in enumerate(("N", "P")):
        for r in data[label]:
            j = r["cut"]
            value = sum(a * a * prefix(w)[j] ** 2 for w, a in signed(p).items()) / 7776
            assert abs(108 * r["inferred_per_link"] - value) < 1e-12
    assert data["repartition"]["min_square"] == [0, 0, 1, 0, 0, 0, 1, 0, 0]
    assert data["repartition"]["change_in_square"] == [1, 0]
    assert (
        abs(data["repartition"]["free_probability"] - split.terminal((0, 0), 1)[0])
        < 1e-12
    )


@lru_cache(None)
def local(w, f):
    # Restrict to seats 6,7,8. The two comparisons have order 7-8 then 6-7.
    s = Sector(((1, 2), (0, 1)), dict(enumerate(w)), f)
    return {
        out: a
        for out, field, a in zip(s.words, s.fluxes, s.evolve(2), strict=True)
        if field[1] == 0
    }


def test_release():
    data = replay(release)
    assert data["cuts_by_layer"] == [[7, 3], [8, 2, 6], [5, 9, 1], [4]]
    obs = data["records"]
    assert all(r["zero"][1] == [0, 0] for r in obs["held"])
    assert all(r["zero"][0] == [0, 0] for r in obs["registered"])
    for p in (0, 1):
        amp = defaultdict(complex)
        for w, weight in signed(p).items():
            f = prefix(w)
            for final, a in local(w[5:8], (f[7], f[6])).items():
                amp[w[:5] + final + w[8:]] += a * weight
        prob = sum(abs(v) ** 2 for v in amp.values()) / 7776
        assert abs(obs["registered"][2]["zero"][1][p] - prob) < 1e-12
    assert prob > 0.1068
    assert obs["reversed"][2]["zero"][1][1] > 0.115


def test_local_reciprocity():
    x = json.loads(Path(release.__file__).with_suffix(".json").read_text())[
        "isolated_predictions"
    ]
    for a, b in zip(
        x["registered"]["contacts"], x["reversed"]["contacts"], strict=True
    ):
        f = a["f"]
        u = Sector(((0, 1),), {0: a["weak"], 1: 1}, (1,))
        odd = [2**-0.5, -(2**-0.5)]
        assert abs(abs(u.evolve(1, odd)[0]) ** 2 - a["odd_at_7"]) < 1e-13
        assert abs(a["transfer_at_6"] - b["transfer_at_6"]) < 1e-13
        assert abs(a["odd_at_7"] + b["odd_at_7"] - 1) < 1e-13
        assert f in (1, 4)
