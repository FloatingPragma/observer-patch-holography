"""Check the addressed opening decisions separately from the Collider."""

from fractions import Fraction
import json
import os
from pathlib import Path

import pytest

from .... import sharp
from . import fork_replay, replay, source


def test_sources():
    data = source.registration()
    assert len(data["pairs"]) == 23
    weights = {}
    for stations, jumps, w in source.sources(data):
        assert jumps == ((6, 1597151106), (1597151106, 1597151106), (1597151106, 1597151106))
        assert stations[:2] == (1597151106, 1597151107)
        assert stations[3] == 1597150787 and len(set(stations)) == 4
        weights[stations[2]] = weights.get(stations[2], 0) + w
    assert weights == {1597150799: Fraction(6, 32768), 1597151113: Fraction(1, 32768)}


def captures(d, shots):
    """Run the sharp primary separately, including the reciprocal shot-zero records."""
    keys = d["keys"]
    rows = source.field_extra.registration()
    seed = d["seed"]
    assert all(keys[i] < keys[j] for i, j in d["pairs"])
    ready = {i: 1 for i in d["homes"]} | {i: 2 for i in d["walls"]}
    for shot in shots:
        word = [sharp.stock(n, seed, shot, key) for key, n in zip(keys, d["initial"], strict=True)]
        links = []
        for i, j in d["pairs"]:
            arm = sharp.draw(word[i], word[j], 0, keys[i], keys[j], seed, shot)
            word[i], word[j] = arm.left, arm.right
            links.append(arm.flux)
            if shot == 0:
                a, b = keys[i] - source.archive.BASE, keys[j] - source.archive.BASE
                assert rows[a][5][rows[a][2].index(b)] == arm.flux == -rows[b][5][rows[b][2].index(a)]
        if shot == 0:
            assert any(sharp.LOADS[word[i]] != n for i, n in ready.items())
            yield links
        else:
            assert all(sharp.LOADS[word[i]] == n for i, n in ready.items())
            yield dict(shot=shot, word=[word[i] for i in d["homes"]],
                       fields=[links[i] for i in d["inside"]])


def test_shots():
    raw = json.loads(replay.OBSERVATIONS.read_bytes())["primary"]
    d = source.registration()
    assert (raw["start"], raw["attempts"], raw["seed"], raw["manifest"]) == (
        source.START, source.ATTEMPTS, source.SEED, source.PIN)
    assert len(raw["opened"]) == 59 and len(replay.pairs(raw)) == 13
    assert next(captures(d, [0])) == raw["original"]
    assert list(captures(d, source.PILOT)) == raw["pilot"]
    assert list(captures(d, source.admitted(d))) == raw["opened"]


def fork_sample(doc):
    d = source.registration(True)
    (origins, fields, weight), = source.sources(d)
    assert len(d["pairs"]) == 24 and weight == Fraction(3, 32768)
    assert origins == (1597151113, 1597150799, 1597151106, 1597151107, 1597151119, 1597150787)
    assert fields == ((6, origins[2]), (origins[2], origins[2]), (origins[2], origins[2]),
                      (6, 6), (origins[0], origins[0]))
    raw = {k: d[k] for k in ("manifest", "seed", "start", "attempts")}
    assert all(v == doc[k] for k, v in raw.items())
    raw["pilot"] = []
    raw["original"] = next(captures(d, [0]))
    assert raw["original"] == doc["original"]
    raw["opened"] = list(captures(d, doc["opened"]))
    raw["fixed"] = doc["opened"][0]
    raw["repeats"] = d["matched"]
    assert (raw["fixed"], raw["repeats"]) == (doc["fixed"], doc["repeats"])
    start = d["start"] + d["attempts"]
    raw["paired"] = []
    for shot in range(start, start + d["matched"]):
        stocks = [sharp.stock(1, d["seed"], shot, k) for k in origins]
        if fork_replay.selected(stocks):
            e = [3 if stocks[2] == 4 else 4, 0, 0, 0, 0]
            raw["paired"].append(dict(shot=shot, word=stocks, fields=e))
    assert doc["paired"] == [r["shot"] for r in raw["paired"]]
    assert fork_replay.digest(raw) == doc["primary_sha256"]
    return raw


def test_fork_shots():
    d = source.registration(True)
    patterns = list(source.load_patterns(d))
    assert len(patterns) == 6
    assert sum(Fraction(1, 2 ** (len(p) - p.count("."))) for p in patterns) == Fraction(3, 32768)
    doc = json.loads(fork_replay.OUTPUT.read_bytes())
    assert fork_replay.OUTPUT.read_text(encoding="utf-8") == fork_replay.render(doc)
    assert len(doc["opened"]) == 192 and list(source.admitted(d)) == doc["opened"]
    raw = fork_sample(doc)
    assert len(raw["paired"]) == 118 and len(fork_replay.shots(raw)) == 123


def test_fresh_collider():
    root = os.getenv("OPH_LDC_ROOT")
    if not root:
        pytest.skip("Set OPH_LDC_ROOT to replay the external Collider")
    primary = replay.run(Path(root), "openings.mjs", source.registration())
    assert replay.render(replay.experiment(Path(root), primary)) == replay.OBSERVATIONS.read_text(
        encoding="utf-8")
    doc = json.loads(fork_replay.OUTPUT.read_bytes())
    assert fork_replay.experiment(Path(root), fork_sample(doc)) == doc
