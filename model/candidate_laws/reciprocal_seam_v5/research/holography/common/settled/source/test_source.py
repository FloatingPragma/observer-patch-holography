"""Full-word native checks independent of the four-field branch traversal."""

import json
from collections import Counter
from fractions import Fraction as F

import pytest
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.source import (
    opening as op,
)
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.source import (
    response,
)


def native(rows, edges, initial):
    sites = sorted({x for _, u, v in edges for x in (u, v)})
    start = [initial.get(h, rows[h]["visits"][0]) for h in sites]
    order = [(sites.index(u), sites.index(v)) for _, u, v in edges]
    total = F(0)
    for (word, fields, tape), z in op.law.primary(
        start, order, [0] * len(edges)
    ).items():
        p = F(1, 2 ** sum(abs(a - b) for _, _, a, b, _ in tape))
        assert abs(abs(z) ** 2 - float(p)) < 1e-13
        total += p
        yield dict(zip(sites, word, strict=True)), fields, tape, p
    assert total == 1


def test_full_prior():
    rows, *_ = op.archive()
    edges = op.before(rows.__getitem__, [(35, 796, 799)])
    assert len(edges) == 14
    guard = edges.index((7, 790, 1113))
    seen = Counter()
    dbl = Counter()
    for word, fields, tape, w in native(rows, edges, {}):
        if fields[guard] == 3:
            seen[word[790], word[796]] += w
            if tape[-1][3] == 2:
                dbl[word[790], word[796]] += 16 * w
    assert sum(seen.values()) == F(1, 4)
    assert dbl == {(4, 5): F(1, 8), (4, 6): F(1, 2), (6, 4): F(3, 16), (6, 6): F(3, 16)}
    assert seen == {
        (4, 5): F(7, 128),
        (4, 6): F(17, 256),
        (4, 2): F(9, 256),
        (6, 4): F(21, 256),
        (6, 6): F(3, 256),
    }
    assert seen[4, 5] == F(7, 128)
    assert seen[4, 2] == F(9, 256)
    # Dropping the extra service destroys the actual terminal comparison.
    assert seen[4, 5] != F(1, 16)


def test_unguarded_entrances():
    rows, inner, _, ext, _ = op.archive()
    edges = sorted(inner + op.LATE)
    _reg, words, _, _ = op.compare.sharp.replay()
    table = list(response.alternatives(rows, inner, ext, words))
    for (y,), p in ext.items():
        key = {}
        for a in table:
            if a.ingress == y:
                k = (a.field, a.pivot, a.terminal[796], a.terminal[799])
                assert k not in key
                key[k] = a.base
        counts = Counter()
        small = Counter()
        for stock, fields, tape, t in native(
            rows, edges, {787: 1, 1104: 6, 799: y, **op.GUARD}
        ):
            if fields[4] != 3:
                continue
            small[tape[7][2:4], fields[7], tape[11][2:4], fields[11]] += 4 * t
            f = fields[:15] + fields[-1:]
            if f not in [words[q] for q in response.SHIFT]:
                continue
            [pivot] = [i for i in response.GATES if tape[i][2:4] == (1, 1)]
            counts[words.index(f), pivot, stock[796], stock[799]] += 4 * t * p
        assert len(small) == 8 and set(small.values()) == {F(1, 8)}
        assert counts == key


def test_replay_and_missing_edge():
    result = response.run()
    assert json.loads(json.dumps(result)) == json.loads(
        (op.HERE / "response.json").read_text()
    )
    assert result["archived"] == [340, 9, 6, True]
    assert result["closure_size"] == 53 and result["condition_double799"] == "35/16384"
    for name in ("fixed", "shield"):
        assert result["unfiltered"][name]["full_field_tv_slope"] == "1/32"
        for k in ("double_at_799", "selected"):
            assert result[k][name]["full_field_tv_slope"] == "0"
    assert result["selected"]["shield"]["visible_at"]["joint"] == [
        785,
        787,
        790,
        796,
        799,
    ]
    rows, *_ = op.archive()
    rows[799]["rank"][rows[799]["peer"].index(796)] = 0
    with pytest.raises(AssertionError):
        op.checkpath(rows, op.before(rows.__getitem__, [(35, 796, 799)]))
