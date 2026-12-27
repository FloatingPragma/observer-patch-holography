"""What unread comparisons and repeatability determine for the two frames."""

from hashlib import sha256
import json
from pathlib import Path

import pytest

from ..janus_exchange.audit import digest
from . import group_paths, relation, relation_trial, six
from .exact import Q


def rank(rows):
    return len(six.basis(rows))


def test_native_span():
    # Calibrate with the sharp switches, then compare the four-way replies.
    signals = [six.changed(r, ()) for r in six.OPTIONS]
    assert signals == [six.native(r) for r in six.OPTIONS]
    assert rank(signals) == 10


@pytest.mark.parametrize("f,word", [(0, (8, 9)), (3, (4, 5))])
def test_unread(f, word):
    cols = [six.native(r) for r in six.OPTIONS]
    flip = six.flip(f)
    assert sorted(flip) == list(range(60))
    assert all(flip[flip[i]] == i for i in flip)
    assert all(flip[4*f+i] == 4*f+i for i in range(4))
    source = six.certain(f)
    assert rank([z for i, z in source[:4]]) == 4
    for i, z in source[4:]:
        assert six.calibration(f, i)[0] == word
        p = six.probabilities(z, f)
        assert p[i] == Q(1)/5 and p[i ^ six.WIDTH[f]] == Q(4)/5
        assert min(z) >= 0
        assert all(sum(six.probabilities(z, k)) == 1 for k in range(15))
    certain = [z for _, z in source]
    assert rank(certain) == 6
    assert rank(cols+certain) == 10
    assert rank([six.unread(f, z) for z in cols]) == 6
    for i, z in source:
        assert six.unread(f, z) == z
        assert six.split(f, z)[int(six.inside(f, 0, i))] == z
    for j, z in enumerate(cols):
        assert tuple(z[i] for i in flip) == cols[flip[j]]
        left, right = six.split(f, z)
        assert tuple(a+b for a, b in zip(left, right, strict=True)) == six.unread(f, z)
        for k, branch in enumerate((left, right)):
            expected = sum(x for i, x in enumerate(six.probabilities(z, f))
                           if six.inside(f, 0, i) == k)
            assert min(branch) >= 0 and sum(branch[:4]) == expected
            assert six.split(f, branch)[k] == branch
            assert set(six.split(f, branch)[1-k]) == {Q()}


def test_deleting_a_control():
    # Hidden refinement passes the four named certainty tests and fails the fifth.
    for f in (0, 3):
        for j, (i, z) in enumerate(six.certain(f)):
            weights = six.probabilities(z, f)
            hidden = tuple(sum(p*six.native(t)[k] for p, t in zip(
                weights, relation.FRAMES[f], strict=True)) for k in range(60))
            assert (z == hidden) == (j < 4)
            assert six.unread(f, z) == z


def test_all_continuations():
    def visit(history, z, shift, requests):
        request, *rest = requests
        f, mode = request
        weights, after = six.choices(z, request, shift)
        assert min(weights) >= 0 and sum(weights) == 1
        for i, w in enumerate(weights):
            if mode == 1:
                group = (i ^ shift,)
            else:
                group = tuple(k for k in range(4) if six.inside(f, 0, k) == i)
            future = history+((f, group),)
            assert group_paths.weight(future, False) == w*group_paths.weight(history, False)
            if w > 0 and rest:
                visit(future, after[i], shift, rest)

    for i in range(4):
        for end in (((0, 1),), ((3, 1),), ((3, -1), (0, -1), (0, 1))):
            visit(group_paths.OPEN, six.native(six.OPTIONS[i]), i ^ 1, [(3, -1), (0, -1), *end])


@pytest.mark.parametrize("level", [0, 1])
def test_original_receipt(level):
    receipt = json.loads(Path(__file__).with_name("group.json").read_text(encoding="utf-8"))[2*level]
    assert not receipt["hidden"] and receipt["start"] == 17500000+1000*level
    sha = sha256()
    for i in range(120):
        seed = receipt["start"]+i
        books = six.settle(level, seed, seed % 3)
        if not i:
            for order in range(3):
                assert books == six.settle(level, seed, order)
        sha.update(bytes.fromhex(digest(books)))
        left, right = [{h: v for entry in log for h, v in entry.new} for log in (books[0], books[-1])]
        assert left == right and len(left) == len(books)
        for h, log in enumerate(books):
            for t, entry in enumerate(log[:-1]):
                assert relation_trial.seen(books, h, t) == entry.reply
    assert sha.hexdigest() == receipt["sha256"]
