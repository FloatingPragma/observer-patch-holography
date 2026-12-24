"""Check the norm at a fixed public history and its independent contrast."""

from fractions import Fraction as Q
from itertools import product
from math import log, sqrt
import json

from .. import play
from . import local
from .service import SIGNS
from .test_service import paths


def test_conditional_local_norm():
    for i, (w, u) in enumerate(local.TILTS):
        for test, target in enumerate((w, u, w, 0, Q(u * u, 4))):
            tips, script = local.settings(i, test)
            outputs = list(paths(tips, play.register(tips, script)))
            length = 2 if test == 4 else 1
            for prefix in product(SIGNS, repeat=length):
                selected = [(word, p) for word, p in outputs if word[:length] == prefix]
                mass = sum(p for _, p in selected)
                assert mass == Q(1, 2**length)
                assert (
                    sum(p * local.reader(test, word) for word, p in selected)
                    == mass * target
                )
                if test == 2:
                    assert all(word[0] * word[1] == word[2] for word, _ in selected)


def test_disjoint_intervals():
    reports = json.loads(local.FILE.read_text())
    assert set(reports) == {"20", "80"}
    eps = sqrt(log(8000) / (2 * local.N))
    for report in reports.values():
        for row, (w, u) in zip(report["counts"], local.TILTS, strict=True):
            for t, (counts, target) in enumerate(
                zip(row, (w, u, w, 0, Q(u * u, 4)), strict=True)
            ):
                assert min(counts) >= 0 and sum(counts) == local.N
                assert abs(local.mean(t, counts) - target) <= (1 if t == 4 else 2) * eps
            if u:
                assert local.mean(4, row[4]) > eps
                assert local.mean(1, row[1]) > 2 * eps
                assert local.mean(1, row[1]) - local.mean(3, row[3]) > 4 * eps
