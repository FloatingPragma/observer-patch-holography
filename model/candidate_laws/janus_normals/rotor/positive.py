"""Condition the first orientation before repair. The response service is unchanged."""
from contextlib import contextmanager
from functools import partial

from . import measure, service
from .. import law, return_net
from ...janus import network


def prepare(n, seed):
    data = law.preparation(n, seed)
    for i, (origin, offers) in enumerate(data):
        q, (j, bits) = offers[0]
        if not law.SIGN[q][j]:
            raise ValueError("Orthogonal request")
        fixed = (bits & 2) | int(law.SIGN[q][j] > 0)
        data[i] = origin, ((q, (j, fixed)), *offers[1:])
    return data


@contextmanager
def install(root):
    with service.install(root, align=True) as script:
        module = script.parent/"janus.js"
        before = "u[k] = drawNormal(RNG, q[k]);"
        text = module.read_text()
        if text.count(before) != 1:
            raise ValueError("Missing normal preparation")
        module.write_text(text.replace(before, before+"""
    if (k === 0 && sideNormal(q[k], u[k]) < 0) {
      // Flip only the orientation bit of the private first pole.
      u[k] += Math.floor(u[k]/15) & 1 ? -15 : 15;
    }"""))
        yield script


def independent(args):
    level, seed = args
    pages, books, _ = return_net.settle(level, seed, 1, seed % 3, prepare=prepare,
                                       service=partial(service.service, align=True))
    if books[0][-1] != books[-1][-1]:
        raise ValueError("Collectors disagree")
    return [seed, network.digest(pages, books),
            [[[p.q, p.w, p.x, p.y] for p in books[0][-1][i][0]] for i in range(len(books))]]


def launch(root, pool, level, first, count, controlled):
    if controlled:
        return measure.verified(root, pool, level, first, count, install, independent)
    return measure.verified(root, pool, level, first, count,
                            partial(service.install, align=True),
                            partial(measure.independent, align=True))
