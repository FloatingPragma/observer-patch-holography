"""An oriented fifth turn restores the same reversals, yet tilts a later answer."""

from functools import cache
from hashlib import sha256
import json

from ..janus import network
from ..janus_balance import menu
from ..janus_balance.exact import Q, ROOT
from ..janus_exchange.audit import check, digest
from . import audit, law, trial

COS = (ROOT - 1) / 4


def next_port(n, p):
    if p in (n, network.opp[n]):
        return p
    near = network.frames.R[n]
    w = network.side(n, p)
    i = near.index(network.pole(p, w))
    return network.pole(near[(i + 1) % 5], w)


@cache
def projections(n, p, i):
    check(menu.dot(n, p) == -law.G)
    axial = menu.dot(i, n)

    def radial(h):
        return (menu.dot(i, h) + law.G * axial) / law.T

    along = radial(p)
    # Store sin(2 pi/5) times the third projection to stay in the exact field.
    return axial, along, radial(next_port(n, p)) - COS * along


def survey():
    sha = sha256()
    first = 14226000
    total = 0
    sums = [Q(), Q(), Q()]
    for seed in range(first, first + 512):
        books = law.settle(0, seed, False, seed % 3)
        audit.replay(0, seed, False, books)
        sha.update(bytes.fromhex(digest(books)))
        for entry in books[0]:
            for h, opening in entry.new:
                p = network.pole(opening.page.q, opening.page.w)
                decision = trial.report(books, h, 1)
                n = network.pole(decision.q, decision.w)
                if menu.dot(n, p) != -law.G:
                    continue
                page = trial.report(books, h, 2)
                total += 1
                for j, u in enumerate(projections(n, p, page.q)):
                    sums[j] += 3 * page.w * u
    return dict(
        first=first,
        books=512,
        sha256=sha.hexdigest(),
        atlas=network.levels()[0][1].mesh[0]["native_sha256"],
        count=total,
        means=[(x / total).coefficients() for x in sums],
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
