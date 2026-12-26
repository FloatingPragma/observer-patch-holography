"""An exterior reading means every entry of every book at distance at least three."""

from hashlib import sha256
import json
from pathlib import Path

from ...janus_carry.trial import check, encoded, neighbours
from ...janus_echo.reader import distances
from .. import law, transit
from . import alternate, paired

RECORD = Path(__file__).with_name("silence.json")


def cases():
    for level in (0, 1):
        yield level, 0, 0, 14821000+level
    for start in paired.LAUNCHES:
        for sender in (67, 33):
            yield 1, start, sender, 14821002


def collect(skip):
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    run = alternate.settle if skip else law.settle
    pages, journals = sha256(), sha256()
    results = []
    for level, start, sender, seed in cases():
        near = neighbours(level)
        distance = distances(near, sender)
        panel = []
        for positions in ((1,), (1, 2, 3, 4, 5)):
            books = run(level, seed, launch=start, order=seed % 3, pulse=sender, positions=positions)
            check(books, near)
            pages.update(encoded(books))
            journals.update(sha256(repr(books).encode("ascii")).digest())
            panel.append(books)
        one, five = panel
        assert one[sender][2] != five[sender][2]
        changed = [i for i in range(len(near)) if one[i] != five[i]]
        if skip:
            assert all(distance[i] < 3 for i in changed)
            for i in range(len(near)):
                u, v = transit.local(one[i]), transit.local(five[i])
                assert [t for t, (a, b) in enumerate(zip(u, v, strict=True))
                        if a != b] == ([2, 3] if i == sender else [])
        else:
            assert any(distance[i] == 3 for i in changed)
        results.append([sum(d >= 3 for d in distance), sum(distance[i] >= 3 for i in changed)])
    return dict(count=2*len(results), exterior_and_changed=results,
                pages=pages.hexdigest(), journals=journals.hexdigest())


if __name__ == "__main__":
    print(json.dumps({arm: collect(arm == "alternate") for arm in ("plain", "alternate")}, indent=2))
