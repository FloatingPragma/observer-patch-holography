"""Validate Hinge's original meter words, delivered openings and signed comparisons."""

import argparse
from fractions import Fraction
from functools import cache
import gzip
from hashlib import sha256
from itertools import chain
import json
from pathlib import Path
from random import Random

from .. import bell, memory, signed_service as service
from . import actuator, counterexample
from .opening import HOME, opening

HERE = Path(__file__).resolve().parent
PATH = HERE / "signed_20.json.gz"
GZIP_SHA256 = "e9884af894caafd9c1e2b666f4f448e0d20d18c2ad4a94a6e8d8ef9bc8e26117"


def load():
    packed = PATH.read_bytes()
    raw = gzip.decompress(packed)
    if (
        sha256(packed).hexdigest() != GZIP_SHA256
        or sha256(raw).hexdigest() != bell.ARCHIVE
    ):
        raise ValueError("Archive checksum mismatch")
    archive = json.loads(raw)
    assert (archive["n"], archive["repeats"]) == (20, 384)
    assert (archive["P"], archive["quiet"]) == (actuator.motor.P, actuator.motor.phi)
    entries = tuple(map(actuator.read, archive["entries"]))
    assert len(set(entries)) == len(entries) == 1207
    assert set(archive["cases"]) == {
        f"{s}/{m}" for s in (321, 881) for m in ("signed", "control")
    }
    assert set(
        chain.from_iterable(c["pages"] for c in archive["cases"].values())
    ) == set(range(len(entries)))
    return archive["cases"], entries


def local_checks(journal):
    """Use one hub's entries only. No trial indices or global page numbers."""
    markers = skip = 0
    for i, j, p, w in journal:
        if markers < 6:
            markers += p == 9
        elif max(i, j) == 1:
            if skip < 144:
                skip += 1
            else:
                yield i, j, p, w
    assert markers == 6 and skip == 144


def control_table():
    table = json.loads((HERE / "control.json").read_text())
    return {
        typ: {Fraction(k): Fraction(p) for k, p in rows} for typ, rows in table.items()
    }


def check_control():
    """Independently reconstruct every archived rival calibration from the order equations."""
    from ..selection import certificate as selection

    programs = selection.programs()
    labels = selection.collect(programs)
    table = selection.rows(programs, labels)
    rival = selection.solve(table, Fraction(-1), Fraction(0))
    control = control_table()
    for typ, means in zip(("sharp", "weak"), rival, strict=True):
        assert control[typ] == {k: (v + 1) / 2 for k, v in means.items()}
    return {typ: len(items) for typ, items in control.items()}


def replay(requests, observed, seed, control=False):
    """Check each issued transition with the supplied stream. No unobserved draws."""
    # Memoize the exact public operation over identical signed trial prefixes.
    # The random stream advances on every occurrence of a non-certain query.
    rates = control_table()
    rng = Random(360034 + seed + int(control))
    root = tuple(memory.blank(len(service.PATCH)).items())

    @cache
    def step(state, query, w):
        counts = dict(state)
        if control:
            z = memory.reading(counts, query)
            typ = "sharp" if sum(x != "I" for x in query) == 1 else "weak"
            p = rates[typ][abs(z)]
            if z < 0:
                p = 1 - p
        else:
            p = memory.chance(counts, query)
        updated = memory.check(counts, query, w)
        assert updated["IIIII"] > 0
        return tuple(sorted(updated.items())), p

    resets = count = 0
    state = root
    for request, (cmd, sign) in zip(requests, observed, strict=True):
        assert cmd == request
        if cmd.reset:
            state = root
            resets += 1
        state, p = step(state, cmd.query(), sign)
        draw = rng.randrange(p.denominator) if p.denominator > 1 else 0
        if sign != (1 if draw < p.numerator else -1):
            raise ValueError(f"Reply disagrees at check {count + 1}")
        count += 1
    return count, resets


def posts(request, sign):
    """Translate a screen request to the physical pair and its optional copy."""
    i, j = HOME[request.sender], HOME[request.other]
    p = "XYZ*".index(request.axis)
    yield i, j, p, sign
    if max(i, j) > 1:
        h = min(i, j)
        yield h, 1 - h, p + 4, sign


def full_service(seed, pages):
    """Execute the unmodified two-book service from its supplied requests and seed."""
    commands = chain.from_iterable(service.block(t) for t in range(384))
    active = service.Service(commands, 360034 + seed)
    for (i, j, p, w), expected in zip(active.run(), pages, strict=True):
        assert (HOME[i], HOME[j], p, w) == expected
    a, b = active.books
    assert a.done == b.done == 196608 and a.state == b.state
    assert a.pending is b.pending is None
    for home, journal in active.journals.items():
        observed = [(HOME[i], HOME[j], p, w) for i, j, p, w in journal]
        assert observed == [page for page in pages if HOME[home] in page[:2]]


def check_case(name, case, table, run_service=False):
    raw_seed, mode = name.split("/")
    seed = int(raw_seed)
    pages = [table[ix] for ix in case["pages"]]
    assert len(pages) == 270557 and case["prefix"] == 4061
    assert list(opening(seed)) == pages[:4061]
    books = [[] for _ in HOME]
    for page in pages:
        i, j, p, w = page
        books[i].append(page)
        books[j].append(page)
    assert {(p, w) for i, j, p, w in pages} == set(actuator.CODES)
    assert all({q[2] for q in row} == set(range(12)) for row in books)
    # The endpoints parse separately from their own authored subsequences.
    left, right = (service.decode(local_checks(books[h])) for h in service.HUBS)

    def agreed():
        for a, b in zip(left, right, strict=True):
            assert a == b
            for page in posts(*a):
                if next(issued) != page:
                    raise ValueError("Wrong physical delivery or helper copy")
            yield a

    issued = iter(pages[4061:])
    requests = chain.from_iterable(service.block(t) for t in range(384))
    count, resets = replay(requests, agreed(), seed, mode == "control")
    assert next(issued, None) is None and count == 196608 and resets == 21504
    if run_service and mode == "signed":
        full_service(seed, pages[4061:])
    return dict(
        paired_posts=len(pages),
        distinct_entries=len(set(pages)),
        opening=4061,
        signed_codes=24,
        axes_per_home=12,
        checks=count,
        trials=resets,
        copies=len(pages) - 4061 - count,
        writes=list(map(len, books)),
    )


def verify(run_service=False):
    if not __debug__:
        raise RuntimeError("Run without -O")
    data, table = load()
    assert bell.extract(PATH) == json.loads(bell.TAPE.read_text())
    result = dict(
        gzip_sha256=GZIP_SHA256,
        archive_sha256=bell.ARCHIVE,
        entries=len(table),
        actuator=actuator.certify(),
        cases={},
    )
    result["alternative"] = counterexample.compare(
        result["actuator"]["signed_margin_floor"]
    )
    result["control_nonnegative_ratios"] = check_control()
    for name, case in data.items():
        result["cases"][name] = check_case(name, case, table, run_service)
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--service",
        action="store_true",
        help="also run the full signed two-book service",
    )
    answer = verify(cli.parse_args().service)
    print(json.dumps(answer, indent=2))
