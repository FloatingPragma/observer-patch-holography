"""Audit the fourth-write census from archived words and receiver commitments."""

import json
from base64 import b64decode, b64encode
from collections import Counter
from hashlib import sha256
from math import fsum, log2
from operator import itemgetter

import numpy as np
import pytest

from model.candidate_laws.unison_thread import law
from model.candidate_laws.unison_thread.reading_check import check_readings
from model.candidate_laws.unison_thread.seat_diamond import aperture, read
from model.candidate_laws.unison_thread.seat_diamond import settle as s

pytestmark = pytest.mark.usefixtures("archive_arithmetic")


@pytest.fixture(scope="module")
def census():
    outcomes, selections = [
        json.loads((s.HERE / name).read_bytes())
        for name in ("results.json", "aperture.json")
    ]
    assert sha256(s.ARCHIVE.read_bytes()).hexdigest() == outcomes["archive"]
    return s.outlines(), read.load(), outcomes, selections


def test_regenerate(census):
    book, rows, out, selections = census
    assert len(rows) == len({r["full"] for r in rows.values()}) == 1906
    assert all(r["strict"] == 41 and r["writes"] >= 5 for r in rows.values())
    assert len({r["active"] for r in rows.values()}) == len(rows)
    check_readings(
        json.loads(json.dumps(read.report(book, rows), allow_nan=False)), out
    )
    check_readings(
        json.loads(json.dumps(aperture.report(), allow_nan=False)), selections
    )


def test_receipts_and_fresh_draws(census):
    book, rows, _, _ = census
    # Every fresh branch starts an independent normal stream at label 4.
    # A common shift at either endpoint cancels in the comparison.
    arms = Counter()
    _, c = s.circuits(book[0]["mesh"])
    degrees = np.abs(c).sum(1)
    for (m, swaps, fresh), r in rows.items():
        if fresh:
            assert not swaps
            stream = np.random.default_rng([1552002, 191, m, fresh])
            a, b = stream.normal(size=(2, 480))
            assert np.packbits(a > b).tobytes() == b64decode(r["winners"])
            # Audit the recorded meter errors. Seeds are never decoder inputs.
            loops = stream.normal(size=(162, 4)) * np.sqrt(3)
            close = stream.normal(size=480) * np.sqrt(3)
            y = (2 * loops[:, 1] - 3 * loops[:, 3]) / 5
            edges = r["edges"]
            noise = (close - np.sqrt(1.5) * (a + b))[edges] + (2 * y / degrees) @ c[
                :, edges
            ]
            w = np.frombuffer(b64decode(r["words"]), "u1")[edges].astype(int)
            np.testing.assert_allclose(
                r["meter"] - noise, w // 3 % 3 - w // 27, rtol=0, atol=1e-12
            )
            arms[m] += 1
    assert arms == {m: 24 for m in (0, 1, 2, 3, 5, 6)}
    # Full late-order replays of a baseline, the longest swap list and
    # a fresh draw on the same mask. Include active signs in the comparison.
    longest = max(rows, key=lambda k: len(k[1]))
    assert longest[0] == 2 and len(longest[1]) == 13
    for key in [(2, (), 0), longest, (2, (), 9)]:
        row = rows[key]
        sample = s.execute(key)
        assert s.packet(sample, row["setting"]) == row
        if key == (2, (), 0):
            original = sample
        for k in ("lo", "hi", "close", "rate"):
            assert original[1][k][:3].tobytes() == sample[1][k][:3].tobytes()
        assert original[2]["hand"][:3].tobytes() == sample[2]["hand"][:3].tobytes()
        for h, local in zip((0, 319, 105, 107), row["local"], strict=True):
            info, _, _, seal = law.deliver(*sample, h)
            assert "seed" not in info
            assert (
                seal["last_repair"]
                == row["writes"]
                < seal["last_receipt"]
                == seal["seal"] - 1
            )
            assert seal["active_sha256"] == row["active"]
            assert seal["local_sha256"] == local


def support(bg, home):
    # Walk per-origin predecessor slots instead of scanning a global order.
    star = {home, *bg["h"]["neighbors"][home]}
    pair = bg["mesh"].pair.tolist()
    ids = {tuple(p): e for e, p in enumerate(pair)}
    visits = {
        h: [ids[tuple(sorted((h, j)))] for j in row]
        for h, row in enumerate(bg["lab"][3])
    }
    seen = set().union(*(visits[h] for h in star))
    pending = list(seen)
    prior = set()
    while pending:
        e = pending.pop()
        if e not in prior:
            prior.add(e)
            for i in pair[e]:
                pending.extend(visits[i][: visits[i].index(e)])
    assert prior == set(bg["regions"][home]["prior"])
    assert seen == set(bg["regions"][home]["seen"])
    return prior, seen


def partition(bg, home, rows):
    # An observed leaf fixes only the odd winners it needed. Read every
    # record, folding identical restrictions from the other anchor together.
    prior, seen = support(bg, home)
    leaves = {}
    hist = Counter()
    for (_, _, fresh), row in rows.items():
        if fresh:
            continue
        words = b64decode(row["words"])
        ids = [e for e in prior if (words[e] // 27 + words[e] // 9 % 3) % 2]
        mask = sum(1 << e for e in ids)
        bits = sum(1 << e for e in ids if words[e] // 3 % 3 > words[e] % 3)
        previous = leaves.setdefault((mask, bits), words)
        assert all(previous[e] == words[e] for e in prior)
    # Disjoint assignments and integer mass one prove coverage of the
    # fair product space without reconstructing any missing executions.
    paths = list(leaves)
    for j, (a, x) in enumerate(paths):
        assert all((a & b) & (x ^ y) for b, y in paths[:j])
        record = tuple(leaves[a, x][e] for e in sorted(seen))
        hist[record] += 1 << (len(prior) - a.bit_count())
    assert sum(hist.values()) == 1 << len(prior)
    return leaves, seen, hist


def audit_apertures(histograms, summary):
    # Cross-check prime-log ordering by projecting the independent
    # integer histograms directly. The empty aperture has zero entropy.
    edges = summary["full"]["edges"]
    extra = {(): 0.0}
    for mask in range(1, 1 << len(edges)):
        idx = [j for j in range(len(edges)) if mask >> j & 1]
        select = itemgetter(*idx)
        delta = []
        for w, hist in histograms.items():
            counts = Counter()
            for event, n in hist.items():
                counts[select(event)] += n
            total = sum(counts.values())
            h = log2(total) - fsum(n * log2(n) for n in counts.values()) / total
            delta.append(h * (-0.5 if w in (0, 40) else 0.25))
        extra[tuple(edges[j] for j in idx)] = fsum(delta)
    assert len(extra) == summary["count"] == 512
    assert sum(x > 1e-12 for x in extra.values()) == summary["positive"]
    assert sum(abs(x) < 1e-12 for x in extra.values()) == summary["zero"]
    assert summary["at_least_one"] == 0 and max(extra.values()) < 0.52
    for name, extreme in [("maximum", max), ("minimum", min)]:
        value = extra[tuple(summary[name]["edges"])]
        assert abs(value - summary[name]["extra"]) < 1e-12
        assert abs(value - extreme(extra.values())) < 1e-12


def test_joint_coverage(census):
    book, rows, out, selections = census
    histograms = {"105": {}, "107": {}}
    for m, bg in book.items():
        arm = {k: r for k, r in rows.items() if k[0] == m}
        info = [partition(bg, v, arm) for v in (105, 107)]
        for v, (leaves, seen, hist) in zip(("105", "107"), info, strict=True):
            case = out["anchors"][v]["cases"][str(m)]
            assert sorted(seen) == selections["anchors"][v]["full"]["edges"]
            histograms[v][bg["word"]] = hist
            assert case["leaves"] == len(leaves)
            assert case["seen"]["outputs"] == len(hist)
            total = sum(hist.values())
            h = log2(total) - fsum(n * log2(n) for n in hist.values()) / total
            assert abs(h - case["seen"]["entropy"]) < 1e-12
        (left, a, _), (right, b, _) = info
        shared = a & b
        assert len(shared) == 5 and selections["common"] == 2 ** len(shared)
        # Derived joint law. Compatible leaf pairs describe assignments
        # of the same winner bits, not two independent settlements.
        for (p, x), u in left.items():
            mass = 0
            for (q, y), w in right.items():
                if p & q & (x ^ y):
                    continue
                assert all(u[e] == w[e] for e in shared)
                mass += 1 << (480 - (p | q).bit_count())
            assert mass == 1 << (480 - p.bit_count())
        # Every fresh same-run pair lies in its predicted joint class.
        for (_, _, fresh), row in arm.items():
            if fresh:
                win = sum(
                    1 << int(e)
                    for e in np.flatnonzero(
                        np.unpackbits(np.frombuffer(b64decode(row["winners"]), "u1"))
                    )
                )
                actual = b64decode(row["words"])
                for leaves, seen, _ in info:
                    (u,) = [
                        w for (mask, bits), w in leaves.items() if win & mask == bits
                    ]
                    assert all(u[e] == actual[e] for e in seen)
    for v, tables in histograms.items():
        audit_apertures(tables, selections["anchors"][v])


def test_missing_or_altered(census):
    book, rows, _, _ = census
    incomplete = rows.copy()
    del incomplete[max(rows, key=lambda k: len(k[1]))]
    with pytest.raises(ValueError, match="case set"):
        read.report(book, incomplete)
    key = (2, (), 9)
    row = rows[key]
    # Replace a 1,1 → 1,1 word by a legal 0,0 → 0,0 with the same winner.
    w = bytearray(b64decode(row["words"]))
    w[w.index(40)] = 0
    with pytest.raises(ValueError, match="discontinuous reports"):
        read.check_packet(book[2], key, dict(row, words=b64encode(w).decode()))
    with pytest.raises(ValueError, match="receipts"):
        read.check_packet(book[2], key, dict(row, local=row["local"][:3]))
