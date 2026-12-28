"""Enrol a flight at one receiver, then exercise its funded local analyzer."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parents[1] / "recurring_charge"
old = runpy.run_path(str(PRIOR / "acquire.py"))
sphere, counts, delta, mounted = (
    old[k] for k in ("sphere", "counts", "delta", "mounted")
)
G, W, A, B = 32676889, 32676876, 32670739, 32676879
SOURCES = (old["PLUS"], old["ZERO"])


def opening(bare, ids, marked):
    a = bare.a
    stock, hand, mask = a.stock.copy(), a.hand.copy(), a.mask.copy()
    for u in (G, W, A):
        stock[ids[u]] = 1
    stock[ids[B]] = 0
    for u, v in ((G, W), (W, A), (A, W)):
        hand[ids[u]] = sphere.chart(u).index(v)
    assert list(sphere.chart(W)) == [A, B, G]
    if marked:
        for u in SOURCES:
            mask[ids[u]] = 1
        mask[ids[A]] = 2
    cold = sphere.Settlement(replace(a, stock=stock, hand=hand, mask=mask)).advance()
    assert cold.settled and not counts(cold).any()
    return cold


def issue(bank, ids, u):
    before = counts(bank)
    status = int(mounted(bank, [ids[u]]))
    assert status in (0, 8)
    return dict(status=status, words=delta(bank, before))


def flight(cold, ids, source):
    bank = sphere.reserve(cold, [ids[source]])
    sphere.advance_reserved(bank, [ids[source]], limit=0)
    prefix = []
    while not bank.credit[ids[G]]:
        assert not bank.settled and len(prefix) < 18
        before = counts(bank)
        bank.advance(limit=1)
        if words := delta(bank, before):
            prefix.append(words)
    assert len(prefix) == 17
    return bank, prefix


def interrogate(cut, ids, release, pilot):
    # Gates and grants are mounted. The output words come from the native service.
    bank = sphere.reserve(cut, [ids[A]] if pilot else [])
    admission = issue(bank, ids, G) if release else None
    control = None
    if pilot:
        sphere.advance_reserved(bank, [ids[A]], limit=0)
        control = issue(bank, ids, A)
    credit = int(bank.credit[ids[W]])
    assert credit == int(release) + int(pilot)
    settings = []
    for dose in (0, 1, 2):
        funds = [ids[W]] * dose
        sample = sphere.reserve(bank, funds)
        sphere.advance_reserved(sample, funds, limit=0)
        issues = []
        for trial in range(5):
            event = issue(sample, ids, W)
            issues.append(event)
            if event["status"] == 8:
                break
        assert issues[-1] == {"status": 8, "words": {}}
        settings.append(dict(grants=dose, credit=credit, issues=issues))
    return dict(
        release=release,
        pilot=pilot,
        admission=admission,
        control=control,
        settings=settings,
    )


def run(width):
    with gzip.open(PRIOR / "books.json.gz") as file:
        reporters = json.load(file)["reporters"]
    panels = []
    for priority in (0, 1):
        bare, ids, roster = old["apparatus"](width, priority, False, reporters)
        for u in (G, W, A, B):
            assert str(u) in roster
            assert not sphere.drain(u // 2)
        for marked in (False, True):
            cold = opening(bare, ids, marked)
            for source in SOURCES:
                cut, prefix = flight(cold, ids, source)
                crosses = [
                    interrogate(cut, ids, release, pilot)
                    for release in (False, True)
                    for pilot in (False, True)
                ]
                panels.append(
                    dict(
                        priority=priority,
                        marked=marked,
                        source=source,
                        prefix=prefix,
                        crosses=crosses,
                    )
                )
    return panels


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    data = run(5)
    assert data == run(9)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as output:
            output.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("96 late selections and controls reproduced on both physical collars.")
