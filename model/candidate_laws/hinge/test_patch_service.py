"""Compare eight independent registers, both authors and every parent prefix."""

from collections import Counter
import pytest

from . import law, native_patch
from .patch_service import PatchService
from .refinement import matched_opening, parent_reading
from .signed_service import PATCH, Service, block, decode


def test_distributed_patch():
    levels = native_patch.atlas()
    s, f = (level[0] for level in levels)
    raw = law.opening(s, 321)
    coarse, _, _ = law.settle(s, raw)
    fine, _, counts = law.settle(f, matched_opening(s, f, raw))
    first = law.step(f, fine, law.start(f, counts))
    second = law.step(f, fine, first)
    for i, signs in enumerate(coarse):
        assert parent_reading(first[4*i+3], second[4*i+3]).settled == tuple(signs)
    requests = tuple(block(3))
    bits = [n % 2 for n in range(len(requests))]
    refined = PatchService(levels, requests, 321)
    for n, bit in enumerate(bits):
        refined.step(n, bit)
    original = Service(requests, 321)
    assert len(list(original.run())) == 694
    assert sum(map(len, refined.external)) == 1388
    for u, journal in enumerate(refined.external):
        for v in set(peer for peer, _ in journal):
            assert [p for j, p in journal if j == v] == [
                p for j, p in refined.external[v] if j == u
            ]
    internal = Counter(item for book in refined.internal for item in book)
    assert len(internal) == 3072 and set(internal.values()) == {2}
    for h in PATCH:
        prefix = []
        assert prefix == original.journals[h][:0]
        for page in refined.journal(h, bits):
            prefix.append(page)
            assert prefix == original.journals[h][:len(prefix)]
        assert prefix == original.journals[h]
    expected = list(decode(refined.journal(0, bits)))
    assert expected == list(decode(refined.journal(1, bits)))
    for u, book in refined.books.items():
        assert book.done == len(requests) == 512
        assert book.state == original.books[u // 4].state
        assert book.coin.getstate() == original.books[u // 4].coin.getstate()
        assert refined.retained[u] == [
            (n, "XYZ*".index(cmd.axis), w) for n, (cmd, w) in enumerate(expected)
        ]
    u = next(u for u in range(4) if refined.external[u])
    refined.external[u].pop()
    with pytest.raises(ValueError, match="Missing page"):
        list(refined.journal(0, bits))


def test_lost_internal_occurrence():
    service = PatchService(native_patch.atlas(), block(3), 321)
    # Withhold one corner's first post. No other book may fill its gap.
    service.spread = lambda source: None
    service.step(0, 0)
    del service.spread
    with pytest.raises(ValueError, match="Stale|Missing"):
        service.step(1, 1)
