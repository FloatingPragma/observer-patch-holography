"""Local wait, delivery, independent copies and late choices on the actual contacts."""

from itertools import permutations
import json

import numpy as np
import pytest

from . import bell
from .local_protocol import LocalProtocol
from .screen import Screen
from .signed_service import HUBS, LINKS, PATCH, Request, Service, block
from .test_hinge import REFERENCE, as_signs, reference_labels


def wave_at_release(seed):
    s = Screen(0)
    names, rank = reference_labels(s)
    run = REFERENCE["runs"][str(seed)]
    root = int(np.flatnonzero(rank == 0)[0])
    opening = as_signs(s, names, run["opening"])
    return LocalProtocol(s, opening, 8, root=root, rank=rank)


def test_all_requested_settings_are_local():
    s = Screen(0)
    for edge, expected in LINKS.items():
        letters = ["I"] * 5
        for i, j in permutations(edge):
            (k,) = np.flatnonzero(s.across[i] == j)
            letters[PATCH.index(i)] = "XYZ"[k]
        assert "".join(letters) == expected
    for t in range(4):
        requests = list(block(t))
        assert len(requests) == 512
        assert sum(r.reset for r in requests) == 56
        assert all(frozenset((r.sender, r.other)) in LINKS for r in requests)
        assert sum(max(r.sender, r.other) > 1 for r in requests) == 182


@pytest.mark.parametrize("seed", [321, 881])
def test_local_handoff_and_all_timing_branches(seed):
    wave = wave_at_release(seed)
    commands = [r for t in range(4) for r in block(t)]
    service = Service(commands, 360034 + seed, wave=wave)
    assert service.attempt(HUBS) is None
    with pytest.raises(RuntimeError, match="blocked"):
        list(service.run())
    wave.run()
    names = REFERENCE["home_of_screen"]
    sent = REFERENCE["runs"][str(seed)]["sent"]
    for h in range(20):
        for k, j in enumerate(wave.screen.across[h]):
            assert wave.inbox[h][k].arrivals == sent[f"{names[j]},{names[h]}"]
    pages = list(service.run())
    assert len(pages) == 4 * 694
    a, b = service.books
    assert a.done == b.done == len(commands)
    assert (
        a.pending is b.pending is None and a.state == b.state and a.state is not b.state
    )
    assert all(service.journals[h] == [p for p in pages if h in p[:2]] for h in PATCH)
    tape = json.loads(bell.TAPE.read_text())["traces"][f"{seed}/signed"]
    for t in range(4):
        for k, name in enumerate(tape):
            start = 694 * t + 8 * k
            byte = sum((128 >> j) for j in range(8) if pages[start + j][3] > 0)
            assert byte == bytes.fromhex(tape[name])[t]
    assert pages[146][:3] == (3, 1, 1)
    assert pages[147] == (1, 0, 5, pages[146][3])
    assert [names[i] for i in pages[146][:2]] == [5, 1]


def test_pending_copy_blocks_other_contacts_and_retains_old_readings():
    program = (Request(3, 1, "Y", True), Request(2, 0, "Y"), Request(1, 0, "*", True))
    s = Service(program, 119)
    first = s.attempt((1, 3))
    assert first and s.books[0].done == 0 and s.books[1].done == 1
    assert s.attempt((0, 2)) is None and s.attempt((1, 3)) is None
    assert s.attempt(HUBS) == (1, 0, 5, first[3])
    assert s.books[0].state == s.books[1].state
    assert len(list(s.run())) == 3
    assert s.journals[3] == [first]
    assert s.journals[0][0][-1] == first[3]


def test_late_choices_and_order_independence():
    requests = list(block(3))[144:195]

    def setting(h, journal):
        return "XYZ"[(h + sum(p[-1] for p in journal)) % 3]

    standard = list(Service(requests, 17).run())
    local = list(Service(requests, 17).run(choose=setting))
    assert local != standard
    for order in permutations(LINKS):
        assert list(Service(requests, 17).run(order=order, choose=setting)) == local
    s = Service(requests, 17)
    seen = []

    def changed(h, journal):
        seen.append((h, len(journal)))
        return "Z"

    assert s.attempt((1, 3), choose=changed) is None and not seen
    assert s.attempt(HUBS, choose=changed)[2] == 2 and seen == [(0, 0)]


def test_both_hubs_decode_without_a_trial_clock():
    from .signed_service import trailing_window, decode

    for width in (1, 2, 3):
        with pytest.raises(ValueError, match="Ambiguous"):
            trailing_window(width)
    # Change the block order, independent of the signed reference.
    req = [cmd for t in (3, 0, 2, 1) for cmd in block(t)]
    s = Service(req, 231)
    pages = list(s.run())
    reports = [page[-1] for page in pages if page[2] < 4]
    expected = list(zip(req, reports))
    for hub in HUBS:
        assert list(decode(s.journals[hub])) == expected
