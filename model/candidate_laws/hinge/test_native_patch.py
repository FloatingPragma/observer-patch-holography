"""Every native gateway and both ends of a complete marked programme."""

from random import Random

from . import law, memory, native_patch as native
from .refinement import matched_opening, parent_reading
from .seam_refinement import ask, segment, rotations
from .signed_service import PATCH, Service, block, decode


def test_all_pulses_and_both_halves():
    assert native.certify() == (7200, 2880)


def test_refined_delivery():
    small, big = native.atlas()
    levels = (small[0], big[0])
    s, f = levels
    raw = law.opening(s, 321)
    refined = matched_opening(s, f, raw)
    coarse, _, _ = law.settle(s, raw)
    fine, _, counts = law.settle(f, refined)
    first = law.step(f, fine, law.start(f, counts))
    second = law.step(f, fine, first)
    for i, signs in enumerate(coarse):
        r = parent_reading(first[4 * i + 3], second[4 * i + 3])
        assert r.settled == tuple(signs)
    # Each event has a fixed parent query and authors. A chart change of the
    # internal register must be undone before its mark is copied.
    requests = list(block(3))
    expected = Service(requests, 321)
    original = list(expected.run())
    books = [[] for _ in range(80)]
    coin = Random(321)
    new = []
    stale = 0
    register = memory.blank(5)
    for index, cmd in enumerate(requests):
        if cmd.reset:
            register = memory.blank(5)
        path = (index % 2,)
        w, register = ask(levels, register, cmd, path, coin)
        p = "XYZ*".index(cmd.axis)
        if p < 3:
            forward, inverse = rotations(levels, cmd, path)
            j = PATCH.index(cmd.sender)
            local = cmd.axis.translate(forward[j])
            assert local.translate(inverse[j]) == cmd.axis
            stale += int(local != cmd.axis)
        posts = [(cmd.sender, cmd.other, p, w)]
        if max(cmd.sender, cmd.other) > 1:
            h = min(cmd.sender, cmd.other)
            posts.append((h, 1 - h, p + 4, w))
        for i, j, port, sign in posts:
            # A real physical pulse for each post. A copied page retains
            # the parent frame label and is never a new signed interaction.
            u, _, v, _ = segment(levels, i, j, path)
            left, right = native.frames(big, u, v)
            x = native.actuator.send(
                port, sign, left, native.actuator.motor.P - native.actuator.motor.phi
            )
            y = x[[left.index(k) for k in right] + [12]]
            event = len(new)
            for child, word, frame in [(u, x, left), (v, y, right)]:
                code = native.actuator.decode(native.actuator.meter(word), frame)
                books[child].append((event, (u // 4, v // 4, *code)))
            assert books[u][-1] == books[v][-1]
            new.append(books[u][-1][1])
    assert stale > 0 and new == original
    pooled = {}
    for i in PATCH:
        joined = sorted(
            item for child in range(4 * i, 4 * i + 4) for item in books[child]
        )
        assert len(set(n for n, _ in joined)) == len(joined)
        pooled[i] = [page for n, page in joined]
        assert pooled[i] == expected.journals[i]
    assert list(decode(pooled[0])) == list(decode(pooled[1]))
    assert len(new) == 694
