"""Close the four assignments independently and check the sharp voting bound."""

import base64
import hashlib
from itertools import product
import zlib

import numpy as np

from ...chime import sphere
from ...unison.candidate import appointments
from ...unison_loom import reader
from ..field_forecast import signs
from ..paired_signals import choice
from . import audit, interaction, survey
from .test_return import archive  # noqa: F401


def test_rebuild(archive):
    info, tape, _, _ = archive
    m = reader.layout(info)
    words = sphere._codes(info).reshape(m.n, -1, 3)
    bits = tape['lo'] > tape['hi']
    t, e = interaction.event(info, words, bits)
    assert (t, e) == (19, 89)
    launch, relay, sources = interaction.stations(info, e)
    assert launch.closest == 2
    assert not np.any(launch.force.any(axis=0) & relay.force.any(axis=0))
    z, even = signs.first(info, tape)
    pos, neg, _ = survey.orientations(z, even, sources)
    visits, order, index, _, _ = appointments(info)
    paths = interaction.alternatives(info, m, words, bits, choice.gains(m, words), t, e)
    for angle, b in product((pos, neg), (0, 1)):
        coins = bits.copy()
        coins[0] = angle > 0
        coins[t, e] = b
        changed = np.empty_like(words)
        loads = np.asarray(info['initial_loads'], dtype=np.uint8)
        stages = sphere._layers(order, visits, False)
        for i in range(len(bits)):
            changed[:, i] = sphere._pass(loads, stages, coins[i, index].astype(np.uint8))
            assert int((loads == 0).any())+2*int((loads == 2).any()) == info['stop_flags'][i+1]
        np.testing.assert_array_equal(changed[:, :t], words[:, :t])
        np.testing.assert_array_equal(changed[:, t+2:], words[:, t+2:])
        raw = changed.tobytes()
        alternative = dict(info, records=base64.b64encode(zlib.compress(raw)).decode(),
                           records_sha256=hashlib.sha256(raw).hexdigest())
        assert interaction.event(alternative, changed, coins) == (t, e)
        drive = choice.gains(m, changed)
        pair = interaction.alternatives(alternative, m, changed, coins, drive, t, e)
        np.testing.assert_array_equal(pair, paths)
        np.testing.assert_array_equal(drive[:t+32], paths[1-b])


def test_additive_limit():
    wave = np.array([[0.], [1.], [-1.]])
    forecasts = [wave, -wave, -wave, wave]
    votes = []
    for a, b in product((1, -1), repeat=2):
        full = interaction.returning(*forecasts, (a*b)*wave, a, b)
        assert full['interaction'] == 1
        additive = interaction.returning(*forecasts, (a+b-1)*wave, a, b)
        votes.append(additive['interaction'])
    assert sorted(votes) == [-1, 1, 1, 1]
    result = interaction.report([((19, 89), dict(interaction_loop=x)) for x in votes])
    assert result['tests']['interaction_loop']['chance'] == .75


def test_withheld_bits_and_removed_interaction():
    rng = np.random.default_rng(42)
    base, left, right, mixed = rng.normal(size=(4, 32, 4))
    forecasts = np.stack([base+a*left+b*right+a*b*mixed
                          for b in (1, -1) for a in (1, -1)])
    for i, y in enumerate(forecasts):
        decoded = audit.contrasts(forecasts, y+1.5)
        assert decoded['nearest'] == i
        assert audit.grade(decoded, i)['original'] == 1
        assert audit.grade(decoded, i ^ 1)['nearest'] == 0
    blank = audit.contrasts(forecasts, np.zeros_like(base))
    assert blank['parity'] == blank['blank']
    assert sum(audit.grade(blank, i)['original'] for i in range(4)) <= 3
