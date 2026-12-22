"""The registered pulse copy has the same load journal as the no-pulse campaign."""
import pytest

from model.candidate_laws.unison import pair_inventory
from model.candidate_laws.unison.round_screen import receive
from model.candidate_laws.unison.round_screen.spectra.identification import inventory


def test_published_pair_census():
    log, tape, receipts = receive.both(1803)
    receive.loads(log, tape)
    assert receipts['first']['active_sha256'] == receipts['last']['active_sha256']
    row = pair_inventory.assess(log)
    assert (row['pairs'], row['excess'], row['holds']) == (47, -6, 28434)
    assert row['stationary'] == '1.537e-13'
    assert row['rejected_through'] == [393, 0]


def test_inventory_requires_matching_delivery(monkeypatch, tmp_path):
    log, tape, hands, receipt = receive.load_with_hands(1803)
    source = dict(run='L2-1803', active=receipt['active_sha256'])
    monkeypatch.setattr(inventory.archive, 'reports',
                        lambda *_: (log['faces'], tape, None, hands, source))

    def load(seed, *, folder):
        assert seed == 1803 and folder == tmp_path / 'unforced' / 'L2-1803'
        return log, tape, receipt

    monkeypatch.setattr(receive, 'load', load)
    result, signs, record = inventory.delivered(tmp_path, 2, 1803)
    assert result is log and signs is hands and record == source
    source['active'] = 'other'
    with pytest.raises(ValueError, match='different deliveries'):
        inventory.delivered(tmp_path, 2, 1803)
