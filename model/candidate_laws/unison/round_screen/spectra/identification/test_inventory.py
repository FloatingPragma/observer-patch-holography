"""The registered pulse copy has the same load journal as the no-pulse campaign."""
from model.candidate_laws.unison import pair_inventory
from model.candidate_laws.unison.round_screen import receive


def test_published_pair_census():
    log, tape, receipts = receive.both(1803)
    receive.loads(log, tape)
    assert receipts['first']['active_sha256'] == receipts['last']['active_sha256']
    row = pair_inventory.assess(log)
    assert (row['pairs'], row['excess'], row['holds']) == (47, -6, 28434)
    assert row['stationary'] == '1.537e-13'
    assert row['rejected_through'] == [393, 0]
