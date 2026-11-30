"""Check the blind bank, both majority gates and the counted complement."""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent


def test_mass_blind_receiver_ledger():
    receipt = json.loads((HERE/"records.json").read_bytes())
    n = receipt["shots_per_bank"]
    exchange_passes = 0
    transferred = 0
    total = 0
    assert len({tuple(origin) for origin in receipt["unblinding_key"].values()}) == 18
    for station in receipt["stations"]:
        assert station["standards"]["spinor_turn_plus"] == [0, n, 0]
        assert station["standards"]["pair_comparison_plus"] == [n, 0]
        for line, counts in enumerate(station["standards"]["receiver_charge_and_line"]):
            assert np.sum(counts) == n
            assert counts[0][3+line] == n
        assert set(receipt["unblinding_key"]) == set(station["blind_cards"])
        for card in station["blind_cards"].values():
            marginals = {}
            for cadence, row in card["recorded"].items():
                assert row["turn_plus"] == [n, n, n]
                output = np.array(row["daughter_laws"])
                assert output.sum() == n
                transferred += output[:, :, :3, 3:].sum()
                total += output.sum()
                marginals[cadence] = output.sum(axis=(0, 1, 3))
                route = row["exchange"]
                arrived = sum(route["completed_by_word_and_route_signs"])
                assert arrived + sum(map(sum, route["route_stops"])) == n
                if cadence == "orbital_each":
                    table = np.array(row["intermediate_and_terminal_laws"])
                    np.testing.assert_array_equal(table.sum(axis=(2, 3)), output)
                    assert 0 < sum(route["comparison_plus"]) < arrived
                else:
                    assert sum(route["comparison_plus"]) == arrived
                    exchange_passes += arrived
                verdict = card["decoder"][cadence]
                assert verdict["charge"] and not verdict["nominated"]
                assert not any(verdict[k] for k in ("spin", "exchange", "daughter"))
            assert np.max(abs(marginals["each"] - marginals["terminal"]))/n < .01
            assert np.max(abs(marginals["orbital_each"] - marginals["terminal"]))/n > .01
    assert transferred == 0
    assert total == 113_246_208
    assert exchange_passes == 9_438_285
