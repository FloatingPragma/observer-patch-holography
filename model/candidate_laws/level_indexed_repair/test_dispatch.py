"""The dispatch experiment keeps issue order separate from elapsed time."""
from fractions import Fraction
import json
from pathlib import Path
from runpy import run_path
import subprocess
import sys


HERE = Path(__file__).parent / 'experiments'
LEVEL4 = HERE / 'common_readings/dispatch'
LEVEL202 = HERE / 'collective_current/phase_transport/paired_clock/period_bounds/dispatch'


def test_held_reply():
    # Only the prefix of three other readers, physically cut before Ada pays.
    code = """
import json, sys
from pathlib import Path
sys.path.insert(0, '.')
from prefix import acquire, earlier
bank = acquire(1477)
spec = json.loads(Path('prefix.json').read_text())[0]
words = {int(u): iter(bank.words(int(u))[:n]) for u, n in spec['cut'].items()}
p = earlier(bank.a, words, int(bank.words(0)[0] & 7))
assert p['predictions'] == [2439] and p['launch'] == 2437
assert bank.front[1, 2434] < 2437 <= bank.front[1, 2435]
assert bank.front[0, 2437] < 2436 <= bank.front[0, 2438]
"""
    subprocess.run([sys.executable, '-IB', '-c', code], cwd=LEVEL4, check=True)


def test_recorded_controls():
    rows = json.loads((LEVEL4 / 'results.json').read_text())
    assert len(rows) == 3
    for r in rows:
        assert len(r['cases']) == 9
        for p in r['cases'].values():
            assert p['possible'] == p['completed'] == [p['receipt']]
            assert p['full_group'] != p['receipt']
        total, _, immediate, complete = r['rank_counts']['three']
        assert immediate == complete == total
    extra = [v for p, v in rows[0]['window'].items() if p != '7']
    assert sum(v['calls'] for v in extra) == 26608
    assert sum(v['beyond_window'] for v in extra) == 104
    assert sum(sum(v['intervening'].values()) for v in extra) == 909886
    assert all(v['final_credit'] == 0 for v in extra)
    assert len(rows[0]['indirect']) == 42
    assert len(rows[0]['direct_misses']) == 6
    held = json.loads((LEVEL4 / 'prefix.json').read_text())[3:]
    assert [sum(len(p['predictions']) == n for p in held) for n in range(3)] == [6, 8, 2]


def test_period_ratios():
    check = run_path(str(LEVEL202 / 'dispatch.py'))['check']
    ratios = check()
    assert ratios['books'] == (Fraction(5, 6), Fraction(11, 9))
    assert ratios['both late'] == (Fraction(7, 8), Fraction(15, 13))


def test_flight_bounds():
    assert run_path(str(LEVEL202 / 'flight.py'))['check']() == 226
    run_path(str(LEVEL202 / 'all_periods.py'))['check']()
    count, bounds = run_path(str(LEVEL202 / 'all_contacts.py'))['check']()
    assert count == 8436
    assert bounds[2, 2, 2] == bounds[1, 1, 4] == Fraction(1, 72)
    assert bounds[4, 1, 1] == bounds[1, 4, 1] == Fraction(1, 96)
    run_path(str(LEVEL202 / 'waiting.py'))['check']()


def test_clock_alternatives():
    run_path(str(LEVEL202 / 'offsets.py'))['check']()
    run_path(str(LEVEL202 / 'energy.py'))['check']()


def test_reversed_return():
    subprocess.run([sys.executable, '-IB', 'priority.py'], cwd=LEVEL202, check=True)


def test_registered_returns():
    assert run_path(str(LEVEL202 / 'relay.py'))['check']() == [48, 24, 72]


def test_missed_turns():
    report = run_path(str(LEVEL202 / 'optical.py'))['check']()
    assert (report['transfers'], report['issues']) == (8436, 116)
    assert report['ceilings'] == {Fraction(3, 100): Fraction(23, 200),
                                  Fraction(51, 100): Fraction(3, 200)}


def test_projected_intake_clock():
    assert run_path(str(LEVEL202 / 'intake.py'))['check']() == [32, 32, 32, 0, 32]


def test_memory_needed_on_driven_and_free_clocks():
    assert run_path(str(LEVEL202 / 'memory.py'))['check']() == 8090


def test_neighbours_predict_n():
    base = LEVEL202 / 'exterior_clock'
    assert run_path(str(base / 'check.py'))['check']() == 8090
    run_path(str(base / 'pair.py'))['check']()


def test_swapped_tours():
    check = run_path(str(LEVEL202 / 'paired_tours/check.py'))['check']
    total, changes, ab, ba = check()
    assert (total, changes) == (9218, (41, 33, 41, 30))
    assert ab[0][33363969][1] == (292, 339, 340)
    assert ba[0][33363969][1] == (292, 311, 312)
    assert ab[1] == ba[1]


def test_inferred_empty_intake():
    check = run_path(str(LEVEL202 / 'intake_clock/clock.py'))['check']
    assert check() == (21312, 19)


def test_single_neighbour():
    run_path(str(LEVEL202 / 'leaf_clock/check.py'))['check']()
    run_path(str(LEVEL202 / 'leaf_clock/marked.py'))['check']()


def test_native_peer_acknowledgements():
    check = run_path(str(LEVEL202 / 'paired_tours/peers.py'))['check']
    assert check() == (55308, 24)


def test_two_replies_before_next_issue():
    assert run_path(str(LEVEL202 / 'paired_tours/double.py'))['check']() == 64


def test_ordinary_intake_rank():
    assert run_path(str(LEVEL202 / 'paired_tours/rank.py'))['check']() == 64


def test_priority_transfer():
    data = json.loads((LEVEL4 / 'reorder.json').read_text())
    rows = data['partners']
    assert sum(r['calls'] for r in rows.values()) == 26608
    assert sum(r['turn_changed'] for r in rows.values()) == 15514
    assert sum(r['arrival_changed'] for r in rows.values()) == 22501
    assert data['possible'] == {'1': 4054, '2': 6666, '3': 15888}
    assert data['shift'] == {'-1': 115, '0': 4107, '1': 6551, '2': 15835}
    assert rows['25']['example'] == [2432, 2433, 2448, 2450, 2448, 2450]


def test_outgoing_issue():
    launch = json.loads((LEVEL4 / 'launch.json').read_text())
    assert launch['changed']['first_issue'] == 4379
    assert launch['changed']['first_mark'] == 1545
    assert sum(launch['waits']['close']) == 26608
    assert len(launch['waits']['close']) == 23
    assert launch['ordinary']['first_issue_absent'] == 8734


def test_reply_wait():
    assert run_path(str(LEVEL202 / 'intake_clock/echo.py'))['check']() == (12, 40)


def test_conserved_price():
    assert run_path(str(LEVEL202 / 'outlet_value/check.py'))['check']() == 9224


def test_paid_jobs_predict_free_returns():
    path = LEVEL202 / 'work_return'
    assert run_path(str(path / 'waits.py'))['check']() == ((1296, 348, 92, 24), 360986)
    assert run_path(str(path / 'prices.py'))['check']() == (1876, 77, [0, 0, 1, 0]*2)


def test_burst_acknowledgements():
    counts = run_path(str(LEVEL202 / 'work_return/burst.py'))['check']()
    assert counts['same'] == 1584 and counts['separate'] == 5446


def test_inlet_rate_control():
    data = run_path(str(LEVEL202 / 'inlet_clock/check.py'))['check']()
    assert (data['receipts'], data['departures'], data['swaps']) == (14440, 138, 1260)


def test_clock_rate_transfer():
    data = run_path(str(LEVEL202 / 'rate_error/check.py'))['check']()
    assert len(data) == 16
    assert data[19, False, 84] == (Fraction(1, 2), Fraction(139, 286))
    assert data[25, False, 84] == (Fraction(1, 3), Fraction(1, 3))


def test_clock_and_predictor_bounds():
    data = run_path(str(LEVEL202 / 'rate_error/mario.py'))['check']()
    assert data[15, 12][:2] == (Fraction(1, 2), Fraction(3, 4))
    assert data[31, 16][:2] == (Fraction(5, 8), Fraction(13, 16))


def test_two_frozen_clock_predictions():
    result = run_path(str(LEVEL202 / 'rate_error/extension.py'))['check']()
    assert result == {19: 101, 25: 99}


def test_solo_receipts():
    assert run_path(str(LEVEL202 / 'rate_error/singleton.py'))['check']() == [19, 25, 22, 28]


def test_flight_floor_and_clock_error():
    assert run_path(str(LEVEL202 / 'rate_error/delay.py'))['check']() == {
        19: (11900, (203, 203)), 25: (11898, (197, 197)),
        22: (11902, (209, 210)), 28: (11900, (209, 210)),
    }


def test_reflection_on_the_free_train():
    assert run_path(str(LEVEL202 / 'rate_error/reflection.py'))['check']() == {
        19: (75, 2), 25: (82, -4), 22: (75, -4), 28: (79, -4),
    }


def test_one_flight_on_two_mode_records():
    assert run_path(str(LEVEL202 / 'rate_error/two_returns.py'))['check']() == (
        1056, {5: 43, 6: 90, 7: 11},
    )


def test_opposite_span_orders_with_the_same_whole_books():
    assert run_path(str(LEVEL202 / 'rate_error/crossed/read.py'))['check']() == {
        662994: 20460, 1728332: 19486,
    }


def test_same_energy_grids_on_neighbour_times():
    assert run_path(str(LEVEL202 / 'rate_error/crossed/home.py'))['check']() == (1248, 256)


def test_equal_durations_on_all_matched_payments():
    assert run_path(str(LEVEL202 / 'rate_error/equal_flights.py'))['check']() == (
        115971, 119838,
    )
