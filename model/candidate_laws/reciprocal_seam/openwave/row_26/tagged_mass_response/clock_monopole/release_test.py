"""Predict the released clocks' own radius records from the registered optical appointments."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from .clock_mass import experiment
from .release_comparison import check


HERE = Path(__file__).resolve().parent
TAPE = HERE.parents[4] / 'interval_echo_published_records/spherical_dust/exterior_reader.json'


def run():
    source = json.loads(TAPE.read_bytes())
    assert source['proper_tick'] == 2**-44
    readings = {}
    for name in ('ordinary', 'held', 'light_alone_collar_blind'):
        data = source['readouts'][name]
        readings[name] = dict(
            emitted=data['emitted_inner_ticks'], received=data['received_outer_ticks'],
            outgoing_error=data['signed_rays'][-1]['outbound_error_upper'],
            releases={mass: {label: dict(clock_ticks=row['probe_proper_ticks'],
                radius_ticks=row['radius_ticks'], error=row['radius_error_upper_by_refinement'][-1])
                for label, row in trials.items()} for mass, trials in data['released_clocks'].items()})
    # Both radii in the unblinded release/clock check are surveyed. The initial
    # optical inversion is a different apparatus and hides its two radii.
    masses = {name: item['mass_length'] for name,item in experiment()['arms'].items()}
    results = check(dict(radii=source['areal_radii'], tick_exponent=-44, arms=readings), masses)
    return dict(release_tape_sha256=sha256(TAPE.read_bytes()).hexdigest(), results=results)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    result = run()
    if args.verify:
        assert result == json.loads((HERE/'release-test.json').read_bytes())
        print('Twelve release appointments and the split optical/massive control passed.')
    else:
        print(json.dumps(result, indent=2))
