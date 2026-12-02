"""Replay the registered crossing, both field laws and their observer records."""
import argparse
import json
from pathlib import Path

from . import flux_closure, flux_completion, flux_history, flux_readout


RECEIPT = Path(__file__).with_name('flux_audit.json')


def run():
    return {'native_registered_crossing': flux_closure.run(),
            'boundary_counter': flux_completion.run(),
            'passive_port_reader': flux_readout.run(),
            'repeated_circuit': flux_history.run()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--record', type=Path, help='write the canonical receipt to a new file')
    args = parser.parse_args()
    payload = json.dumps(run(), sort_keys=True, indent=2, allow_nan=False) + '\n'
    if args.record:
        with args.record.open('x', encoding='utf-8', newline='\n') as stream:
            stream.write(payload)
    elif payload != RECEIPT.read_text(encoding='utf-8'):
        raise SystemExit('the recomputed flux audit differs from the canonical receipt')
    else:
        print('Verified the crossing, two continuations, port readings and circuit memory.')


if __name__ == '__main__':
    main()
