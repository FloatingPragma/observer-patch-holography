"""Reproduce the framed gateway comparison on local port and reference instruments."""
import argparse
import json
from pathlib import Path

from . import gateway_records, gateway_reference, gateway_strength, gateway_write


RECEIPT = Path(__file__).with_name('gateway_channel.json')


def run():
    return {
        'endpoint_ports': gateway_records.run(),
        'intact_reference': gateway_reference.run(),
        'repair': gateway_write.write_audit(),
        'split_pair': gateway_write.coincidence_audit(),
        'pointer_strength': gateway_strength.strength_audit(),
        'split_after_weak_pointers': gateway_strength.split_pair_survival(),
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--record', type=Path, help='write the complete result to a fresh path')
    args = parser.parse_args(argv)
    result = run()
    if args.record:
        with args.record.open('x', encoding='utf-8', newline='\n') as stream:
            stream.write(json.dumps(result, indent=1, allow_nan=False) + '\n')
    else:
        stored = json.loads(RECEIPT.read_text(encoding='utf-8'))
        if json.dumps(stored, sort_keys=True, allow_nan=False) != json.dumps(result, sort_keys=True, allow_nan=False):
            raise SystemExit('gateway channel receipt differs from the computed result')
        print('Verified the framed gateway port, reference, repair and pointer-strength results.')


if __name__ == '__main__':
    main()
