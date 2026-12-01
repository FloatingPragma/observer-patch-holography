"""Reproduce the framed gateway comparison on local port and reference instruments."""
import argparse
import json
from decimal import Decimal
from pathlib import Path

from . import gateway_records, gateway_reference, gateway_strength, gateway_write


RECEIPT = Path(__file__).with_name('gateway_channel.json')


def _receipt_value(text):
    def unique_fields(items):
        fields = dict(items)
        if len(fields) != len(items):
            raise ValueError('duplicate field in gateway receipt')
        return fields

    def nonfinite(token):
        raise ValueError(f'nonfinite gateway receipt number: {token}')

    # Distinguish counts, booleans and measured decimals. Parsing a stored
    # decimal as a float can round a different published number to the same value.
    return json.loads(text, object_pairs_hook=unique_fields, parse_constant=nonfinite,
                      parse_int=lambda s: (int, int(s)), parse_float=lambda s: (Decimal, Decimal(s)))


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
        stored = _receipt_value(RECEIPT.read_text(encoding='utf-8'))
        if stored != _receipt_value(json.dumps(result, allow_nan=False)):
            raise SystemExit('gateway channel receipt differs from the computed result')
        print('Verified the framed gateway port, reference, repair and pointer-strength results.')


if __name__ == '__main__':
    main()
