"""Reproduce the registered Ramsey records and the sharp-source readout on the cell."""
import argparse
import json
from pathlib import Path

from . import face_probe, law, source_reader


RECEIPT = Path(__file__).with_name('probe_records.json')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--record', type=Path, help='write the canonical result to a fresh path')
    args = parser.parse_args()
    result = {'ramsey': {s.name: face_probe.joint_run(s) for s in law.FRAMED},
              'sharp_source_reader': source_reader.run()}
    payload = json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + '\n'
    if args.record:
        with args.record.open('x', encoding='utf-8', newline='\n') as stream:
            stream.write(payload)
    elif RECEIPT.read_text(encoding='utf-8') != payload:
        raise SystemExit('the registered source and charged probe records differ from the replay')
    else:
        print('Verified both Ramsey menus and the charged readout of every legal one-cell source.')


if __name__ == '__main__':
    main()
