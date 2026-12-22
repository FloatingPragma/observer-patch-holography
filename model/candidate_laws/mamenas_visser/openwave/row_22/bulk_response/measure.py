"""Acquire all enrolled finite colour records and reproduce their checked commitment."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

from . import medium, native, screening, lineage, posting

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[5]
SOURCES=(
    'model/candidate_laws/mamenas_visser/candidate.py',
    'model/executable_model/carrier.py',
    'model/candidate_laws/mamenas_visser/openwave/retained_source_check.py',
    'model/experiments/mamenas_visser_family_measurements/quarks/__main__.py',
    'model/candidate_laws/mamenas_visser/openwave/row_22/colour_clock.py',
    'model/candidate_laws/mamenas_visser/openwave/row_22/gauss_link/DESIGN.md',
    'model/candidate_laws/mamenas_visser/openwave/row_22/static_force_audit/measure.py',
)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def normalize(v):
    if isinstance(v,dict):
        return {key:normalize(val) for key,val in v.items()}
    if isinstance(v,(list,tuple)):
        return [normalize(x) for x in v]
    if isinstance(v,float):
        return round(v,12)
    return v


def encoded(data):
    return json.dumps(normalize(data),sort_keys=True,indent=1,allow_nan=False)+'\n'


def paths(write):
    bindings={'sha256_files_relative_to_repository':{key:digest(ROOT/key) for key in SOURCES},
              'sha256_local_design_inputs':{key:digest(HERE/key) for key in ('DESIGN.md','TEMPORAL_PROTOCOL.md','POSTING_PROTOCOL.md')}}
    mat=medium.run()
    records={'protocol':'OW-22 stationary bulk material and local neutral clouds',
             'observation':'seeded finite-source simulation','native_checks':native.run(),
             'zero_booking_realization':posting.run(mat),'stationary_material':mat,'trajectory_acquisition':lineage.run(),'screening':screening.run()}
    for name,document in [('SOURCES.json',bindings),('RECORDS.json',records)]:
        path=HERE/name
        data=encoded(document)
        if write:
            path.write_text(data)
        elif path.read_text()!=data:
            raise ValueError(f'{name} differs from replay')
        print(f'{name} {digest(path)}')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--write',action='store_true')
    group.add_argument('--check',action='store_true')
    paths(parser.parse_args().write)


if __name__=='__main__':
    main()
