"""Replay the full cubic measurement or a changed physical phase standard."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from ...row_20.three_guides.apparatus import make_guides, displacement_probability
from ..bulk_dispersion.gate import BETA
from .coincidence import local_test
from .readout import histories
from .spectrum import calibrated_source, comparisons, independent_cube

HERE = Path(__file__).resolve().parent


def measure():
    diffusion, calibration = displacement_probability()
    out = dict(moving_contact_probability=diffusion, calibration=calibration,
               design_sha256=hashlib.sha256((HERE/'DESIGN.md').read_bytes()).hexdigest(),
               coincidence=local_test(), small_full_cube_errors=independent_cube(), boards={})
    assert max(out['coincidence']['full_code_operator_errors']) < 1e-12
    for level in (0, 1):
        guides = make_guides(level)
        radius = (len(guides[0])-1)//2
        field, bank = calibrated_source(radius, guides, diffusion,
                                        [np.random.default_rng(s) for s in (314107, 314117)])
        bank['through_absorption'] = histories(guides, radius, field)
        settings = {name:comparisons(radius, field, exchange)
                    for name, exchange in [('sharp', BETA), ('balanced', np.pi/2)]}
        out['boards'][str(radius)] = dict(guide_sha256=hashlib.sha256(np.asarray(guides, dtype='<i4').tobytes()).hexdigest(),
                                          source=bank, exchanges=settings)
    return out


def close(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in a:
            close(a[k], b[k])
    elif isinstance(a, list):
        assert len(a) == len(b)
        for x, y in zip(a, b, strict=True):
            close(x, y)
    elif isinstance(a, float):
        np.testing.assert_allclose(a, b, atol=1e-9, rtol=1e-8)
    else:
        assert a == b


if __name__ == '__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('--write', action='store_true')
    cli.add_argument('--mutate', action='store_true')
    args = cli.parse_args()
    if args.mutate:
        err = max(local_test(True)['full_code_operator_errors'])
        print(f'Parked material coincidence hand, code error {err:.6g}')
        raise SystemExit(int(err > 1e-5))
    result = measure()
    path = HERE/'RESULTS.json'
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    else:
        close(result, json.loads(path.read_text()))
    print('Cubic source, angular work and coincidence instrument verified on both guide products.')
