"""Bounded integer camera effects at four exchange-clock units.

Full regeneration runs the existing fixed-point Chebyshev recurrence, not a
floating matrix exponential. The small receipt permits a separate score replay.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from ..source_implication.beam_response import measure as camera
from ..source_implication.directional_stress.traction.certificate import four_tick_columns
from ..source_implication.full_algebra import native_precision as native

HERE = Path(__file__).resolve().parent


def run():
    board = native.iso.pairing.formation.federation(1)
    route = native.iso.pairing.formation.region(board)
    rings = camera.screens(board, route)
    coefficient = native.prior.weights()[7]
    unit = native.prior.FRAC
    data = {}
    for q in (-1, 1):
        blocks = []
        for parity in (False, True):
            h = native.generator(board, route, q, parity)
            wave = four_tick_columns(h, camera.indices(rings[1]),
                                     camera.indices(rings[0]), coefficient)
            panels = wave.reshape(2, 5, 4, 5, 4).transpose(0, 1, 3, 2, 4)
            real, imag = panels
            er = real.swapaxes(-1, -2) @ real + imag.swapaxes(-1, -2) @ imag
            ei = real.swapaxes(-1, -2) @ imag - imag.swapaxes(-1, -2) @ real
            assert np.array_equal(er, er.swapaxes(-1, -2))
            assert np.array_equal(ei, -ei.swapaxes(-1, -2))
            blocks.append(dict(real=er.astype(str).tolist(), imag=ei.astype(str).tolist()))
        data[str(q)] = blocks
    mean_nums, mean_unit, mean_error = native.exact_effects()
    sources = [Path(__file__), Path(native.__file__), Path(native.prior.__file__),
               Path(__import__(four_tick_columns.__module__, fromlist=['x']).__file__)]
    root = HERE.parents[2]
    return dict(denominator=str(unit**2),
                native_wave_block_operator_error_upper='1e-19',
                pixel_effect_operator_error_upper='3e-19',
                clock_appointment='four exchange units; coefficient prior.weights()[7]',
                pixel_order='parity, detected pixel, emitted pixel, output head matrix entry',
                charges=data,
                mean_range_effects=dict(numerators=mean_nums.astype(str).tolist(),
                    denominator=str(mean_unit), operator_error_upper=str(mean_error),
                    convention='range = 3I + (real + i imag) / denominator; ordering route, parity, complex part, head indices'),
                source_hashes={str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = run()
    path = HERE / 'pixel_effects.json'
    if args.write:
        path.write_text(json.dumps(result, indent=2) + '\n')
    else:
        assert result == json.loads(path.read_text())
    print('Native integer pixel effects verified: two charges, two parities, 25 pixels each.')
