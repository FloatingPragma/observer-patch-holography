from pathlib import Path
import json
from math import pi, sin

import numpy as np

from . import resolution


def test_clock_and_target():
    base = Path(resolution.__file__).parent
    saved = json.loads((base/'resolution.json').read_text())
    assert saved['longest_writes'] == 138
    assert saved['longest_hand_window'] == 69
    assert saved['summed_home_writes'] == 2*290
    long = max(saved['runs'],key=lambda row:row['observers'][0]['writes'])
    assert resolution.clock(base/'records'/long['key']) == long
    for row in saved['runs']:
        for r in row['observers']:
            assert r['writes']/2 <= r['summed_programmed_share'] <= r['writes']
    y = saved['targets']['electron']
    reference = 2*pi*0.51099895069e6*1.602176634e-19*saved['assigned_seconds']/6.62607015e-34
    np.testing.assert_allclose(y['phase_radians'],reference,rtol=2e-10,atol=0.)
    for target in saved['targets'].values():
        assert target['single_probe_tv_upper']>=sin(target['phase_radians']/2)


def test_resolved_phase_control():
    y = resolution.sensitivity(1, resolution.H_SI/(2*resolution.PLANCK_TIME))
    assert np.isclose(y['phase_radians'],pi)
    assert y['single_probe_tv_upper']==1
