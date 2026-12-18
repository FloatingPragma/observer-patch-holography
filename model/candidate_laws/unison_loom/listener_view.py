"""Step through the single-loop comparison using only delivered measurements and scores."""
import argparse
import json
from pathlib import Path

import numpy as np

from . import clock_fit
from .law import HERE
from .latency import packet


def render():
    item = json.loads((HERE/'visibility.json').read_bytes())['listener']
    info,tape,*_ = packet(item['sphere'])
    if (item['corner'] not in info['faces'][item['home']] or
            not np.array_equal(tape['rate'][:60,item['corner']],item['readings'])):
        raise ValueError('wrong loop')
    hands = clock_fit.observations(item['sphere'],json.loads((HERE/'manifest.json').read_text()),stop=60)
    item['hands'] = [[int(x['write']),int(x['end']),int(x['age']),bool(x['plus'])]
                     for x in hands if x['origin']==item['home']]
    item['unit'] = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']/np.log(3)
    return (HERE/'listener_template.html').read_text().replace(
        '/* OBSERVATIONS */null',json.dumps(item,allow_nan=False,separators=(',',':')))


if __name__=='__main__':
    arg = argparse.ArgumentParser()
    arg.add_argument('output',type=Path)
    arg.parse_args().output.write_text(render())
