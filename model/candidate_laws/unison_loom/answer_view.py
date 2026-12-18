"""Build the local two-trip comparison from the published relay record."""
import json
from pathlib import Path
import sys

from .law import HERE


def render():
    report = json.loads((HERE/'answers.json').read_text())
    row = report['records']['L2-6093']
    data = dict(ring=row['ring'], clocks=report['hands']['signs'],
                pair=row['anchored'][0], placement=row['placement'])
    return (HERE/'answer_template.html').read_text().replace(
        'LOOM_ANSWER_DATA', json.dumps(data, separators=(',', ':')))


if __name__ == '__main__':
    Path(sys.argv[1]).write_text(render())
