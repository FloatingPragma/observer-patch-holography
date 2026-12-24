"""Write an offline reader for every owner's withheld seal and the comparison."""
from pathlib import Path
import json
import sys

from .clock import HERE


def document():
    def read(name):
        return json.loads((HERE/(name+'.json')).read_bytes())
    histories = read('manifest')
    seals, meetings = read('seal'), read('meeting')
    forecast = read('clock')['histories']
    bounds = {**read('profile'), **read('repeat')}
    data = {}
    for k, v in histories.items():
        meeting = meetings[k]
        data[k] = dict(rows=seals[k]['rows'], stopped=seals[k]['stopped_impossible'],
                       writes=v['writes'], checked=forecast[k]['signs'],
                       receivers=[r['receiver'] for r in v['receipts']],
                       digest=v['receipts'][0]['active_sha256'],
                       before=list(bounds[k]['branches']) if k in bounds else None,
                       after=meeting.get('joint_remaining'), conservative=meeting.get('remaining'))
    return (HERE/'viewer.html').read_text().replace(
        'SPINDLE_RECORDS', json.dumps(data, separators=(',', ':')))


if __name__ == '__main__':
    Path(sys.argv[1]).write_text(document())
