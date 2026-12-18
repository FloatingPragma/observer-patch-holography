"""Make a self-contained replay of the terminal sign and the timing control."""
import json
from pathlib import Path
import sys

from .law import HERE


def render():
    data = {key:json.loads((HERE/('seal_'+key+'.json')).read_bytes())['records']
            for key in ['clock','wait']}
    return (HERE/'seal_template.html').read_text().replace(
        'LOOM_SEAL_DATA',json.dumps(data,separators=(',',':')))


if __name__=='__main__':
    Path(sys.argv[1]).write_text(render())
