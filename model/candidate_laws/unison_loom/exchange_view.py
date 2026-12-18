"""Make a standalone reader of the recorded comparisons and conditional bounds."""
import json
from pathlib import Path
import sys

from .travel import HERE
from .rim_range import BITS


def render():
    rows = json.loads((HERE/'exchange_range.json').read_bytes())
    text = (HERE/'exchange_template.html').read_text()
    return text.replace('ARCHIVE',json.dumps(rows,separators=(',',':'))).replace(
        'CAPACITY',str(BITS))


if __name__=='__main__':
    Path(sys.argv[1]).write_text(render())
