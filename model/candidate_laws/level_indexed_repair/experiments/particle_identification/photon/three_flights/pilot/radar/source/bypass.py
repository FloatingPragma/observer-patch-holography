"""Check the route that avoids the prepared turning site."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "acquire.py"))
PATH = (
    1950,
    1945,
    1932,
    1935,
    1930,
    2021,
    2044,
    2047,
    2042,
    2037,
    1994,
    2011,
    2014,
    2013,
    1988,
    1991,
    1984,
    1601,
    160,
)


def acquire(width):
    ref, _, closing = P["design"]["find"]()
    science = P["design"]["base"][2, 1]
    chart = P["physics"]["chart"]
    nodes = set(ref + closing + science) | set(PATH) | set(chart(P["EMITTER"])) | {164}
    for _ in range(width):
        nodes |= {v for u in nodes for v in chart(u)}
    mesh = P["physics"]["native_map"](nodes)
    loc = {2 * h + k: 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    out = {}
    for vacant in (False, True):
        for stimulus in (False, True):
            for k, muted in ((2, False), (5, False), (2, True)):
                key = f"2/1/{int(vacant)}/{int(stimulus)}/{k}/{int(muted)}"
                out[key] = P["run"](
                    mesh, loc, science, vacant, stimulus, k, muted, PATH
                )
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once.")
    data = acquire(2)
    assert data == acquire(3)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "bypass.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(data), "source-bypassing controls on both collars")
