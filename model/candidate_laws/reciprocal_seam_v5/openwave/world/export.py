"""Send the official chart inputs to the optional Collider reader."""

import json

from .frames import frames
from .records import stream, tables


def export():
    homes, ((x, a), (y, b)) = tables()
    _, views = frames()
    rows = []
    for i, (name, obs) in enumerate(homes.items()):
        rows.append(
            [
                name,
                obs["load"],
                obs["versions"],
                obs["ports"],
                [*x[i].tolist(), int(y[i, 2])],
            ]
        )
    return {
        "panel": list(map(int, stream.PANEL)),
        "manifest": stream.PIN,
        "rows": rows,
        "anchors": [[*p.tolist(), int(b[i, 2])] for i, p in enumerate(a)],
        "views": [v for chart, j, v in views],
    }


if __name__ == "__main__":
    print(json.dumps(export()))
