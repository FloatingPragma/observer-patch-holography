"""Display one locally reconstructed response on each charged release."""

from pathlib import Path
import sys
import json
from ..unison import observer
from ..unison_loom.circuit_work.release import load
from .measure import segments
from .instruments import Reader, readaxis, interval, decode, photon
from .recoil import predict, mask
from .carrier import SCALE


def trace(path):
    info, t, _, _ = observer.delivered(*load(path), who=319, corner_bundle=True)
    for start, finish, events, end in segments(info, t["lab"]):
        if finish != "split":
            continue
        offers = []
        r = Reader()
        first = None
        for row, i, j, n, _ in events:
            axis = readaxis(row, n)
            moved = int(row[0]) // 3 % 3 == 1
            q = (int(row[1]) - 1) / SCALE
            item = row[2:28] / SCALE
            offers.append((axis, q, moved, item))
            if moved:
                if r.fit is not None and first is None:
                    u = mask(item[6:10])
                    est = predict(r.latest, item[:5], u)
                    if est is not None:
                        first = dict(
                            link=[i, j],
                            incoming=float(item[0]),
                            direction=u.tolist(),
                            forecast=list(map(float, est)),
                            received=float(item[5]),
                        )
                r.cross(item)
        count, state = decode(offers)
        if r.fit is not None and state is not None and first is not None:
            e = photon(end[2:7] / SCALE) + photon(end[7:12] / SCALE)
            return dict(
                opening=start,
                opportunities=len(events),
                pulse=r.fit["invariant"],
                ratios=interval(*state),
                entry=r.fit["h"].tolist(),
                ratio_prefix=count,
                forecast=r.latest[0].tolist(),
                release=e.tolist(),
                exchange=first,
            )
    return None


if __name__ == "__main__":
    print("Unison Balance with Spindle hand. The final law remains open.")
    for p in sorted((Path(sys.argv[1]) / "spindle").glob("*-balance")):
        print(p.name, json.dumps(trace(p), allow_nan=False))
