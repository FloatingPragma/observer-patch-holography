"""A negative search control, restricted to one family of sharp readings."""

import json

from . import dimension, find, order


def report():
    info, packet, _ = order.packet()
    chart = order.earliest(info, packet["labels"])
    sites, events, mask = find.profiles(chart, packet["sign"], dimension.T)
    anchors, census = find.full(mask)
    return dict(
        label=dimension.T,
        anchors=len(sites),
        tests=len(events),
        prefix_visits=census,
        first_six=None if anchors is None else sites[anchors].tolist(),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
