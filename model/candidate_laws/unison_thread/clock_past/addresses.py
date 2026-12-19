"""Keep six journal addresses and change the actual settled appointment history."""

import json
from . import order, last
from .repeat import read


def report():
    alt = json.loads((read.HERE / "selection.json").read_text())["anchors"]
    table = {}
    for key in ["L3-1643001", *read.packet.keys()]:
        if key == "L3-1643001":
            info, packet, _ = order.packet()
        else:
            info, _ = read.archive.inputs(key)
            words, labels, *_ = read.packet.read(key)
            packet = dict(labels=labels, words=words, sign=read.law.trigger(words))
        chart = order.earliest(info, packet["labels"])
        rows = {}
        for v, anchors in ((25, last.ANCHORS), (45, alt)):
            closes, meets = last.coverage(chart, packet, anchors)
            signatures = last.describe(closes)[:64]
            contacts = last.describe(meets)[:64]
            rows[v] = dict(
                sharp_sources=sum(bool(packet["sign"][t - 1, h]) for t, h in anchors),
                query_closes=signatures[v],
                query_contacts=contacts[v],
                absent=[i for i in range(64) if not (signatures[i] or contacts[i])],
            )
        table[key] = rows
    return table


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
