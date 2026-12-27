"""Changing reference. The middle answer determines the second axis."""

from contextlib import contextmanager
from pathlib import Path
from random import Random

from . import extension, service
from .. import law, return_net


def preparation(n, seed):
    data = law.preparation(n, seed)
    for h, (opening, slots) in enumerate(data):
        rng = Random(f"order/{seed}/{h}")
        (j, bits), (k, _) = law.draw(rng, 0), law.draw(rng, 0)
        first = int(j in law.LARGE[0])
        row = first+int(k in law.LARGE[0])
        index = (law.SMALL, law.LARGE)[first][0].index(j)
        q, pole = slots[2]
        data[h] = opening, (*slots[:2], (q, (*pole, row, index, bits)))
    return data


def verdict(program, pole):
    j, bits, row, index, extra = pole
    width = 10 if row == 1 else 5
    ticket = index + 5*(extra if row == 1 else extra % 2)
    raw = 1 if ticket < width + program[row, j] else -1
    return raw if bits & 1 else -raw


def reply(own, incoming, origin, q, pole, hand):
    if len(own) < 2 or incoming is None:
        return service.service(own, None, origin, q, pole[:2], hand)
    p, b = map(return_net.signed, own)
    v = return_net.signed(incoming)
    if b in (p, law.network.opp[p]):
        w = service.ends(p, service.odd(p, v))[1] if b == p else v
        return law.reports(w, q, pole[:2], hand, None)
    x = verdict(extension.program(p, b, v), pole)
    return x, law.SIGN[q][pole[0]]*(1 if pole[1] & 1 else -1)


@contextmanager
def install(root):
    with service.install(root, change_reference=True) as script:
        dest = script.parent
        for file in ("programs.json", "changing.mjs"):
            (dest/file).write_bytes(Path(__file__).with_name(file).read_bytes())
        for file, exports in (("service", "dot, ports, orient, next"),
                              ("operation", "menu, pairs, projections")):
            with (dest/(file+".mjs")).open("a") as out:
                out.write("\nexport {"+exports+"};\n")
        module = dest/"janus.js"
        module.write_text('import {changing} from "./changing.mjs";\n' + module.read_text())
        yield script
