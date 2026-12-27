"""An early prefix and a five-way question on an ordinary return."""
from contextlib import contextmanager
from functools import cache, partial
from pathlib import Path
from random import Random

from . import loops, retain
from .challenge_kernel import replace
from .. import law, return_net
from ...janus import network


@cache
def pentagon(u, r):
    # Reconstruct the cyclic order by the oriented volumes. The Collider
    # instead steps along the five successive positive adjacencies.
    ring = [x for x in law.PORTS if law.dot(x, u) == law.dot(r, u)]
    if len(ring) == 1:
        return (u,)
    from math import atan2, tau

    def phase(x):
        radial, opposite = loops.weights(r, u, x)
        return 0 if x == r else atan2(-opposite, radial) % tau

    return tuple(sorted(ring, key=phase))


def ask(h, first, middle, *, seed, control):
    u, r = map(return_net.signed, (first, middle))
    rng = Random(f"pentagon/{seed}/{h}")
    ticket = rng.randrange(5)
    ring = pentagon(u, r)
    if len(ring) == 1:
        q = u
    else:
        offsets = (0, 0, 1, 1, 3) if control or network.side(r, u) > 0 else (2, 2, 4, 4, 3)
        q = ring[offsets[ticket]]
    q = network.pole(q, 1 if rng.getrandbits(1) else -1)
    return q, law.draw(Random(f"normal/{seed}/{h}/2"), q)


def independent(args, *, control):
    level, seed = args
    pages, books, _ = return_net.settle(
        level, seed, 1, seed % 3, service=partial(retain.answer, control=False),
        prefix_request=partial(ask, seed=seed, control=control))
    if books[0][-1] != books[-1][-1]:
        raise ValueError("Different collections")
    book = [[[p.q, p.w, p.x, p.y] for p in books[0][-1][i][0]] for i in range(len(books))]
    return [seed, network.digest(pages, books), book]


@contextmanager
def install(root, *, control):
    with retain.install(root, control=False) as script:
        dest = script.parent
        module = dest/"service.mjs"
        code = Path(__file__).with_name("service.mjs").read_text()
        cycle = code[code.index("const dot ="):code.index("export function prepare")]
        js = module.read_text()
        module.write_text(js[:js.index("export function prepare")]+cycle+
                          js[js.index("export function prepare"):]+"""
export function ask(a, b, rng, control) {
  const u = axis(a), r = axis(b);
  let ticket;
  do ticket = rng.u32() >>> 29; while (ticket >= 5);
  let q = u;
  if (r !== u && r !== OPP[u]) {
    const n = (control || SIDE[r][u] > 0 ? [0,0,1,1,3] : [2,2,4,4,3])[ticket];
    q = r;
    for (let k=0;k<n;k++) q = next[u][q];
  }
  return (rng.u32() >>> 31) ? q : OPP[q];
}
""")
        file = dest/"janus.js"
        js = file.read_text()
        start = js.index("    const slot = B ? S.back[3 * h + k]")
        stop = js.index("    inbox[at + k] = own[k];", start)
        relay = js[start:stop]
        declarations, loop = relay.split("    for (let e = 0; e < k; e++) {")
        send = "    for (let e = 0; e < k; e++) {"+loop
        first = declarations+"    if (k === 2) {\n"+send+"""
      const a = pageOf(takesReturn ? B.pages[3*j] : inbox[at]);
      const b = pageOf(inbox[at+1]);
      RNG.seed(`pentagon/${S.seed}/${index}`);
      q[k] = ask(a,b,RNG,CONTROL);
      RNG.seed(`normal/${S.seed}/${index}/2`);
      u[k] = drawNormal(RNG,q[k]);
      B.opening[4*h+3] = u[k];
    }
"""
        replace(file, [
            ('import {prepare,service}', 'import {prepare,service,ask}'),
            (relay, "    if (k !== 2) {\n"+send+"    }\n"),
            ("    const req = pulse(fi, gi, code(q[k], 1));",
             first.replace("CONTROL", str(int(control)))+
             "    const req = pulse(fi, gi, code(q[k], 1));"),
        ])
        yield script
