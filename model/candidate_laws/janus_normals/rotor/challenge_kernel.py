"""An extra pulse after confirmation. Only the recipient uses its local copy."""
from contextlib import contextmanager
from random import Random

from . import arrival, positive
from .. import law, return_net
from ...janus import network


class Receipts:
    positive_tags = True
    def __init__(self, level, seed):
        self.level = level
        self.seed = seed
        self.sent = {}
        self.heard = {}

    def send(self, h, j, page):
        if h in self.sent or j in self.heard:
            raise ValueError("Duplicate launch")
        z = 2*Random(f"challenge/{self.seed}/{h}").getrandbits(1)-1
        self.sent[h] = (j, z)
        q, tag = network.transmit(self.level, h, j, (page.q, z))
        if q != page.q or tag != z:
            raise ValueError("Delivery mismatch")
        self.heard[j] = tag

    def last_request(self, h, j, q):
        return network.transmit(self.level, j, h, (q, 1))[0]

    def read(self, h, incoming, q, pole):
        direction = network.pole(return_net.signed(incoming), self.heard[h])
        return law.reports(direction, q, pole, 1, None)


def independent(args):
    level, seed = args
    extra = Receipts(level, seed)
    pages, books, _ = return_net.settle(level, seed, 1, seed % 3, prepare=positive.prepare,
                                       service=arrival.respond, challenge=extra)
    if books[0][-1] != books[-1][-1]:
        raise ValueError("Collectors disagree")
    book = [[[p.q, p.w, p.x, p.y] for p in books[0][-1][i][0]] for i in range(len(books))]
    local = [[h, j, z, extra.heard[j]] for h, (j, z) in sorted(extra.sent.items())]
    return [seed, network.digest(pages, books), book, local]


def replace(path, changes):
    text = path.read_text()
    for before, after in changes:
        if text.count(before) != 1:
            raise ValueError(f"Missing intervention site {before}")
        text = text.replace(before, after)
    path.write_text(text)


@contextmanager
def install(root):
    with arrival.install(root, controlled=True) as script:
        dest = script.parent
        replace(dest/"janus.js", [
            ("function replies(S,", "export const launches = [];\nfunction replies(S,"),
            ("    const x = service(k,", """    if (k === 1 && takesReturn) {
      if (!S.markers[h] || reader.mode !== "read") fail("missing challenge");
      reader.challenge = S.markers[h];
    }
    const x = service(k,"""),
            ("B.pages[3 * h + k] = own[k];",
             """B.pages[3 * h + k] = own[k];
      if (k === 0 && slot === 2) {
        RNG.seed(`challenge/${S.seed}/${index}`);
        const z = RNG.u32() >>> 31 ? 1 : -1;
        const bit = pulse(fo, go, code(rq, z));
        if ((bit >> 1) !== rq || sign(bit) !== z) fail("challenge changed");
        S.markers ??= [];
        if (S.markers[j]) fail("duplicate challenge");
        S.markers[j] = sign(bit);
        launches.push([h,j,z,S.markers[j]]);
        pulses++;
      }"""),
        ])
        replace(dest/"service.mjs", [
            ('mode === "read") return plain(v);',
             'mode === "read") return plain(reader.challenge === 1 ? v : OPP[v]);')])
        replace(script, [
            ("import { run,", "import { launches, run,"),
            ("  const {files, info}", "  launches.length = 0;\n  const {files, info}"),
            ("files),book]", "files),book,launches]"),
        ])
        yield script
