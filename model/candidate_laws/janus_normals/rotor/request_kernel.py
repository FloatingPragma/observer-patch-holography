"""Spend the existing third request instead of issuing an extra pulse."""
from contextlib import contextmanager
from random import Random

from . import arrival, positive
from .challenge_kernel import replace
from .. import law, return_net
from ...janus import network


class Requests:
    preparation = staticmethod(positive.prepare)
    positive_tags = True
    def __init__(self, level, seed):
        self.level = level
        self.seed = seed
        self.pending = {}
        self.axes = {}

    def prepare(self, n, seed):
        tape = self.preparation(n, seed)
        for h, (_, offers) in enumerate(tape):
            q = offers[2][0]
            self.axes[h] = min(q, network.opp[q])
        return tape

    def direct_sign(self, h):
        return 2*Random(f"challenge/{self.seed}/{h}").getrandbits(1)-1

    def send(self, h, j, page):
        if j in self.pending:
            raise ValueError("Duplicate launch")
        axis = self.axes[j]
        z = self.direct_sign(h)
        q = network.pole(axis, z*network.side(return_net.signed(page), axis))
        arrived = network.transmit(self.level, h, j, (q, 1))
        if arrived != (q, 1):
            raise ValueError("Failed request")
        self.pending[j] = arrived[0]

    def read(self, h, incoming, q, pole):
        v = return_net.signed(incoming)
        oriented = network.pole(v, network.side(v, self.pending[h]))
        return law.reports(oriented, q, pole, 1, None)

    def last_request(self, h, j, q):
        arrived = self.pending.pop(h)
        if arrived not in (q, network.opp[q]):
            raise ValueError("Wrong question line")
        return arrived


def independent(args):
    level, seed = args
    asks = Requests(level, seed)
    pages, books, _ = return_net.settle(level, seed, 1, seed % 3, prepare=asks.prepare,
                                       service=arrival.respond, challenge=asks)
    if asks.pending or books[0][-1] != books[-1][-1]:
        raise ValueError("Unanswered request or different collections")
    book = [[[p.q, p.w, p.x, p.y] for p in books[0][-1][i][0]] for i in range(len(books))]
    return [seed, network.digest(pages, books), book]


@contextmanager
def install(root, *, controlled=True):
    with arrival.install(root, controlled=controlled) as script:
        dest = script.parent
        replace(dest/"janus.js", [
            ("    S.book = B;", """    S.book = B;
    S.questions = new Int16Array(n).fill(-1);
    // Keep only the line of the third request at the questioner.
    S.axes = Array.from({length:n}, (_,j) => {
      RNG.seed(`two reports/${seed}/${j}`);
      for (let k=0;k<7;k++) RNG.below12();
      const a = RNG.below12();
      return Math.min(a,OPP[a]);
    });"""),
            ("    const req = pulse(fi, gi, code(q[k], 1));", """    let req;
    if (k === 2 && takesReturn) {
      req = S.questions[h];
      if (req < 0 || ![q[k],OPP[q[k]]].includes(req >> 1)) fail("wrong question line");
      q[k] = req >> 1;
      S.questions[h] = -1;
      pulses--;
    } else req = pulse(fi, gi, code(q[k], 1));"""),
            ("    const x = service(k,", """    if (k === 1 && takesReturn) {
      if (S.questions[h] < 0 || reader.mode !== "read") fail("missing early question");
      reader.challenge = SIDE[reader.v][S.questions[h] >> 1];
    }
    const x = service(k,"""),
            ("B.pages[3 * h + k] = own[k];",
             """B.pages[3 * h + k] = own[k];
      if (k === 0 && slot === 2) {
        RNG.seed(`challenge/${S.seed}/${index}`);
        const z = RNG.u32() >>> 31 ? 1 : -1;
        const axis = S.axes[j], v = w > 0 ? rq : OPP[rq];
        const target = SIDE[v][axis] === z ? axis : OPP[axis];
        const word = pulse(fo, go, code(target, 1));
        if (S.questions[j] >= 0 || word !== code(target,1)) fail("request mismatch");
        S.questions[j] = word;
        pulses++;
      }"""),
            ("    stats.push({ seed: seedValue(seed), authors, exchanges:",
             """    if (pulses !== 21*n || S.questions.some(w => w >= 0)) fail("pulse budget");
    stats.push({ seed: seedValue(seed), authors, exchanges:"""),
        ])
        replace(dest/"service.mjs", [
            ('mode === "read") return plain(v);',
             'mode === "read") return plain(reader.challenge === 1 ? v : OPP[v]);')])
        yield script
