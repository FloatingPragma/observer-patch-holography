"""An existing neighbour chooses a sign while returning its question."""
from contextlib import contextmanager
from random import Random

from . import arrival, request_kernel
from .challenge_kernel import replace
from .. import return_net
from ...janus import network


def toward(q, v):
    return network.pole(q, network.side(q, v))


class Relay(request_kernel.Requests):
    def __init__(self, level, seed, reverse):
        super().__init__(level, seed)
        self.reverse = reverse
        self.early = {}
        near = network.levels()[level][0].across.tolist()
        self.spokes = {i: k for i, (j, k, _) in enumerate(near)
                       if near[j][2] == i and near[k][2] == i}
        self.waiting = set(self.spokes.values())

    def prepare(self, n, seed):
        tape = super().prepare(n, seed)
        self.middle = {}
        for i in self.spokes:
            q = tape[i][1][1][0]
            self.middle[i] = min(q, network.opp[q])
        return tape

    def deliver(self, sender, receiver, q, slot):
        if (receiver, slot) in self.early:
            raise ValueError("Duplicate early request")
        got = network.transmit(self.level, sender, receiver, (q, 1))
        if got != (q, 1):
            raise ValueError("Request changed")
        self.early[receiver, slot] = got[0]
        return got[0]

    def relay_sign(self, k):
        sign = 2*Random(f"relay/{self.seed}/{k}").getrandbits(1)-1
        return -sign if k == self.reverse else sign

    def send(self, h, j, page):
        if h not in self.spokes:
            return super().send(h, j, page)
        k = self.spokes[h]
        first = toward(self.axes[k], return_net.signed(page))
        a = self.deliver(h, k, first, 2)
        self.waiting.remove(k)
        sign = self.relay_sign(k)
        b = self.deliver(k, h, network.pole(toward(self.middle[h], a), sign), 1)
        if j in self.pending:
            raise ValueError("Duplicate request")
        q = toward(self.axes[j], b)
        word = network.transmit(self.level, h, j, (q, 1))
        if word != (q, 1):
            raise ValueError("Return changed")
        self.pending[j] = word[0]


def run(level, seed, reverse=-1, *, protocol=Relay, service=arrival.respond):
    relay = protocol(level, seed, reverse)
    pages, books, _ = return_net.settle(level, seed, 1, seed % 3, prepare=relay.prepare,
                                       service=service, challenge=relay, advance=relay)
    if relay.early or relay.pending or relay.waiting or books[0][-1] != books[-1][-1]:
        raise ValueError("Unsettled request or different collections")
    book = [[[p.q, p.w, p.x, p.y] for p in books[0][-1][i][0]] for i in range(len(books))]
    return [seed, network.digest(pages, books), book]


def independent(args, *, reverse=-1):
    return run(*args, reverse)


@contextmanager
def install(root, *, reverse=-1, controlled=True):
    if not isinstance(reverse, int):
        raise ValueError("Expected a relay address")
    with request_kernel.install(root, controlled=controlled) as script:
        replace(script.parent/"janus.js", [
            ("    S.questions = new Int16Array(n).fill(-1);", """
    S.questions = new Int16Array(n).fill(-1);
    S.middle = new Int16Array(n).fill(-1);
    S.lines = new Uint8Array(n);"""),
            ("for (let k=0;k<7;k++) RNG.below12();", """for (let k=0;k<4;k++) RNG.below12();
      const m = RNG.below12();
      S.lines[j] = Math.min(m,OPP[m]);
      RNG.below12();
      RNG.below12();"""),
            ("if (k === 2 && takesReturn) {", """if (k === 1 && S.middle[h] >= 0) {
      req = S.middle[h];
      if (![q[k],OPP[q[k]]].includes(req >> 1)) fail("wrong middle line");
      q[k] = req >> 1;
      S.middle[h] = -1;
      pulses--;
    } else if (k === 2 && (takesReturn || S.questions[h] >= 0)) {"""),
            ("""        RNG.seed(`challenge/${S.seed}/${index}`);
        const z = RNG.u32() >>> 31 ? 1 : -1;
        const axis = S.axes[j], v = w > 0 ? rq : OPP[rq];
        const target = SIDE[v][axis] === z ? axis : OPP[axis];""",
             """        const axis = S.axes[j], v = w > 0 ? rq : OPP[rq];
        let target;
        if (S.back[3*h+1] === 2) {
          const via = S.across[3*h+1];
          const [f,g,rf,rg] = S.frames[h][1];
          const up = S.axes[via], down = S.lines[h];
          const qa = SIDE[v][up] > 0 ? up : OPP[up];
          const a = pulse(f,g,code(qa,1));
          if (a !== code(qa,1) || S.questions[via] >= 0) fail("bad relay request");
          S.questions[via] = a;
          RNG.seed(`relay/${S.seed}/${via}`);
          const z = (RNG.u32() >>> 31 ? 1 : -1)*(via === REVERSE ? -1 : 1);
          const qb = SIDE[a >> 1][down] === z ? down : OPP[down];
          const b = pulse(rf,rg,code(qb,1));
          if (b !== code(qb,1) || S.middle[h] >= 0) fail("bad relay response");
          S.middle[h] = b;
          pulses += 2;
          target = SIDE[b >> 1][axis] > 0 ? axis : OPP[axis];
        } else {
          RNG.seed(`challenge/${S.seed}/${index}`);
          const z = RNG.u32() >>> 31 ? 1 : -1;
          target = SIDE[v][axis] === z ? axis : OPP[axis];
        }""".replace("REVERSE", str(reverse))),
            ("if (pulses !== 21*n || S.questions.some",
             "if (pulses !== 21*n || S.middle.some(w => w >= 0) || S.questions.some"),
        ])
        yield script
