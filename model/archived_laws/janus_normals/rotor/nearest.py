"""An ordinary opening. Every request on a return path takes the nearer orientation."""
from contextlib import contextmanager

from . import relay_kernel, service
from .challenge_kernel import replace
from .. import law, return_net


class Nearest(relay_kernel.Relay):
    preparation = staticmethod(law.preparation)
    positive_tags = False

    def direct_sign(self, h):
        return 1

    def relay_sign(self, k):
        return 1


def respond(own, incoming, origin, q, pole, hand):
    if incoming is None:
        return service.service(own, None, origin, q, pole, hand, align=True)
    # The earlier input went through Requests.read. Only the last turn
    # remains and it uses neither first tag.
    first, middle = own
    p = relay_kernel.toward(return_net.signed(first), return_net.signed(incoming))
    index, bits = pole
    sign = service.odd(p, return_net.signed(middle))[index] or (1 if bits & 2 else -1)
    orientation = 1 if bits & 1 else -1
    return sign*orientation, law.SIGN[q][index]*orientation


def independent(args):
    return relay_kernel.run(*args, protocol=Nearest, service=respond)


@contextmanager
def install(root):
    with relay_kernel.install(root, controlled=False) as script:
        replace(script.parent/"janus.js", [
            ("""          RNG.seed(`relay/${S.seed}/${via}`);
          const z = (RNG.u32() >>> 31 ? 1 : -1)*(via === -1 ? -1 : 1);""",
             "          const z = 1;"),
            ("""          RNG.seed(`challenge/${S.seed}/${index}`);
          const z = RNG.u32() >>> 31 ? 1 : -1;""", "          const z = 1;"),
        ])
        module = script.parent/"service.mjs"
        text = module.read_text()
        start = text.index("  const mode = incoming[2]")
        stop = text.index("  return {p, v, mode};", start)
        module.write_text(text[:start]+'  const mode = "read";\n'+text[stop:])
        yield script
