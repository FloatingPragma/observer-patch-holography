"""Report one outcome from a private switch, without a preliminary sharp question."""

from functools import lru_cache
from random import Random
from typing import NamedTuple

from ..janus import law as janus, network
from ..janus_exchange.law import settle_pages
from . import menu

JOINT = (0, -1)


class Reply(NamedTuple):
    peer: int
    request: tuple[int, int]
    page: janus.Page


def uniform_after_launch(h, r):
    return JOINT if r == 0 else None


def instrument(request, registered=None):
    if request == JOINT:
        return menu.joint() if registered is None else registered
    q, flag = request
    if flag == 1 and q in network.ports:
        return menu.sharp(q)
    raise ValueError("Unregistered question")


def ticket(seed, h, r, request, registered=None):
    source = Random(f"Janus balance/{seed}/{h}/{r}")
    slot = source.randrange(3)
    if request is None:
        request = source.randrange(12), 1
    setting = instrument(request, registered)
    return slot, request, setting.draw(iter(lambda: source.getrandbits(64), None))


def route(p, setting, draw):
    k, orientation, plus, minus = draw
    side = network.side(p, menu.AXES[k])
    outlet = setting.outlets[plus if side == 1 else minus]
    return orientation * side, outlet.tag


def service(level, h, peer, p, request, draw, registered=None):
    """The second pulse encodes the selected outlet. It is the original
    Janus request sign on every sharp setting.
    """
    send = network.transmit
    received = send(level, peer, h, request)
    x, (q, w) = route(p, instrument(received, registered), draw)
    i, a = send(level, h, peer, (q, x))
    j, b = send(level, h, peer, (q, w * x))
    k, c = send(level, peer, h, (q, janus.compare(a, b)))
    if not (received == request and i == j == k == q and (a, b, c) == (x, w * x, w)):
        raise ValueError("Broken comparison")
    return Reply(peer, received, janus.Page(a, q, b, c))


def relay(level, j, h, reply):
    code = network.transmit(level, j, h, reply.request)
    return Reply(reply.peer, code, janus.relay(level, j, h, reply.page))


def settle(
    level, seed, start, question=uniform_after_launch, *, order=0, registered=None
):
    def fixed(h, r, old, heard):
        return question(h, r), registered

    return run(level, seed, start, fixed, order)


@lru_cache(maxsize=256)
def certified(rows):
    return menu.compile_menu(rows)


def run(level, seed, start, protocol, order):
    """Select the instrument from local earlier records before drawing the ticket."""
    if (
        level not in (0, 1)
        or len(start) != network.levels()[level][0].n_homes
        or any(p not in network.ports for p in start)
    ):
        raise ValueError("Invalid opening")
    verified = {}

    def write(h, r, old, heard, neighbours):
        direction = start[h] if not r else network.pole(old.page.q, old.page.w)
        request, registered = protocol(h, r, old, heard)
        if registered is not None and id(registered) not in verified:
            if certified(registered.outlets) != registered:
                raise ValueError("Uncertified outlet table")
            verified[id(registered)] = registered
        slot, request, draw = ticket(seed, h, r, request, registered)
        return service(level, h, neighbours[slot], direction, request, draw, registered)

    return settle_pages(level, order, write, relay)
