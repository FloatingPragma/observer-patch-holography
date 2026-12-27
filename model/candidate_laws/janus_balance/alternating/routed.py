"""Continue each incoming report, turning by its next orientation."""

from math import prod
from random import Random
from typing import NamedTuple

from ...janus import network
from ...janus_exchange.law import settle_pages
from .. import law as balance
from . import law


class Packet(NamedTuple):
    origin_port: tuple[int, int]
    excess: tuple[int, int]
    reply: balance.Reply


def pack(record, reply):
    forward = record.starts_forward ^ bool(record.count % 2)
    if abs(record.count) >= 12:
        raise ValueError("This header covers only the two registered charts")
    return Packet((record.anchor, 1 if forward else -1),
                  (abs(record.count), 1 if record.count >= 0 else -1), reply)


def continue_report(packet):
    anchor, sense = packet.origin_port
    size, sign = packet.excess
    old = law.Record(anchor, (sense > 0) ^ bool(size % 2), size*sign,
                     packet.reply.request[1] > 0)
    return law.advance(old, packet.reply)


def relay(level, j, h, word):
    send = network.transmit
    return tuple(Packet(send(level, j, h, p.origin_port), send(level, j, h, p.excess),
                        balance.relay(level, j, h, p.reply)) for p in word)


def comparison(word, peer, second=False):
    return prod(p.reply.page.y if second else p.reply.page.x
                for p in word if p.reply.peer != peer)


def pulses(level, seed, h, r, earlier, heard, neighbours, second):
    inputs = [comparison(heard[j], h, second) for j in neighbours]
    flip = 2*Random(f"Janus comparisons/{level}/{seed}/{h}/{r}").getrandbits(1)-1
    return [flip * inputs[i-2] * inputs[i-1] * (comparison(earlier, j) if earlier else 1)
            for i, j in enumerate(neighbours)]


def settle(level, seed, order=0, *, paired=False, drive=None):
    if level not in (0, 1):
        raise ValueError("Unregistered chart")
    if drive not in (None, "settings", "turn") or (paired and drive is not None):
        raise ValueError("Choose one coupling")
    previous = {}

    def write(h, r, old, heard, neighbours):
        turned = [False]*3
        if old is None:
            pending = [law.Record(1, True)]*3
        else:
            pending = [None]*3
            for i, j in enumerate(neighbours):
                packet, = (packet for packet in heard[j] if packet.reply.peer == h)
                slot = (i-packet.origin_port[1]) % 3
                if pending[slot] is not None:
                    raise ValueError("Two input histories would use the same gateway")
                pending[slot] = continue_report(packet)
                if drive == "turn" and pending[slot].sharp:
                    turned[slot] = comparison(old, j) != comparison(heard[j], h)
        first = [None]*3
        if (paired or drive is not None) and old is not None:
            first = pulses(level, seed, h, r, previous.get(h), heard, neighbours,
                           drive is not None)
            previous[h] = old
        return tuple(pack(record, law.exchange(level, seed, h, f"{r}/{slot}", neighbours[slot],
                                              record, pulse=first[slot], turned=turned[slot]))
                     for slot, record in enumerate(pending))

    return settle_pages(level, order, write, relay)
