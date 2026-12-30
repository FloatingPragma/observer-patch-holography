"""Adaptively identify a three-site source phase on a single continuing bank.

All inputs are ordinary first-exit and returning-payment records. Original and
current phases are three next-door indices in site order 5, 12, 25.

On a cleared bank with one resident at each triad site, a single grant carries
one surplus. Its visits to the triad break into segments ending at their first
outbound receipt. The first segment starts at the buyer. Each later segment
starts at the triad recipient of a returning exterior payment. On the 21
recurrent phases the three possible segment updates are translations by 1, 3
and 8 on a 21-cycle, as checked below on every phase. Thus the recipient counts
suffice even when the exterior changes and the route re-enters several times.
The decoder filters by the first exit, then translates every surviving phase
by the measured sum. Translations preserve distinctions between candidates.

The finite decision tree minimizes the largest remaining depth over every
next first exit and every known return translation. This gives a bound for
any clearing exterior. It is exact in the game allowing arbitrary translations:
a non-splitting query can always leave the same candidate set by a return
translation and cannot shorten its worst case.
"""
from functools import lru_cache
from itertools import product

HOMES = (5,12,25)
DOORS = {5:(12,14,0),12:(27,5,25),25:(12,10,42)}
FIRST = (1,1,0)
ORDER = 21
FULL = (1<<ORDER)-1


def recurrent(phase):
    last = {u:DOORS[u][(k-1)%3] for u,k in zip(HOMES,phase,strict=True)}
    for u in HOMES:
        seen = set()
        while u in last:
            if u in seen:
                return False
            seen.add(u)
            u = last[u]
    return True


def one(phase, home):
    """A single isolated purchase up to its first exit from the triad."""
    hand = dict(zip(HOMES,phase,strict=True))
    u = home
    while u in hand:
        k = hand[u]
        hand[u] = (k+1)%3
        u = DOORS[u][k]
    return tuple(hand[u] for u in HOMES),u


def cycle():
    states, phase = [], FIRST
    while phase not in states:
        states.append(phase)
        phase,_ = one(phase,5)
    assert phase==FIRST and len(states)==ORDER
    assert set(states)=={s for s in product(range(3),repeat=3) if recurrent(s)}
    return tuple(states)


STATES = cycle()
INDEX = {s:i for i,s in enumerate(STATES)}
SHIFT = {u:INDEX[one(FIRST,u)[0]] for u in HOMES}
assert SHIFT == {5:1,12:3,25:8}
EXITS = {u:{} for u in HOMES}
for i,state in enumerate(STATES):
    for donor in HOMES:
        nxt,port = one(state,donor)
        assert nxt==STATES[(i+SHIFT[donor])%ORDER]
        EXITS[donor][port] = EXITS[donor].get(port,0) | (1<<i)


def rotate(mask,offset):
    k = offset%ORDER
    return ((mask<<k)|(mask>>(ORDER-k)))&FULL


@lru_cache(None)
def worst_rotation(mask):
    """All post-query interior admissions give one of these known translations."""
    return max(policy(rotate(mask,k))[0] for k in range(ORDER))


@lru_cache(None)
def policy(mask):
    if mask.bit_count() < 2:
        return 0,None
    scores = []
    for donor in HOMES:
        groups = [mask & m for m in EXITS[donor].values() if mask & m]
        if len(groups)>1:
            scores.append((1+max(worst_rotation(g) for g in groups),donor))
    assert scores  # The three one-exit observables jointly distinguish all states.
    return min(scores)


def initial():
    """No private phase or copy of the bank is needed to initialize this decoder."""
    return {s:s for s in STATES}


def choose(candidates):
    mask = sum(1<<INDEX[s] for s in candidates.values())
    if mask.bit_count()!=len(candidates) or len(candidates)<2:
        raise ValueError("A query requires distinct unresolved candidates.")
    return policy(mask)[1]


def observe(candidates, donor, first_exit, backpayments):
    """Consume one completed one-unit trial; backpayments excludes all internal edges.

    Each key in backpayments names the interior recipient. Omitted homes have
    zero returning credits. The funded diagnostic unit is accounted for here.
    """
    if donor not in HOMES or any(u not in HOMES or type(v) is not int or v<0
                                for u,v in backpayments.items()):
        raise ValueError("Use one donor and nonnegative incoming counts on the three homes.")
    step = SHIFT[donor]+sum(SHIFT[u]*v for u,v in backpayments.items())
    signature = EXITS[donor].get(first_exit,0)
    updated = {old:STATES[(INDEX[now]+step)%ORDER] for old,now in candidates.items()
               if signature & (1<<INDEX[now])}
    if not updated:
        raise ValueError("No phase is compatible with the observed exterior receipt.")
    return updated


def resolve(candidates):
    if len(candidates)!=1:
        raise ValueError("The initial phase is still ambiguous.")
    return next(iter(candidates.items()))


def check():
    # All lab-generated ordinary exteriors give some translation; the game
    # allows *every* one as an adversarial choice. The actual bank can be easier.
    bound,first = policy(FULL)
    assert (bound,first)==(4,5)
    print("Worst-case diagnostic grants",bound,"first donor",first)
    print("Candidate groups at first exit",
          {door:mask.bit_count() for door,mask in sorted(EXITS[first].items())})
    assert len({tuple(one(s,u)[1] for u in HOMES) for s in STATES})==ORDER
    # Check filtering and transport independently for every possible first-exit
    # outcome and return rotation at the root, using a legal single-site
    # absorbing stabilization as a comparison with the modulus implementation.
    for donor in HOMES:
        for state in STATES:
            phase,exit_port=one(state,donor)
            for n in range(ORDER):
                options=observe(initial(),donor,exit_port,{5:n})
                assert options[state]==phase and len(set(options.values()))==len(options)
                phase,_=one(phase,5)

    # Every sequence of exterior returns can be represented by a rotation.
    # Check the entire chosen tree, using the public API to recover both the
    # initial and the current phase on every terminal path.
    @lru_cache(None)
    def replay(options):
        candidates = dict(options)
        if len(candidates)==1:
            assert resolve(candidates)==options[0]
            return 0
        donor = choose(candidates)
        ports = {one(s,donor)[1] for s in candidates.values()}
        depths = []
        for port in ports:
            for returns in range(ORDER):
                after = observe(candidates,donor,port,{5:returns})
                expected = {}
                for old,now in options:
                    updated,exit_port = one(now,donor)
                    if exit_port==port:
                        for _ in range(returns):
                            updated,_ = one(updated,5)
                        expected[old] = updated
                assert after==expected and len(after)<len(candidates)
                depths.append(replay(tuple(after.items())))
        return 1+max(depths)

    assert replay(tuple(initial().items()))==bound
    return bound


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
