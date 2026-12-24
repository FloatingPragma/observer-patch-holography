"""Run a native Unison settlement and read one home from its verified delivery."""

NAMES = (
    "unison_spindle",
    "unison_loom",
    "unison_thread",
    "unison_reply",
    "unison_relay",
)


def _deliver(name, level, seed, home):
    """Use the law's own read mask, appointment order and seal check."""
    if name in ("unison_spindle", "unison_loom"):
        from model.candidate_laws.unison import observer, versions
        from model.candidate_laws.unison_loom.law import simulate
        from model.candidate_laws.unison_spindle.law import settle

        execute = settle if name == "unison_spindle" else simulate
        result = execute(level, seed)
        versions.audit(*result)
        return observer.delivered(*result, home, corner_bundle=True)

    if name == "unison_thread":
        from model.candidate_laws.unison_thread import law as reader
        from model.candidate_laws.unison_thread.law import simulate
    elif name == "unison_relay":
        from model.candidate_laws.unison_relay import law as reader
        from model.candidate_laws.unison_relay.law import simulate
    elif name == "unison_reply":
        from model.candidate_laws.unison_reply import records as reader
        from model.candidate_laws.unison_reply.law import simulate
    else:
        raise ValueError(f"unknown Unison law {name!r}")

    result = simulate(level, seed)
    reader.audit(*result)
    return reader.deliver(*result, home)


def run(name, *, level, seed, observer):
    """Export the receiver's own active writes. Versions carry no SI conversion.

    Contact loads are [self, peer]. The offer labels lo and hi refer to the
    lower and higher home numbers. Both endpoints report the same close.
    """
    from model.candidate_laws.chime import memory, sphere

    if level not in (0, 1, 2) or not 0 <= observer < 20 * 4**level:
        raise ValueError("expected a home on a level 0, 1 or 2 sphere")
    info, tape, hands, seal = _deliver(name, level, seed, observer)
    words = sphere._codes(info)[observer].reshape(info["passes"], 3)
    slots = memory.chart(info)[2][observer]
    edges = dict(zip(info["neighbors"][observer], slots, strict=True))
    face = info["faces"][observer]
    records = []
    for t, row in enumerate(words):
        # Relay, Reply and Thread can change the visit order at every write.
        peers = (
            tape["lab"][t, observer] if "lab" in tape else info["partners"][observer]
        )
        contacts = []
        for peer, word in zip(peers, row, strict=True):
            edge = edges[peer]
            w = int(word)
            contacts.append(
                dict(
                    peer=int(peer),
                    word=w,
                    before=[w // 27, w // 9 % 3],
                    after=[w // 3 % 3, w % 3],
                    lo=float(tape["lo"][t, edge]),
                    hi=float(tape["hi"][t, edge]),
                    close=float(tape["close"][t, edge]),
                )
            )
        records.append(
            dict(
                version=t + 1,
                hand=int(hands[t, observer]),
                contacts=contacts,
                rate=tape["rate"][t, face].tolist(),
            )
        )
    return dict(
        opening_load=info["initial_loads"][observer],
        corners=face,
        records=records,
        receipt=dict(seal, engine="native", scope="receiver's own active writes"),
    )
