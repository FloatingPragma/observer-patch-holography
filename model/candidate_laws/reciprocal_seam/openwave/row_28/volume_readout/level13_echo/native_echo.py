"""Commission a finite tag transcript on checked Level 13 productive snapshots."""

import argparse
from collections import deque
from hashlib import sha256
import json
from pathlib import Path
from struct import unpack_from

from .....cosmology.level13_observers.causal_windows import archive_receiver
from .....cosmology.level13_observers.history.stream import ARCHIVE, EXPECTED, RELEASE, require
from ....row_21.signal_order import journal
from ....row_30.cross_level import enrolled_graph

HERE = Path(__file__).resolve().parent
RUN = 'level13'
CENTER, BEACON = 0, 67108864
STOP = 8
EMISSIONS = (1, 5)
HOLD = 2


def ball(center, limit, enrolled):
    depth = {center: 0}
    queue = deque([center])
    while queue:
        source = queue.popleft()
        if depth[source] < limit:
            for peer in enrolled(source).values():
                if peer not in depth:
                    depth[peer] = depth[source] + 1
                    queue.append(peer)
    graph = {owner: {s: p for s, p in enrolled(owner).items() if p in depth}
             for owner in depth}
    return graph, depth


def witness(graph, catalogues, ingress, source, receiver, version):
    """Witness a productive read of precisely the preceding named peer snapshot."""
    slot = next(slot for slot, peer in graph[receiver].items() if peer == source)
    credits = sorted(o for o, s in ingress[receiver, version].items() if s == slot)
    if not credits:
        return None
    supplier = catalogues[source, version - 1]
    prior_receiver = catalogues[receiver, version - 1]
    current = catalogues[receiver, version]
    require(all(o not in prior_receiver and o in supplier and current[o] == supplier[o]
                for o in credits), 'A new fact fails supplier custody')
    return {
        'sender_snapshot': [source, version - 1],
        'recipient_snapshot': [receiver, version],
        'recipient_ingress_slot': slot,
        'credited_origins_and_sharp_values': [[o, supplier[o]] for o in credits],
    }


def transport(tag, source, receiver, version, supports):
    """Read one new commissioned tag only on a matched prior direct snapshot."""
    for seen in range(version + 1, STOP):
        edge = supports[source, receiver, seen]
        if edge is None:
            continue
        return {'tag': tag, 'source': source, 'receiver': receiver,
                'emission_version': version, 'reception_version': seen,
                'supplier_snapshot_version': seen - 1, 'support': edge}
    return None


def passive_books(supports, releases, wait=None, challenge=None, echo=None):
    """Explicit previous-version tag copying; it never writes a native load.

    Keep a tag's source and address restrictions so that an accumulated copy
    cannot itself originate a reply. An acknowledgement is commissioned as a
    distinct tag only at the prescribed beacon-side release.
    """
    observed = {CENTER: {}, BEACON: {}}
    first = {}
    trace = {}
    observed_challenge = None
    for v in range(STOP):
        prior = observed
        observed = {a: b.copy() for a, b in prior.items()}
        if v:
            for source, receiver in ((CENTER, BEACON), (BEACON, CENTER)):
                if supports[source, receiver, v] is not None:
                    for tag, direction in prior[source].items():
                        if direction == (source, receiver) and tag not in observed[receiver]:
                            observed[receiver][tag] = direction
                            first[tag, receiver] = v
        if challenge in observed[BEACON] and observed_challenge is None:
            observed_challenge = v
        for source, receiver, tag in releases.get(v, ()):
            require(tag not in observed[source], 'Identifier was already in the source book')
            observed[source][tag] = source, receiver
        if wait is not None and observed_challenge is not None and v == observed_challenge + wait:
            require(echo not in observed[BEACON], 'Identifier was already in the beacon book')
            observed[BEACON][echo] = BEACON, CENTER
        trace[v] = observed
    return first, trace


def transaction(wait, supports, catalogues):
    challenge_tag = f'L13:O0:challenge:{EMISSIONS[0]}'
    echo_tag = f'{challenge_tag}:ack:{BEACON}'
    send = transport(challenge_tag, CENTER, BEACON, EMISSIONS[0], supports)
    require(send is not None, 'Missing direct first challenge')
    receive = send['reception_version']
    release = receive + wait
    # A wait retains the challenge on the recipient's actual own carried
    # snapshots, never on a guessed remote schedule.
    carried = [(BEACON, v) for v in range(receive, release + 1)]
    require(all(catalogues[older].items() <= catalogues[newer].items()
                for older, newer in zip(carried, carried[1:])), 'Beacon has no retained own prefix')
    back = transport(echo_tag, BEACON, CENTER, release, supports)
    require(back is not None, 'Missing direct acknowledged reply')
    first, trace = passive_books(supports, {EMISSIONS[0]: [(CENTER, BEACON, challenge_tag)]},
                                 wait=wait, challenge=challenge_tag, echo=echo_tag)
    require(first == {(challenge_tag, BEACON): receive, (echo_tag, CENTER): back['reception_version']},
            'Explicit past-snapshot tag replay differs from direct support forecast')
    require(all((echo_tag in trace[v][BEACON]) == (v >= release) for v in trace)
            and all((echo_tag in trace[v][CENTER]) == (v >= back['reception_version']) for v in trace),
            'Beacon released too early, or the held return appears before transfer')
    _, blank = passive_books(supports, {})
    require(all(not any(stations.values()) for stations in blank.values()), 'Null trial creates a tag')
    return {
        'wait_beacon_versions': wait,
        'challenge_tag': challenge_tag,
        'echo_tag': echo_tag,
        'center_emit_version': EMISSIONS[0],
        'beacon_receipt_version': receive,
        'beacon_release_version': release,
        'center_reply_version': back['reception_version'],
        'beacon_held_on_own_snapshots': carried,
        'challenge': send,
        'echo': back,
    }


def archived_hands(row, enrolled):
    result = {}
    for a in (CENTER, BEACON):
        peers, payload = row(a)
        if payload[22] != 1:
            result[str(a)] = None
            continue
        slot = payload[23]
        require(slot in enrolled(a) and payload[33] != 255, 'Malformed archived terminal hand')
        b = peers[slot]
        opposite_peers, opposite_payload = row(b)
        opposite_slot = opposite_peers.index(a)
        raw, corrected = unpack_from('<HH', payload, 40)
        require(65535 not in (raw, corrected), 'Incomplete archived terminal hand')
        held_stock = payload[2] == 1
        column = 31 if held_stock else 35
        expected = (8 if held_stock else 16) | ((payload[column] & 1) << 1) | (payload[column + 1] & 1)
        copied = opposite_payload[37 + opposite_slot]
        require(copied == expected, 'Archived booking fails partner copy')
        result[str(a)] = {
            'peer': b, 'local_slot': slot, 'peer_slot': opposite_slot,
            'raw_exposure_word': raw, 'corrected_exposure_word': corrected,
            'booked_peer_copy': copied,
        }
    return result


def report(archive):
    center, row, used, archives = archive_receiver(archive, RUN)
    require(center == CENTER, 'Different archived central observer')
    enrolled = enrolled_graph(row)
    graph, depth = ball(CENTER, STOP, enrolled)
    require(depth[BEACON] == 1, 'Expected enrolled direct reciprocal link')
    old_center, old_stop = journal.chart.CENTRE, journal.STOP
    journal.chart.CENTRE, journal.STOP = CENTER, STOP
    try:
        loads = {a: row(a)[1][0] for a in depth}
        catalogues, ingress = journal.replay(graph, loads, depth)
        journal.check_native(graph, loads, depth, catalogues, ingress)
    finally:
        journal.chart.CENTRE, journal.STOP = old_center, old_stop
    central = {o: (v, s, loads[o]) for v in range(STOP+1) for o, s in ingress[CENTER, v].items()}
    require(central == {o: word for o, word in archives.items() if word[0] <= STOP},
            'Replay differs from original central query band')
    directions = ((CENTER, BEACON), (BEACON, CENTER))
    supports = {(a, b, v): witness(graph, catalogues, ingress, a, b, v)
                for a, b in directions for v in range(1, STOP)}
    require(all(supports.values()), 'Expected uninterrupted productive direct reads in trial')
    trains = {
        direction: [transport(f'L13:{a}:mark:{i}', a, b, v, supports)
                    for i, v in enumerate(EMISSIONS, start=1)]
        for direction, (a, b) in zip(('forward_marks', 'reverse_marks'), directions)
    }
    for key, train in trains.items():
        require([x['reception_version'] for x in train] == [2, 6], f'{key} does not reproduce')
    releases = {}
    for train in trains.values():
        for x in train:
            releases.setdefault(x['emission_version'], []).append((x['source'], x['receiver'], x['tag']))
    sightings, _ = passive_books(supports, releases)
    require(sightings == {(x['tag'], x['receiver']): x['reception_version']
                          for train in trains.values() for x in train},
            'Matched mark replay differs from direct support forecast')
    prompt, parked = (transaction(wait, supports, catalogues) for wait in (0, HOLD))
    require(prompt['challenge'] == parked['challenge'] and prompt['echo_tag'] == parked['echo_tag'],
            'The prompt and hold comparisons have different challenges or replies')
    require([v['center_reply_version'] for v in (prompt, parked)] == [3, 5],
            'Return does not reproduce on the two named snapshots')
    require(parked['beacon_release_version'] > prompt['echo']['supplier_snapshot_version'],
            'The held trace has already released the tag at the prompt consultation')
    hands = archived_hands(row, enrolled)
    require(hands[str(CENTER)] is None and hands[str(BEACON)]['peer'] != CENTER,
            'This receipt must not misidentify the archived hands as timing the test seam')
    return {
        'release': RELEASE,
        'manifest_sha256': EXPECTED[RUN],
        'center': CENTER,
        'beacon': BEACON,
        'scope': ('Level 13 native book replay with commissioned passive tag channel. '
                  'Version identities are not elapsed proper time. '
                  'The named challenge and echo are not in the archive.'),
        'last_checked_center_version': STOP,
        'bounded_native_rows': len(used),
        'bounded_native_rows_sha256': sha256(b''.join(used[k] for k in sorted(used))).hexdigest(),
        'checked_snapshots': len(ingress),
        'archived_central_words_matched': len(central),
        'archived_terminal_hands': hands,
        **trains,
        'echoes': [prompt, parked],
        'held_echo_at_prompt_event': {'recipient': [CENTER, 3], 'echo_tag_visible': False},
        'blank_trial_generates_tag': False,
        'passive_book_first_sightings_match_support_forecasts': True,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--archive', type=Path, default=ARCHIVE)
    cli.add_argument('--verify', action='store_true')
    args = cli.parse_args()
    result = json.dumps(report(args.archive), indent=2, sort_keys=True) + '\n'
    if args.verify:
        require(result == (HERE / 'native-echo.json').read_text(), 'Changed direct echo transcript')
        print('Verified both Level 13 tag trains and the held challenge transcript')
    else:
        print(result, end='')


if __name__ == '__main__':
    main()
