"""Infer the unobserved intake of a stock-four reader from its three payers.

No dates are assigned. A state of this finite calculation says how many local
blocks have been consumed at each neighbour and how many payments the reader
owes next. Only the positions of the common transfers tie the books together.
Other incoming payments at the neighbours are treated as boundary inputs.
"""
from collections import defaultdict
from dataclasses import dataclass
from itertools import product


@dataclass(frozen=True)
class Visit:
    required: bool  # existing balance forces an issue even with no new input
    heard: int      # receipt number from the reader in this intake, or zero
    sent: bool      # this issue block contains a payment to the reader
    credit: int


def visits(tape, from_reader, to_reader):
    """Parse each nonempty visit, including service of accumulated stock.

    A positive intake forces the next service to pay. Consecutive receipts
    therefore belong to one intake. Consecutive issues can instead span
    several services, each paying the number affordable up to three.
    """
    if isinstance(tape, str):
        tape = bytes.fromhex(tape)
    ops = [int(x) % 8 for x in tape]
    stock, credit, pos = 4, 0, 0
    while pos < len(ops):
        required = stock > 1
        start = pos
        while pos < len(ops) and ops[pos] >= 3:
            pos += 1
        intake = ops[start:pos]
        assert intake == sorted(set(intake)) and all(op < 6 for op in intake)
        stock += len(intake)
        credit += len(intake)
        due = min(3, stock - 1)
        issues = ops[pos:pos+due]
        assert due and len(issues) == due and all(op < 3 for op in issues)
        assert len(set(issues)) == due
        heard = 0
        if from_reader in intake:
            heard = credit - len(intake) + intake.index(from_reader) + 1
        yield Visit(required, heard, to_reader in issues, credit)
        stock -= due
        pos += due
    assert stock == 1


def choices(blocks, index, hears):
    """Silence is possible only with one unit and no incoming reader issue."""
    if index == len(blocks):
        return () if hears else (0,)
    visit = blocks[index]
    actions = []
    if not hears and not visit.required:
        actions.append(0)
    if hears == bool(visit.heard):
        actions.append(1)
    return actions


@dataclass
class Survey:
    neighbors: tuple
    payment_sources: list
    prefixes: dict
    immediate: dict
    completed: dict
    thin_launch: int | None

    def rank_counts(self):
        """Number of inbound payments and singleton positions in each projection."""
        def unique(index):
            assert index.keys() == self.prefixes.keys()
            return sum(len(set(map(sum, options))) == 1 for options in index.values())
        return len(self.prefixes), unique(self.prefixes), unique(self.immediate), unique(self.completed)

    def forecast(self, first, *, complete=False, immediate=False):
        """Possible return credits given the first qualifying issue per sender.

        first[u] is the one-based ordinal among u's payments TO the reader,
        or None for no such issue. Prefix mode stops at the intake containing
        the return. Immediate mode checks the reader's next dispatch at its
        recipients. Complete mode also tests compatibility of the suffixes.
        """
        if all(first[u] is None for u in self.neighbors):
            return (0,)
        index = self.prefixes
        if complete:
            index = self.completed
        elif immediate:
            index = self.immediate
        answers = set()
        for u in self.neighbors:
            if first[u] is None:
                continue
            for previous in index[u, first[u]]:
                if all(first[v] is None or count < first[v]
                       for v, count in zip(self.neighbors, previous, strict=True)):
                    answers.add(sum(previous) + 1)
        assert answers, "No boundary completion carries the reported first issue."
        return tuple(sorted(answers))


def survey(opening, words, reader=0, *, first_door, references=None):
    """Stock-four opening with a lane-zero reader and three working neighbours.

    words maps each payer to its own ordinary paid word. first_door is the
    reader's first outgoing door number from its disclosed opening issue.
    Optional references[source][payer] is a list of the payer's held marks
    for source after each receipt, starting at its first credit. No reader
    receipt page, reader stamp or service counter enters this call.
    """
    assert reader % 2 == 0 and first_door in (0, 1, 2)
    neighbors = tuple(map(int, opening.priority[reader]))
    assert len(set(neighbors)) == 3 and min(neighbors) >= 0
    contacts = tuple(map(int, opening.near[reader]))
    assert set(contacts) == set(neighbors)
    blocks, counts, payment_sources = {}, {}, []
    for u in neighbors:
        from_reader = 3 + list(opening.priority[u]).index(reader)
        to_reader = list(opening.near[u]).index(reader)
        blocks[u] = list(visits(words[u], from_reader, to_reader))
        counts[u] = [0]
        for visit in blocks[u]:
            counts[u].append(counts[u][-1] + int(visit.sent))
            if visit.sent:
                payment_sources.append((u, counts[u][-1], visit.credit))

    reference_data = {}
    for source, marks in (references or {}).items():
        assert source != reader
        values = {u: [0] + list(map(int, marks[u])) for u in neighbors}
        delivered = {u: [0] for u in neighbors}
        for u in neighbors:
            for visit in blocks[u]:
                last = delivered[u][-1]
                if visit.sent:
                    last = max(last, values[u][visit.credit])
                delivered[u].append(last)
        reference_data[source] = (values, delivered)

    def acknowledgements(positions, sent):
        # At the reader's next dispatch, every addressed neighbour must
        # receive from it in that intake and merge each transferred mark.
        for u, i in zip(neighbors, positions, strict=True):
            if u in sent and (i == len(blocks[u]) or not blocks[u][i].heard):
                return False
        for source, (values, delivered) in reference_data.items():
            outgoing = max(delivered[u][i] for u, i in zip(neighbors, positions, strict=True))
            for u, i in zip(neighbors, positions, strict=True):
                if u in sent and u != source:
                    c = blocks[u][i].heard
                    if values[u][c] != max(values[u][c-1], outgoing):
                        return False
        return True

    # After its initial three issues the reader has one unit. Each intake
    # k <= 3 finances exactly k issues on the next visit, in cyclic order.
    start = ((0, 0, 0), 3)
    finish = (tuple(len(blocks[u]) for u in neighbors), 0)
    checked = set()
    pending = [start]
    graph = {start: []}
    thin_launch = None
    while pending:
        state = pending.pop()
        positions, due = state
        prior = [counts[u][i] for u, i in zip(neighbors, positions, strict=True)]
        credit = sum(prior)
        sent = {contacts[(first_door + k) % 3] for k in range(credit-due, credit)}
        if not acknowledgements(positions, sent):
            continue
        checked.add(state)
        possible = [choices(blocks[u], i, u in sent)
                    for u, i in zip(neighbors, positions, strict=True)]
        for actions in product(*possible):
            if not any(actions):  # a common silence adds no page to any book
                continue
            later = tuple(i + step for i, step in zip(positions, actions, strict=True))
            incoming = [counts[u][i] for u, i in zip(neighbors, later, strict=True)]
            after = (later, sum(incoming) - credit)
            # Full intake forces the reader to pay all three neighbours.
            # Up to the first short intake each block is therefore forced.
            if thin_launch is None and after[1] < 3:
                thin_launch = credit + 1
            if after not in graph:
                graph[after] = []
                pending.append(after)
            messages = []
            previous = prior.copy()
            for k, u in enumerate(neighbors):  # priority order on this intake
                if incoming[k] > prior[k]:
                    messages.append(((u, incoming[k]), tuple(previous)))
                    previous[k] += 1
            graph[state].append((after, messages))

    # Every edge consumes a nonempty block, so reverse total consumption is
    # a topological order. Keep both prefix-only and retrospective answers.
    viable = {finish}
    prefixes, immediate, completed = defaultdict(set), defaultdict(set), defaultdict(set)
    for state in sorted(graph, key=lambda x: sum(x[0]), reverse=True):
        for after, messages in graph[state]:
            if after in viable:
                viable.add(state)
            for key, previous in messages:
                prefixes[key].add(previous)
                if after in checked:
                    immediate[key].add(previous)
                if after in viable:
                    completed[key].add(previous)
    assert start in viable
    return Survey(neighbors, payment_sources, dict(prefixes),
                  dict(immediate), dict(completed), thin_launch)
