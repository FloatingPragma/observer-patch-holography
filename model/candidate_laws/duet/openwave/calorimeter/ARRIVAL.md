# Which trip came first?

**Receiver 5 distinguishes the order of two blocks of visits even
when the entire free record up to the last phase answer has the same
distribution for both orders.** It reads tag 4 in 32 of 90 trials in
one arm and 83 of 102 in the other. Given the recorded free turns as
well, the receiver identifies the order in **146 of 192** trials. All
waits and detours count. This simulation tests whether a memory can
travel with a sign and be read when opposite signs cancel.

## Preparation and clocks

On Duet's complete 20-home sphere, start with a double at 1, vacancy
at 5, singles elsewhere and a blank field. Prepare the fifth basis
hand $e_4$ everywhere. Leave one half-unit above the reserve floor at
each of 0, 1 and 2. A fair coin selects the order.

| Arm | First block | Second block | Correct | Tag 4 |
|---|---|---|---:|---:|
| A | twice 1–0–1 | three times 1–2–1 | 60/90 | 32/90 |
| B | three times 1–2–1 | twice 1–0–1 | 86/102 | 83/102 |

Guide just these ten moves, repeating a refused offer and keeping
its effects. Release to ordinary random proposals until cancellation.
Every home counts its own ready marks from release and keeps the order
of its own comparisons. Shared transfers link successive sections of
the journey. Counts at different homes need no common time origin.
The detector can pool these sections after settlement and delivery.
A single local answer at 5 suffices for the tag column.

The [generator](flight.py) keeps separate streams for the coin,
preparation and free evolution. The [decoder](arrival.py) receives
only free records. Withhold absolute journal offsets, preparatory
answers, coin, trial index, random streams and the simulator's final
probability. Those who made the preparations know their own visits.
The equality below concerns what is visible after release.

## Why the route cannot give away the order

Use the [native operations](../../candidate.py). In the upper plane
spanned by $e_3,e_4$ both store energies coincide. Readiness, including
every rejected attempt, acts as a scalar on that plane. So do the seam
phase and the noisy work detector. Port turns preserve the plane.
A moving double receives the rotation $U_p(-\pi/6)$ on either leg.
A completed excursion costs one half from each endpoint on the way
out and refunds both halves on return. Its two rotations need not
undo one another.

Couple the two preparations by assigning a queue of random draws to
each partner, 0 and 2. A visit starts and ends with the same loads,
reserves and blank field. The partner's single changes on that
partner's own visits, including waits and readings. The returning
double's direction does not influence those probabilities. Each queue
therefore runs through the same sequence when its block comes first
or last. At release only the direction carried by the double can
affect subsequent answers. This argument also works for any
interleaving preserving both counts.

Now supply common free proposals and common draws. Each accepted odd
transfer swaps the carriers and measures just the outgoing single.
Before strict cancellation the two signs stay in the upper plane.
Induction matches all offers, approvals, payments, transfers and
single tags. At cancellation the two upper hands acquire only a common
minus sign from the strict operation. The swap sends the positive
hand to 5. Even the output at 1 has the same law. The phase analyser
at 5 can finally distinguish the orders. The earlier [admission
test](ORDER.md) uses a different hand.

**Why every trial ends.** While both signs survive, the total spare
reserve in halves plus $2\sum_e E_e^2$ is three. Integer seams thus
allow at most one open unit edge. A face cannot pay out. From the
blank, a transfer other than cancellation moves one sign to another
neighbour. There are no triangles, so the next transfer must undo
that edge. Holds, waits and reserve changes remain possible. Unwinding
is always affordable, as is cancellation at the blank because it
releases two load units for one field unit. From every such opening
there is a uniform positive chance of finishing within two proposals.
The graph is finite, prices are bounded and readiness has a positive
lower bound. Hence termination is almost sure on 1–5. The row limit
in the generator would fail the run on overflow. It discards no trial.

## What the receiver computes

Form a word of accepted turns at the double. Use shared comparisons
in order at its current holder. Include approved holds as well as
transfers, ending with the setting at cancellation. A transfer has a
receiving work answer and phase tag. It moves the holder. Use the
recorded port and the choice sign, reversed on the second endpoint.
For each possible preparation $x$ start with $(0,1)$, apply both turns
per trip in the proposed order, then apply the recorded word. Call
the squared modulus of the second component $p_x$. The native fifth
analyser column is $e_4$, so this is the probability of tag 4.

For example, with no intervening turns the two predictions are
$(0.40613,0.87978)$ at setting 0 and $(0.20197,0.94631)$ at setting 1.
The same predictions apply after any number of extra ready marks
without a turn. Thus **the order signal is blind to elapsed ready
ticks at fixed word**. The matching of earlier answers is stronger
than matching the average speed.

The guess maximizes $h_x$, equal to $p_x$ for tag 4 and $1-p_x$
otherwise. The score fixed before drawing the 192 trials was

$$
\sum_i \log \frac{2h_{x_i}}{h_A+h_B} > \log 100.
$$

For a fair independent coin hidden even given the free records and
tag, the exponential of this score has conditional mean one. This
bound requires the specified random assignment, with the trial index
and preparation hidden. Two further log likelihood ratios compare the prediction with
other tag models on the same free word.

| Comparison | Log likelihood gain in nats |
|---|---:|
| Equal mixture, ignoring the hidden order | 35.460 |
| Erase coherence between the two upper levels after each turn | 36.113 |
| Retain the preparation and just the final free turn | 19.755 |

The [record](arrival.json) covers 2,110 guided offers and 22,020 free
offers, including 1,729 free waits. Homes 1 and 5 counted 2,867 and
2,933 ready marks in aggregate. The positive hand made 258 transfers
before cancellation. The detector got 59 of 78 trials with detours
and 87 of 114 without. Looking at tag 4 alone and guessing B when
present would give 141 correct. This last summary is descriptive.

## Independent check and limits

[Paired replay](paired_arrival.py) takes the archived answers and
replays each under both orders using the original comparison law.
The maximum change in any probability before the final tag was
below $3\times10^{-15}$. Both tag forecasts agreed to within
$4\times10^{-15}$. This replay checks the finite arithmetic on the
sample. The equality in distribution follows from the coupling.

Reproduce from the repository root with assertions enabled.

```sh
python -m model.candidate_laws.duet.openwave.calorimeter.flight --generate
python -m model.candidate_laws.duet.openwave.calorimeter.arrival
python -m model.candidate_laws.duet.openwave.calorimeter.paired_arrival
```

Each [archive](flight.json.gz) entry contains the arm, guide,
free records and a withheld native probability for audit. A comparison
stores kind, index, choice, ready mask, outcome and any work and phase
answers in the order defined in [flight.py](flight.py). Delivery of
the stopped lists uses the complete graph's flooding bound.

**2a · Particle and field tests.** The sign carries a readable memory
through motion and cancellation (04, 08). A classical device retaining
the rotations or an ordered log could reproduce it. The preparation,
turn law and analysers are supplied. No calibrated rest frequency (03),
radiation multiplicities (08), or spatial wave dispersion (30) follow.
There is no independent range or gravitational measurement here.

A [delayed question](MEMORY.md) tests how much of this reading
can be reproduced with one bit of memory or three symbols.
