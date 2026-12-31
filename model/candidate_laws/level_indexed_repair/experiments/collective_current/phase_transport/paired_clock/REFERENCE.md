# Which sign did the circuit carry?

**Level-Indexed Repair v0.1 · 1 and 2a.** On the [return circuit](CIRCUIT.md),
an experimenter could compare the same opening with an empty
circuit or with all four phases occupied. The first comparison
gives one positive pair. The second gives three missing pairs.
Which comparisons can an instrument distinguish?

There are two precise limits. A purely negative account of the
one-pair cycle needs at least **six** negative counts. The full
reference attains six if a reference site may pay all or none of
its doors on a visit. If every reference site must pay one or two,
**no change confined to a finite part of the repeating chart**
can give a purely negative account. These results concern a
choice of reference for a payment pattern. Neither sign identifies
an electric charge. The final law remains open.

## One opening, two references

Take the train panel with C off. For each phase selection let
p be its nonnegative change in cumulative payments relative to
the empty circuit. Write P for the corresponding change with
all four phases present. The four copies use disjoint sites at
each step. Adding all four makes P repeat every four transfers.

At an ordinary visit write h for the first door, n for the
count and a minus subscript for the previous visit at that
site, two transfers earlier. In chart coordinates the actual
hand and count are

\[
       h+p_-,\qquad n+p-p_- .
\]

The hand is always reduced modulo three. Change the reference
and the signed reading together by setting

\[
 h'=h+P_-,\quad n'=n+P-P_-,\quad p'=p-P.
\]

The new ordinary traffic follows from the same recurrence with
all phases present. Its hands repeat after two visits because
the two counts sum to three. It uses all three doors at once
at just four sites, A, B, (−3,−3) and (−5,−3), and none on their
other visit. The actual hand and count above are unchanged.
The omitted copies are exactly the missing final doors in each
ordinary prefix of the filled traffic.

In particular both readings give the same **opening** in
[circuit_run.py](circuit_run.py). At the even sites use the
first count plus one for stock. At odd sites start with one
and use the same actual hand. Nothing changes outside the 23
sites of the circuit. With all other apparatus fixed, determinism
therefore gives identical records through settlement for each
finite preparation. This statement concerns two accounts of
one opening. Physically preparing the empty and filled controls
gives different readings. An independent choice of control
can distinguish the accounts.

## A lower bound on the number of missing counts

Work on the regular repeating interior with one retained unit,
no reserve and the same visits and cyclic door order. Use the single-phase circuit and a candidate alternative
four-transfer complementary reference with changes p′≤0.
Require the same actual starting hands and the same issue count
at every aligned visit, including visits with zero issues.
Both accounts use the signed prefix recurrence. The count n
may change but each prefix length must lie between zero and
three. This is a restriction on the accounts being compared.
The observer receives no visit index.

Put d=p−p′. Equality of issue counts gives
\(n'=n+d-d_-\). As both ordinary counts sum to three over
two visits at each site, d repeats every four transfers. Also d≥p.
For each phase, take the pointwise maximum of p over the
four occurrences of that phase in a lap. The four positions
of the pattern are disjoint, so the maximum equals P. Hence
d≥P, whose sum is eight at every transfer. Subtract the two
counts of p. There must be at least six negative counts in
magnitude at every transfer. Equality forces d=P.

## Why ordinary one- or two-door traffic is more restrictive

For every site and phase there is a visit with p=0 in a lap
because the four copies are disjoint at each transfer.
The alternative prefix is \(n'+p'=n+p-d_-\). Its nonnegativity
on that visit forces \(d_-\le n\), hence \(d\le3-n\).
The two hands differ by \(d_-\). Subtracting the signed
recurrences now gives a rule for d. The additional outgoing
contacts begin at h+n and run for d doors. Indeed the positive
prefix adds p doors there, and the negative prefix removes
d−p doors immediately after those. The incoming additional
contacts at the next visit must sum to d there.

At each site call the advances at the one- and two-payment
phases u and v. Then u≤2, v≤1, and keeping both new counts
in {1,2} requires \(0\le u-v\le1\). This leaves four
possibilities.

| Required rank | (u,v) | Newly required door |
| ---: | --- | --- |
| 0 | (0,0) | None |
| 1 | (1,0) | h+1 on the one-payment phase |
| 2 | (1,1) | h on the two-payment phase |
| 3 | (2,1) | h+2 on the one-payment phase |

Here h is the ordinary first door at the **one**-payment phase.
Requirements accumulate down the table. If already forced
neighbours supply a and b extra contacts to the two phases,
the required rank is at least \(\max(0,2a-1,2b)\).

A and B require rank three because each has a double meeting.
Starting with only these two lower bounds, propagate the table
for 60 rounds. The [finite check](circuit_reference.py) forces
a lower bound of one on 74 sites, two on 67 other sites
and three on 246 more. The latter include A and B translated
by (0,12), and also A and B translated by (−12,0).

The ordinary tile repeats under both translations. Apply the
same implication at each translated pair. By induction the
advance is maximal at A and B translated by (−12i,12j) for
all nonnegative integers i,j. In the box [−12m−2,0] × [0,12m]
this already requires at least \(2(m+1)^2\) changed sites.
Even a strip of fixed width could not contain the changes.

There **is** an alternative if the reference can change
everywhere. Swap the two ordinary visits at every site.
This advances the hand by n and pays the complementary set
of doors. In the equations above take \(d=3-n\), so
\(d_-=n,\ n'=3-n,\ p'=p-(3-n)\le 0\). The extra contacts
are all the previously unpaid doors. At each receiver their
number is exactly three minus its ordinary incoming count.
This gives a consistent reference throughout the repeating
interior. It changes no actual reading.

The exclusion and the global construction concern the infinite
chart. Neither extends by this argument through collectors or
around the Level 202 sphere.

Run `python circuit_reference.py` with assertions enabled to
check all sixteen changes of reference, the minimum and the
finite propagation step. The [tests](../../../../test_paired_clock.py)
also propagate each new door individually in a separate order.
