# Can a settled source be turned before the choice of detector?

**2a and 2b · At most 33/40 correct on five equally weighted questions.** Observer 1028 on Level 4 and observer 32674306 on each of two bounded Level 202 collars reach this bound on their third receipt when they know the requested setting. The [earlier switch](../README.md) scores 40/40. It selects an instruction while the source is being prepared. Moving that choice past the last preparation payment changes what an observer can recover.

## The test and the protocol that attains the bound

Use the five sharp preparations of the [three facing pairs](../device.py), both signs equally and all 32 tickets per sign. Each trial starts afresh. Ask for the sign of the preparation using the detector that would be sharp after a quarter turn. The gate is given neither the input axis nor the detector choice. The choice is communicated only after the gate has finished. The decoder may know the choice, hence the input axis in this test. Every registration counts.

| Input axis | Requested detector | Correct per 32 for either sign | Effective choice of members |
|---|---|---:|---|
| Z (0) | Z (0) | 32 | 0 |
| L (1) | M (4) | 24 | 0 |
| R (2) | N (7) | 32 | 2 |
| M (4) | R (2) | 20 | 2 |
| N (7) | L (1) | 24 | 0 |

The [native experiment](acquire.py) completes the **straight** preparation first. Give two extra units to the first member of pair zero and to the first member of pair two and release ordinary service to settlement. At this point the buyer has received two marks and made one payment. Now perform the requested detector operation exactly as before. Give two units to the indicated member of **each** pair, including the two that already paid. Release ordinary service again. The buyer receives the third sign.

Multiply the signs of the three incoming masks and reverse the answer for detectors 1 and 4. This last convention is supplied to the decoder. It gives 132/160 correct for each pole on each mount. Simply multiplying the signs on this protocol scores 100/160. Leaving the completed source alone and applying the requested detector scores 112/160. The successful protocol can sacrifice questions to do better on others. It does not reproduce a quarter turn.

## Scope of the upper bound

* Start once the straight preparation is quiet, with no new copy of the ticket. The private books of the 39 preparation stations, the preparation program, grant history and labels identifying the trial stay inaccessible. The gate has no side channel from the source or the eventual detector choice. Independent randomization is allowed.
* Before the detector choice allow adaptive grants, parking stock at the sink, mounted payments and ordinary service. Decisions can use **all exterior records**, including auxiliary counts, changed routes and earlier replies. Neither unpaid door changes nor private label edits are allowed. Finish at a quiet cut with no pending transfers and at most one unit per working station. The gate must finish for every trial.
* The detector grants above are simultaneous in the operational sense that all six units are supplied before ordinary service resumes. No other operation intervenes before each pair's first issue. The decoder may even pool the exterior records and make further exterior inquiries. An absent or discarded answer cannot count as correct. No timing or matrix hypothesis enters the bound.

## Why there are only 27 cases

The [straight preparation replay](../../read.py) leaves every private helper at mask 7. The six facing members alone carry variable masks. All preparation hands, balances, credit and debit counts and public records are the same across tickets. No private order was sealed on a page. Later service never consults a station’s earlier tape to choose a payment.

**One bit per pair.** Both members face one another. Until the first issue of the pair, any incoming labels are independent of that pair’s two masks given the other information already obtained. Both masks begin with at least two labels, so growth cannot make a new two-label page. In the [service rule](../../../../../../../../../../../../../service.c), a received mask joins the recipient by bitwise union. Since the two base masks are 3 and 5, either already possibly 7, their union is always 7. The first issue thus removes the other member’s unknown sign from all future service, even if extra labels arrived earlier. A visit can pay more doors, but its first door still reaches the partner before that partner can issue. The same argument applies to mounted payments. [Full first-issue argument](../../../README.md#why-even-later-exterior-tests-cannot-retrieve-the-missing-bit)

We can therefore give the decoder an advantage. Whenever a pair first pays, reveal to the decoder the original sign of that first payer. Given these queried signs and the chosen controls, every exterior record can be simulated, even if its actual payload was obscured. Auxiliary counts and marks can communicate the queried signs but cannot reveal the discarded ones.

**Fixed first doors.** When a pair has not yet paid, the detector’s indicated member has either zero or one unit before receiving its two grants. It is then eligible in either case. Its partner has at most one unit. No carrier in a different pair is adjacent, as checked on each door chart. In the first service lane only selected members can issue. A newly funded neighbour outside the pairs cannot issue until the next lane. Thus even if the indicated member is in the second lane its partner cannot pay first. Its first door is unchanged. A missing second payment can cost the detector information, never gain a different query.

Each pair is consequently in one of three cases at the quiet cut. It first paid through the first member, it first paid through the second member, or its choice remains the detector’s bit. Write $C$ for the mask of pairs that already paid and $D$ for the subset that paid first through the second member. On detector $s$ the accessible signs are those of

$$
q=D\ \mathrm{OR}\ (s\ \mathrm{AND}\ \mathrm{NOT}\ C).
$$

**Why learning earlier signs cannot improve the bound.** For axis $i$, let $v$ denote the split bits and $x$ the three first-sign bits, with one for minus. The target sign is $(-1)^{\operatorname{parity}(x)+i\cdot v}$. Pool the two input signs equally. Conditional on every $v$, all eight $x$ are equally frequent. Thus every newly queried sign is a fresh fair bit, even given $i,v$ and all past queried signs. The gate transcript, including its stopping decision and the pair $(C,D)$, is independent of $i,v$. The target sign need not be independent of the transcript.

For any branch, including an adaptive branch, the full triple disclosed at $q$ is $x$ XOR the bitwise intersection of $q$ and $v$. Once that triple is specified, all decisions on the branch can be reproduced from its entries and independent coins. For every possible $v$ precisely one $x$ yields that triple. Conditioning on the branch and triple therefore leaves the split weights at their original values for that axis. The target sign is the product of the disclosed signs times $(-1)^{(i\ \mathrm{XOR}\ q)\cdot v}$. The best conditional accuracy is

$$
p_{i,q}=\frac{1+\left|\mathbb E_i(-1)^{(i\ \mathrm{XOR}\ q)\cdot v}\right|}{2}.
$$

The [reader](read.py) reconstructs all eight sign triples from the [earlier buyer records](../books.json.gz) for every axis and setting. It verifies this same conditional accuracy separately for each triple. Averaging the five accuracies for each of the 27 possible masks gives a unique maximizing pair $(C,D)=(5,0)$ with mean 33/40. Randomizing among cases cannot improve that mean. The [new books](books.json.gz) attain it with the stated sign convention.

## The smallest way around this test

If the apparatus may change which members receive the six detector grants after learning the requested setting, ask the straight source at $(a\oplus c,a,a\oplus b)$ instead of $(a,b,c)$ in low-bit-first order. This transpose of the split map gives every turned **product** on all 64 programs and eight settings. Changing the physical questions is detectable from the paid contacts. To test a change to the source itself keep the detector grants fixed and intervene before the first-issue restriction applies, for example while fresh instructions are still in transit. The bound concerns this finished cavity on one copy.

[A public clock test](PUBLIC.md) gives two settings that expose
any extra ticket information in a passive record if all six
balanced preparations are compared. Five preparations can miss
a signal that raises the score to 9/10.

## Replay

Run `python3 -IBS read.py` here. It checks the earlier archive, every new issue and receipt with a separate service replay, all 27 cases and the detector-remapping control. With the reference dependencies, `python3 -IB acquire.py` repeats the native acquisition. Two runs matched byte for byte after decompression. The new archive has 40 distinct writer programs times five detector choices on each of three mounts. The weighted questions reuse those 600 trials. No duration is inferred from service order.
