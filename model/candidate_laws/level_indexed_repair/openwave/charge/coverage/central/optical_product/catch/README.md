# Can two equal readings copy one deposit? · OW-01, OW-12

**For L alone, yes. For the reading L and T recover with either setting of the apparatus, no.** In a Level 202 flight D pays an initially empty X. On the matched control the flight stops at D. L and T read **3** for the catch and **0** for the control. One grant at D reads **1**. Two equal integer readings cannot add to 3. This comparison needs no assigned electrical gain.

A local grant at X also reads 3. Three D grants give 3 as well. Whether the common reading measures electric charge on every independently isolatable product is open. [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=catch-halves) · [Order of predictions and tests](PLAN.md) · [Finite proof](Common.lean)

**Changing the first door.** On the optical team’s 32 deliveries the fixed procedure detects four. A [matched vacant reference](DOORS.md) recovers all 32 and rejects all four dark or diverted controls.

## 2a · The same flight with and without the catch

Use the [optical team's release at 1940](../../../../../../experiments/particle_identification/photon/charged_target/converted_pair/CATCH.md), through B to T, back to B and on to D. Give D its next payment toward X. In the stopped control D begins vacant and keeps what it receives. Select D’s unused door to match its next door after paying X on the original. The paid path through B→D is identical. At settlement the task prices and doors of the three workers and both clock neighbours differ only in X’s holding. X's original receipt and D's issue remain in the flight history. Use fresh inquiries on copies.

Allow D, X and B to pay. Hold their other neighbours. Give X one common priming grant. On the stopped flight that fills a vacancy. On the original it lets X pay. Close this setup with one receipt each at L and T from separate neighbours. Give D one grant, let the workers clear, and close again. Repeat for five tests total. In each slot L records payment from X, T records payment from B, or both hear a gap (·). Each counts only up to its own next closing ticket. They align by question number.

| Preparation before common priming | L, T setup hits | Five answers | Common integer |
|---|---|---|---:|
| Flight stopped at D, doors matched | 0, 0 | · · L T · | 0 |
| D pays X | 1, 0 | · · T · · | 3 |
| Stopped flight then direct grant at X | 1, 0 | · · T · · | 3 |

A second priming grant advances both matched arms by another 3. Leaving D’s unused door unmatched gives **· L · · T** on the stopped arm. This control changes the reading despite the unchanged vacancy at X. It would be wrong to attribute such a contrast to X alone. [Stopped-flight acquisition](capture.py) · [Tickets](capture.json) · [Independent reconstruction](parity.py)

The observers are L = 32676876 and T = 32676884. Their closing neighbours 32670739 and 32676979 each make a full three-payment turn per closure. X = 32676889 pays L, D or R = 32676866. D = 32676894 pays B, N = 32676893 or X. B = 32676891 pays T, D or U = 32676874. No clock conversion is used. Both optical circulations and physical collars three and four give the same answers.

## 2b · What survives a change of apparatus?

Start at the matched resident opening with one holding each at D, X and B. Admit an unmarked batch of grants at X, D and B. These are the only allowed input stations for this theorem. The listeners receive neither the source names nor the number of grants. They keep their setup tallies and their answers to fixed D questions.

* **B held.** B can receive, including a direct grant, and makes no payment. L and T listen through seven D questions.
* **B working.** B can return payments. Five D questions suffice. No fixed sequence of four or fewer single-grant questions at these three workers recovers even the parity when only T’s setup parity and the later paired hits are kept. The [reader](parity.py) tests all 121 strings of length zero through four.

Make a reference list for each setting by admitting 0, 1, 2, … grants at X alone. The question words repeat after eight positions with B held and 21 with B working. Within each list the words are all distinct. Find the matching position $k$, counting from zero. Subtract that reference’s setup hits from the observed setup hits. Call the differences $a$ at L and $c$ at T. Both observers can now recover the same integer

$$s = 3k + 8a - c.$$

Here $c=0$ with B held. The coefficients follow from the three-payment turns. Neither listener was given the earlier optical detector gains.

### Why this covers arbitrarily large batches

The [finite transition check](read.py) starts at the prices measured on the catch. On every reachable resident position, adding X, D or B advances the position by 1, 3 or 8 with B working, modulo 21. With B held the advances are 1, 3 and 0 modulo eight. A single surplus moves until it reaches a held receiver.

Sequential and simultaneous admission give the same closing worker positions and exterior totals. A legal sequence cannot be first to exceed the issue count at any worker of a completed clearance. At that point its own earlier issues match and each neighbour has sent at most the completed number to it, leaving at most one holding. Clearing one grant at a time provides a finite completing sequence, still legal with the other grants waiting. Held receivers never pay back in this argument.

Write $x,d,p$ for the hidden numbers of X, D and B grants. Matching the question word matches the workers’ ready doors at the end of setup, as checked on every position. Their holdings have returned to one. The differences in issues from the reference are therefore full turns. At X they number $a$, at D call them $b$, and at B they number $c$ when B works. Each turn pays each neighbour once. Balance gives

$$3a=x-k+b,\qquad 3b=d+a+c,\qquad 3c=p+b\quad\text{(last equation only with B working)}.$$

Eliminating $b$ gives **$s=3x+d$** in either setting. Conversely with B held, $k=3s\bmod 8$ and $a=(s-3k)/8$. Thus $s$ reconstructs the entire held listening record, including the setup counts via the reference. Every function readable from these records in both settings must be a function of $s$, even if nonlinear. Every additive real reading common to them is proportional to $s$. This fixes ratios, allows a zero response and says nothing about extra records available to other observers.

L and T agree exactly for X versus three D with B held, and for X+B versus three D with B working. N hears one additional receipt on the three-D arm of each comparison. Including N changes the question. [Both settings, 20 shared inputs and six stopped controls](bridge.json.gz) · [Native acquisition](bridge_acquire.py) · [Reader](bridge.py) · [Proof of maximality on this domain](Common.lean)

## Why a single listener can see apparent halves

First let just L count how often X pays it. Keep the clock neighbour at L fixed. On matched copies admit one grant at a time at only one worker, close each grant locally and continue until working holdings and doors return. Totals exclude the closing tickets.

| B | Grants | Source | L | R | N | B when held | T | U |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| Held | 8 | D | 1 | 1 | 3 | 3 | 0 | 0 |
| Held | 8 | X | 3 | 3 | 1 | 1 | 0 | 0 |
| Working | 21 | D | 3 | 3 | 9 | — | 3 | 3 |
| Working | 21 | X | 8 | 8 | 3 | — | 1 | 1 |
| Working | 21 | B | 1 | 1 | 3 | — | 8 | 8 |

With B held and X driven, L hears hits at slots **1, 4, 7** after capture and **1, 3, 6** after filling X directly on the dark opening. Presetting the doors at D and B to their postflight positions restores the first answer and all later inquiry records. X's earlier receipt still distinguishes the histories. A short launch at B duplicates the local catch. [Acquisition](acquire.py) · [200 comparisons](books.json.gz) · [Independent source tests](../../../../../../experiments/particle_identification/photon/charged_target/converted_pair/ORIGIN.md)

With B working, one D plus one B and four B each score four against X's eight on L’s restored totals. On a fresh copy admit two such batches together without intermediate closures. Compare against one X grant. L receives one setup hit either way and all subsequent X challenges agree, including 42 directly observed closures for each repeated batch. The closing worker doors coincide, so the agreement continues. T sees the difference.

| Setup | Extra hits at T relative to X | $s$ | Six-valued reading |
|---|---:|---:|---:|
| X | 0 | 3 | 3 |
| Twice D+B | 1 | 2 | 4 |
| D+B and four B | 2 | 1 | 5 |
| Twice four B | 3 | 0 | 0 |

These exhaust all nonnegative pairs with each raw score four. Whenever two **identical** batches reproduce the future of X at L, the excess at T is odd even if L’s setup counts differ. For different batches the middle control shows why parity alone can fail. [Turn proof](Halves.lean) · [58 two-clock comparisons](parity.json.gz) · [Native acquisition](parity_acquire.py)

### An independent three-valued check

The [protected contact count](../../../../../../experiments/particle_identification/charge/README.md) gives a second way of testing the signed orientation. Read working holdings and next doors before and after the five D questions. Add R's and T’s receipts from the workers and remove the five known D contributions. The calibrated exterior coefficients at L, U and N vanish. This yields $-d$ modulo three on the resident batches. Independently T’s setup parity and the five paired answers give $s$ modulo two. There is exactly one value with both residues modulo six, $-s\bmod 6$. All six occur. No two equal such values sum to X’s 3. The ternary check uses additional observers and its original support convention.

**Independent check at B.** [Three new listeners](residue/README.md) learn a three-valued response from payment patterns. They distinguish two B grants from one D and reject the half-value prediction for equal-cost batches. Exactly the residue modulo three survives comparison with the integer above.

## What would make this electric?

The earlier [eight-worker instrument](../../../../../../experiments/particle_identification/photon/charged_target/converted_pair/CATCH.md) gives −3 for X and −1 for D. The present $-s$ agrees on both. This still leaves a real calibration ambiguity if other receivers contribute. Take L's restored count with gain one, add T’s count with gain $g$ and N’s with gain $n$, then divide by grants. Preserving X’s held rate of 3/8 requires $g+3n=-1/8$. D then gives 1/8 and B gives $-n$. With T alone this fixes $g=-1/8$ and predicts zero at B. With $g=1/16$ and $n=-1/16$ the two standards agree just as well and D+B gives half of X. That alternative uses extra information and fails the common B reading. A separate electrical comparison at **B** would distinguish the predictions even when X and D agree.

This experiment proves indivisibility of one measured response to the allowed grants. It neither separates two physical products nor rules out three constituents. To use the result for OW-01 and OW-12, establish which response tracks a calibrated electric interaction and which isolated products it covers. The [matter-code proof](../../../../../ChargeSpectrum.lean) has its own coverage premise. Three further comparisons matter here.

* [Extending the signed reading](GROWTH.md) through 31 observed turns forces a magnitude of at least 27 somewhere among 46 stations if the specified outlet standards and ternary residues hold throughout. This constrains a proposed electrical extension.
* [The optical team's three-region comparison](../../../../../../experiments/particle_identification/photon/charged_target/converted_pair/SPLIT.md) tests resolved thirds with selective electric exposures. Detector funding changes the number of outgoing receipts.
* [A two-current alternative](UNIFORM.md) gives a rate bound for resolved fractional contributions, including both charge signs. A uniform gauge probe admits an unresolved three-constituent alternative.

## Reproduce

Run `python3 -IBS read.py` here for the [replay](replay.json), both clocks, the common integer and the stopped controls. Run `python3 -IBS growth.py` and `python3 -IBS uniform.py` for the extension and rate checks. With the native simulator dependencies run `python3 -IB` on each of `acquire.py`, `parity_acquire.py`, `capture.py`, `bridge_acquire.py` and `growth_acquire.py` to compare both collars against the stored receipts. From the repository’s Lean directory run `lake env lean` on the absolute paths to `Common.lean`, `Halves.lean` and `Growth.lean`.
