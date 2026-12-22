# Can a stationary sign reproduce six journeys?

**Yes. Observer 4 gets exactly the same phase distribution after
twelve transfers as when the sign never left 0.** Even the sequence
of ready and wait answers seen by successive holders and their
partners has the same law. A second preparation with an upper
reference resolves the six returns. It reads the accumulated link
phase with opposite orientations for a double and a vacancy.

[Native check and detector calculation](axial.py) · [Receipts](axial.json)
· [Could random phases hide in the average?](RESIDUAL.md)

## 2a · Which replies do we compare?

Use Duet L0 with the ordinary exponential repair. Put a double
($s=1$) or vacancy ($s=-1$) at 0, its opposite at 4 and singles
elsewhere. Edges start blank. Set reserves at 0, 1 and 6 to four
whole units, the rest to three. Set the hand at 0 to the sharp
ground $e_0$ and all others to $e_4$. First perform a hold on
0–6. This oblique turn generates coherence between scores zero
and one from the sharp input.

Use guided requests throughout. Repeat each request until both
participants approve together. Keep every answer. Compare six
identical blocks of one kind or the other.

* **Journey.** Hold the sign at 0 on 0–1. Move it to 1. Hold
  it there on the same contact. Return it to 0.
* **Stationary.** Hold the sign at 0 on 0–1. Pay a half 0→6,
  then a half 1→5. Hold again at 0 on 0–1. Pay 1→0 and 5→1,
  then route one half along 6→15→5→1.

Each block restores all prices, loads and edges. Both treatments
use the same opening. After the last block cancel on 0–4, testing
the two settings on separate copies. Observer 4 records its phase
tag at this cancellation. Sum over both work records and every
other tag. Every request completes almost surely because the fixed
finite reserve budget gives positive lower bounds on readiness.
The final cancellation leaves single loads and a single written
edge with no positive face. Five rounds of neighbour union suffice
to deliver the reports to all twenty homes.

On each attempt involving the sign keep the reply of its current
holder followed by the partner's reply. On a move use the sender
and switch to the new holder from its next question. Keep the
grouping by request. The two clocks are the holder's ready count
and total question count. Count replies even on a partner wait.
This comparison omits operation names, addresses, offers missing
the sign and the separate labels at each displaced single. The
full journals easily distinguish the two preparations.

## 1 · Why all retries agree

Exactly four requests per block touch the sign. On both arms both
partners' prices on these requests are 4, 4, 3.5 and 3.5 respectively.
Each partner facing the sign has upper score
$\gamma=(3+\sqrt5)/2$. The two failed or successful replies at a
given attempt are independent conditional on the incoming hands.

Let $U$ be the axial hold turn on the sign on 0–1. Either hold
acts by $U$ on the sign, either move by $U^\dagger$. Every readiness
filter commutes with them. An axial hold before each move also
cancels the turn on the displaced upper single. Its detector returns
tag 4 with certainty for all work answers. The returning traveller
acquires the link matrix $\exp(isY/3)$, where $Y$ has entries $1/3$
on the lower triplet and $-1/2$ on the upper doublet. It has no
relative effect inside either block.

In the stationary sequence 1 stays upper through all turns and
payments. The twelve holds give $U^{12}=I$ on the sign and the
inverse power on the hand at 1. The other helpers undergo only
scalar filtering in their upper blocks after preparation.

Consequently at each corresponding attempt the score populations
on the sign agree given the same previous paired replies. Induction
gives equality of the entire paired reply law, including every
possible length. After six blocks, for each such history, all
hands agree up to scalar phases in the sharp preparation. Thus
every common continuation has the same fresh response law if
the next choices do not depend on older distinguishing records.
This includes a fresh free lottery. It excludes looking up the
earlier journal.

## 2a · Sensitivity to one extra phase step

For the control replace the initial input at 0 by
$(e_0+e_3)/\sqrt2$ and omit the common generating hold. The
paired replies still match. Six returns now multiply the upper
component relative to ground by $\exp(-i5s/3)$. Compare the
predicted tag 0 probabilities at 4 after summing all retries.

| Input and sign | Motion | Setting 0 | Setting 1 | Additional angle in $e^{-i\phi}$ |
|---|---|---:|---:|---:|
| Sharp, double | Either | .39787475 | .47848397 | 0 |
| Sharp, vacancy | Either | .48128129 | .39787475 | 0 |
| Upper reference, either sign | Stationary | .63289505 | .41703938 | 0 |
| Upper reference, double | Six trips | .37336315 | .31834234 | $5/3$ |
| Upper reference, vacancy | Six trips | .55581912 | .65216487 | $-5/3$ |

Two calculations check all five tag probabilities at both
settings. The first sums the full native pair instrument over
every retry word. For failed joint branches with diagonal entries
$d_{ki}$, multiply matrix element $i,j$ by
$1/(1-\sum_k d_{ki}\overline{d_{kj}})$ before applying all
successful branches. The code checks that the two outgoing
marginals factor before continuing.

The second uses only the travelling hand. For its two filter
amplitudes $a_i,b_i$ on ready and wait, and peer ready probability
$r$, the multiplier for each completed request before its turn is

$$
 G_{ij}=\frac{r a_i\overline{a_j}}
 {1-b_i\overline{b_j}-(1-r)a_i\overline{a_j}} .
$$

Apply twelve factors with both prices 4 and twelve with both
prices 3.5. Before the final turn use the factor for prices 4
and 3 and the strict upper sign. The work filter attenuates
cross-score entries by $(2\sqrt{22}+2)/15$ before phase detection.
Both calculations agree within $2\times10^{-12}$ in floating point.

For a possible extra common angle on the excited lower plane in
the sharp experiment, read the sum of tag 0 and 3 probabilities.
For the upper reference use the difference, with the angle on
the upper plane. The two settings give a constant column plus
a matrix times $(\cos\phi,\sin\phi)$. Compute that matrix from
the calibrated instrument at angles zero, $\pi$ and $\pi/2$.
These are sensitivity calculations. The absolute determinants
exceed .000796 and .125 respectively. The recovered sine and
cosine agree within $10^{-10}$ with the table. Adding one extra
$1/16$ radian step in the sharp experiment changes at least one
tag sum by more than .00147 for each sign. No such shift was
used to generate the readings. Whole turns remain ambiguous.

## 2b · Support, clocks and energy

The [receipts](axial.json) include 16 seeded direct runs with
765 attempts and 648 joint approvals. Each entry's trials are
in setting order. Each request gives its kind, index, choice
and strings for every attempt. The first two letters are ready
or wait in native home order. Digits give work then phase answers
at newly single homes. Coupling the uniforms of the two paired
replies across the arms checks the implementation. The identical
law follows from the induction, with no sample precision assumed.

Under unsteered proposals, one sufficient address match requires
exactly the indicated request again after every wait and no other
proposal between steps. For offer weight $w$ and joint ready
probability $p$ at fixed score the chance at that step is
$wp/[1-w(1-p)]$. Sum products over the two starting score weights
after generation, using $w=13/1200$ for loads and $2/1200$ for
reserve. In the sharp preparation the resulting probabilities
through one specified stop setting are $3.83\times10^{-55}$ for
the journeys and $1.32\times10^{-149}$ for the stationary arm.
This is a support check. Matching offers in a free run weights
the wait histories differently from the guided experiment.

The six outward debits are refunded. The stationary payments
also restore the opening balances. The same final strict charge
is paid on both arms. This comparison cannot extract a kinetic
work difference or fix the separate rest energies from the pair
charge. A local oscillator responding to the counted approvals
remains viable for the sharp clock. No calibrated spatial speed,
proper-time conversion or physical recoil has been measured.
The extra phase in the control follows from the signed links.
