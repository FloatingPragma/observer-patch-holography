# Which replies advance a freely launched clock?

**A sharp input moves from 0 to 4. The next receiver at 7 can recover
an advance of 0.0625 radians per approval at 4 and zero per wait.**
The move starts the beat. The subsequent delay, including the event
which ends it, comes from ordinary Duet offers. Neither participant
sets the duration.

There are two tests. A [finite inversion](stop_pencil.py) uses exact
probabilities. A [separate simulation](free_stop.json.gz) samples the
reports after the first move. Neither result identifies the individual
rest energy of the sign.

[Full instrument](stop_native.py) · [Reduced simulation](free_stop.py)
· [Frequency search](stop_score.py) · [Stationary comparison](FREE_GAPS.md)
· [Earlier free releases](README.md)

## 2a · What 4 and 7 report

On L0 give 0 a double and 7 a vacancy, or reverse both. Start with
single loads elsewhere and blank edges. Give 0 the sharp lowest score
and everyone else the upper ray $e_4$. Give 0 reserve $Q+1/2$, give
4 reserve 3.5 and all others 3. Use any finite half-unit $Q\ge3$.
The clocks are the homes' own replies. The comparison uses no time
assigned to a global list.

Start on a specified **outcome** of the free lottery. The first question
of 0 and of 4 must be the same load move 0→4, with phase tag 4 on
the single left at 0. Keep every work answer. Its probability is
between .01427 and .03882 on the four tested prices 3, 3.5, 6 and 19.
The factor for the offer alone is $13/250$. Each home sees weight
165 out of 1,200 and they share an edge of weight 30 and two faces
of weight 25 each. No disjoint earlier question can move a load
or change a price. The sharp input has no initial phase between scores.
The port turn on the move leaves ground weight .935692 and a coherent
excited component. Observer 4 now holds the sign at price $Q$.

From the **next** question at 4 count approvals $k$ and waits $w$,
including the terminal approval and every approval when a partner
waited. Stop at the first of

* an approved cancellation with 7,
* an approved load comparison with 0, whether holding or returning,
* a payment from 4 to a neighbour.

Count the latter two as competing exits. On cancellation, record the
setting $j$ and whether 7 reports tag 0 or 3. In a second reading
discard **all** meter labels at cancellation. Use just whether the
very next question at 7 gets a ready or a wait. A question outside
7 cannot alter its price or
hand in between. Each detector alone gives the inversion below.

## 1 · Why the stopping rule is observable

While the window remains open, only 4 has spare reserve, if any.
The other neighbours have upper hands and remain at the floor.
A blank move to 3 would leave one endpoint below the floor and
blocks the hold as well. Only the edge to 0 has writing. A face
cannot pay. Every nonterminal encounter acts diagonally on the
travelling hand. Quiet turns elsewhere preserve the upper score.

Write $d=\exp[(\gamma-3)/16]$, $\gamma=(3+\sqrt5)/2$. Conditional
on a ready at 4, the probabilities of stopping and of a strict
exit at either **specified** setting are respectively

$$
 h=(52+6\,{\bf1}_{Q>3})d/165,\qquad c=13d/165.
$$

These are also readable as the corresponding proportions on the
first approval. The [enumeration](stop_native.py) checks the offers
and prices. There are 26 slots for each load arm and six slots for
outbound payments. The other outcomes have no effect on the rates.
The number of approvals is geometric with parameter $h$. The
probability of reaching the detector at all is $2c/h$, one half
at the floor and $13/29$ above. These are per launch, before seeing
any clocks or terminal labels.

### Agreement through settlement

A successful trip ends with all single loads and at most two unit
edges. All faces are stable. The other exits close only the measurement
window. For the full process, the following reachability argument
also covers missed launches.

At fixed finite budget there are finitely many classical ledgers.
Prior to cancellation, from any reached ledger undo the load moves
and payments since the last positive face repair, or since opening
if none occurred. This is a possible continuation of the ledger.
It does not require undoing measurements. A swap back is affordable
because its two alternatives restore the earlier balances or hold.
At the end of this path at least one whole unit is available in
halves, either from the face or from opening.

Direct each nonzero writing from positive to negative contribution
to the divergence. The divergence is current signed load minus
opening signed load. Its paths run from the current double and
original vacancy to the current vacancy and original double, with
zero-length paths allowed. If the current double can reach the
vacancy, follow that path to cancellation. Each move decreases
the magnitude of a writing and refunds work. Otherwise send the
double to its original home and move the vacancy backwards along
the other path. Any earlier meeting can cancel. This leaves a
circulation. Unwind cycles touching either sign by the same moves
until all edges at both original homes are blank. The other sign
can terminate a cycle early by cancellation. Route a half each
to 0 and 4. The blank step to 4 followed by cancellation at 7
is now affordable.

Each specified finite continuation has positive probability bounded
away from zero over the possible hands at this budget. Finitely many
ledgers give a uniform positive chance of cancellation in a bounded
block. After cancellation any positive face repair decreases the
integer sum of squared writings, with no further load changes.
Settlement therefore occurs almost surely. Five rounds of neighbour
union suffice to deliver any finite set of these records to all
20 homes. That is a delivery bound, separate from the timing at 4.

## 2a · Nine count pairs predict a tenth

For detector $j$'s setting, take the **joint** probability of
$(k,w)$, that strict setting and the indicated detector response,
all conditional only on launch. Divide by

$$
 {k+w-1\choose w}(1-h)^{k-1}c .
$$

Call the two resulting numbers $y_{kw}$, a column indexed by setting.
There are $k-1$ nonterminal approvals, and the final event must be
ready. Prior filters commute. This division removes the stopping
weights while retaining all attenuation and phase information.

With fixed linear detection on two diagonal scores the column has
two population terms proportional to $p^k(1-p)^w$ and $q^k(1-q)^w$,
where $p<q$ are the two ready probabilities. The remaining term is
a fixed real linear map of the real and imaginary parts of
$\alpha^k\beta^w$, where

$$
 \alpha=\sqrt{pq}\,e^{i\omega},\qquad
 \beta=\sqrt{(1-p)(1-q)}\,e^{i\nu}.
$$

The unknown coefficients include the launch, turns and final detector.
At 7 the sharp tag grouping reads ground population after the last
turn. The next-answer detector reads an affine function of that same
population, with slope
$e^{-(Q+1/2)/16}[(1+e^{\gamma/16})/2-e^{1/16}]>0$.
Its response is weaker. The two readings are correlated.

Set $z_{kw}=y_{k+1,w}+y_{k,w+1}-y_{kw}$. Both population terms
cancel. An arbitrary constant phase per **question** makes $z_{20}$
and $z_{11}$ parallel since they have equal total count. On Duet,

$$
 z_{11}=\sqrt{(1-p)(1-q)}\,z_{10},\qquad
 \det[z_{20},z_{11}]\ne0.
$$

The determinant uses five count pairs at both settings, namely
$(2,0),(1,1),(3,0),(2,1),(1,2)$. For the full inversion use
$1\le k,\ k+w\le4$ except $(1,3)$. Put
$D=[z_{10},z_{20}]$ and compute

$$
 A=[z_{20},z_{30}]D^{-1},\qquad B=[z_{11},z_{21}]D^{-1}.
$$

These are multiplication by $\alpha$ and $\beta$ in the same unknown
basis. The determinants give $pq$ and $(1-p)(1-q)$, hence both rates.
Dividing each trace by twice the square root of its determinant gives
the cosine of the phase step. The inversion uses neither a supplied
angle nor a calibrated detector matrix. Conjugation and whole turns
remain ambiguous.

**Withheld prediction.** Use $z_{12}=Bz_{11}$ to predict the missing
$y_{13}=Bz_{11}+y_{12}-y_{22}$. Restore the stopping weights before
comparing with the forward law. At $Q=3$ for a double leaving 0,
the joint ground-tag probabilities at settings 0 and 1 are .0002697645
and .0002872826. Using the next reply alone gives .0002664411 and
.0002667844. All 32 predictions across signs, prices, settings and
detectors agree with the forward probabilities to within $10^{-42}$
in interval arithmetic. These tests omit the last pair from the
inversion on the known law. They use no sampled counts.

For each sign and either detector, [256-bit intervals](stop_pencil.py)
exclude zero for both determinants at all four prices. The smallest
absolute equal-count determinant is only $2.48\times10^{-14}$ rounded
down. The exact distinction extends to every finite $Q$ in this
opening. For the tag detector, $|\det D|$ is a price-independent
detector factor times
$|\alpha|^3|\alpha+\beta-1|^2|\sin\omega|$. The factor is nonzero
by the floor check and $|\alpha|+|\beta|<1$ since $p\ne q$.
Changing to next replies multiplies the determinant by the positive
slope squared. No uniform precision at large prices follows.

| Test | Result at probability resolution |
|---|---|
| Either sign, tag or next reply at 7 | Principal magnitude .0625 per ready, zero per wait |
| Flip to advancing on all questions | .0625 on both, equal-count determinant zero |
| Suppress phase or erase the cross term | No invertible pair |
| Put the opposite sign at 3 instead | Axial terminal turn, no invertible pair |

For an independent calibration, the inverse price per whole unit is
$2\log(d/r)$, with $d=165c/13$ and $r$ the next ready probability
at 4 after it received upper tag 4 at cancellation. Its incoming
price then is 3.5. This gives .0625. The log ratio of the two ready
probabilities inferred from the counts alone gives .0625 as well.
The agreement uses Duet's exponential response and phase convention.
It prices a transition. The [individual shares of rest energy](../radar/PARTITION.md)
are still ambiguous.

## 2b · What a finite sample resolves

[Simulation and score](STOP_SAMPLE.md) · [Three gaps on a prepared stationary sign](FREE_GAPS.md)

The clock advance follows the released sign through a move to a
second home. The duration at 4 has no external drive. A local
oscillator transported with the sign remains consistent. This
does not measure an inertial rest energy, a spatial wavelength,
time dilation or proper time.

~~~sh
python -m model.candidate_laws.duet.openwave.free_age.stop_native
python -m model.candidate_laws.duet.openwave.free_age.stop_pencil
~~~
