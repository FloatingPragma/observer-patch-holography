# A clock that also predicts the work bill

**2a · OW-03 and OW-30.** On each arm with the other supplier off, the same quantum description can give both the successive yes/no readings and the two measured bills. Under the assumptions below, five marks force at least **14 dimensions**. Every model at that minimum predicts the next answers. A classical cyclic counter can reproduce the comparison too.

[Purchase and controls](README.md) · [Exact calculations](clock.py) · [Earlier clock ladder](../../../../../../../independent_time/JOB_LADDER.md) · [Finite-word bound](../../../../../../../../../../../openRSI/phase_marks/PERIOD.md#a-finite-word-fixes-three-minima)

## What enters the fit

At U ask whether C paid in the named intake. Start with the first intervening intake after release. Take a fresh copy for each question. Also allow a copy to undergo the fixed purchase. Write $S=4-G_U-G_V$ for grants saved on this arm. These are observed prices. The following assumptions specify the model.

* A common autonomous Hamiltonian, a fixed binary effect and equal time $\Delta=T/2$ between marks. No one changes the question using a launch label or a time index. This is a local clock on one mounting.
* One fixed instrument on the same initial preparation can distinguish the two bills with certainty. It can be an entire purchase protocol represented at the initial epoch. Include any memory used to perform it. A preparation label passed separately to that instrument would invalidate the dimension argument.
* Use the [earlier conversion](../../../../../../../independent_time/LATE_CAPTURE.md) $\epsilon=\pi\alpha/T$ per grant, with action unit $\alpha$. The mean above a common ground is $(\beta+S)\epsilon$. This identifies differences in mean energy with differences in work. It is a hypothesis. The price itself need not measure an energy eigenvalue.

The first five answers and prices on each mounting give the following six cases. The far reader is U. The witness is V. The other supplier is off.

| First five | U bill | V bill | S | First three after a shift by one mark |
|---|---:|---:|---:|---|
| 01100 | 2 | 2 | 0 | 110 |
| 10011 | 1 | 2 | 1 | 001 |
| 10101 | 2 | 2 | 0 | 010 |
| 01010 | 1 | 2 | 1 | 101 |
| 10101 | 2 | 1 | 1 | 010 |
| 10101 | 1 | 1 | 2 | 010 |

## Why five answers suffice

Let $Q$ be the evolution through one interval. Supports of preparations with opposite certain answers are orthogonal. They are still orthogonal if the difference only appears after a common shift, since the evolution is unitary.

1. Use the first two rows. Take their translates by 0, 1, 2 and 3 marks. Each of the four signatures **011, 11, 100, 00** occurs twice. For example, 011 starts the first row and occurs two marks into the second. For 11 and 00 only the first two bits are needed. Each matching pair has different conserved means and therefore spans at least two dimensions, even for mixed states.
2. The three rows starting 101 have mutually orthogonal supports by their distinct certain prices. Their one-step translates starting 010 also span at least three dimensions. The six signatures are mutually distinguishable by their available bits. This gives $4\times2+2\times3=14$.
3. At equality the spans fill the space. $Q$ maps the 011 span onto 11, and 100 onto 00. It maps 101 onto 010 and back, using the three bits still available after shifting twice. The remaining images of 11 and 00 fill the sum of the 100 and 011 spans. Their next first bits are one and zero respectively, so the fixed effect forces 11 to 100 and 00 to 011. The spans cycle. Thus any continuation in this model repeats the answers determined by the first three. This predicts a bit at the next fixed date. The existence and identity of the next clock payer must also be checked.

Four marks would allow 12 dimensions. Replace the two four-cycles by independent three-cycles 011 and 100, beginning at the first letter. They give 0110 and 1001. Their spectra can have spacing $4/3$ and means $4/3$ and $7/3$ in grant units. Use the two-cycles below shifted down by $1/6$. The fifth readings invalidate this account.

## A sharp energy range under this conversion

For the word 01100 there are opposite answers at each separation 1, 2 and 3. The [finite-word mean bound](../../../../../../../../../../../openRSI/phase_marks/PERIOD.md#a-finite-word-fixes-three-minima) gives $\beta\epsilon\ge (3/4)\pi\alpha/\Delta=1.5\epsilon$. For the alternating word with $S=2$, apply the same bound from the top of a bounded spectrum, using $H_{\max}I-H$. Reversing phases preserves the orthogonality conditions. The top must exceed this mean by at least $\epsilon$. Thus the width is at least **4.5 grants**.

Both bounds are attainable. Use separate orthogonal blocks, even when two levels have the same number. These are energies in units of $\epsilon$.

| Clock output in order | S | Spectrum |
|---|---:|---|
| 0110 | 0 | 0, 1, 2, 3 |
| 1001 | 1 | 1, 2, 3, 4 |
| 10 | 0 | 0.5, 2.5 |
| 10 | 1 | 1.5, 3.5 |
| 10 | 2 | 2.5, 4.5 |

Within each block of length $p$, phase state $r$ has coefficients $\exp(-2\pi i rj/p)/\sqrt p$ in spectral order. The spacing $4/p$ advances $r$ by one modulo $p$ per mark up to a common phase. Project on the phases labelled one. Read the price pair on a separate copy at the initial epoch. It is constant on each block except the middle two-cycle. There the starting 10 phase gives bills 2 and 1 and the starting 01 phase gives 1 and 2. Both save one. The two questions are compatible in this fit.

## Six marks withheld

The first ten readings were known when we [registered the continuation](LATER_PLAN.md). For each single grant, read U on the arm whose V bill is one. The clock fit predicts **101010** on marks 11 through 16. The prediction includes the operational requirement that the named payers continue to arrive on separate marks. No purchase is made on the copies that run on. These data test the clock and its readout together.

| Starting appointment | All six correct | First miss |
|---|---:|---|
| Bounded Level 202, first | 256/256 | None |
| Bounded Level 202, sixth | 256/256 | None |
| Complete Level 5, first | 256/256 | None |
| Complete Level 5, fourth | 128/256 | 12 at reader 2018 |

All **896** successful continuations include the repeat scan. On the other 128, the intervening payer and companion arrive as predicted at 11. Instead of the next primary payer arriving alone, U then records **all three payers together**. It does so again at its next intake. The comparison does not split a single incoming group into separate dated observations. Every such trial counts as a miss. There is no inference of a different energy from the missing dates.

The recurrence is an operational prediction even without an assignment of elapsed time. To apply the quantum bound we additionally require the equal intervals. The later data do not count as an independent test of all models that predict the same alternation. Run `python3 -IBS clock.py` for the first five signatures, the exact spectral arithmetic and the [new receipts](later.json.gz).

[Timing the failures](DETOUR.md) gives a further test. The companion persisted on two delayed arrivals in a new preparation. Under the same calibration the [frequency bounds](BANDS.md) exclude treating the two bills as the sole determinant of a single oscillation frequency.

## Scope

This is a sharp bound for the **specified comparisons**, with the other source off. It does not encode the entire launch history. In particular the phase state can forget what B received before release. The earlier eight-level fit lacks room for the independent sharp prices here. It was tested on different purchases. The clock and price requirements both matter. If a price is supplied as an external label, its three values no longer force three orthogonal supports. If the two sources interact, the minimum clock prediction already fails on the left. The equal-spacing assumption must be checked against the [timing comparisons](TIMING.md). Neither the conversion nor its use for an individual particle follows from the dimension bound.
