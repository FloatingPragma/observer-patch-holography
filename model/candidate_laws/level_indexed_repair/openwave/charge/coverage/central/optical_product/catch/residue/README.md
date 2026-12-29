# Which answers survive a change of listener? · OW-01, OW-12

**L, U and V independently recover the same three-valued reading that an earlier 85-site experiment found.** They learn it from when payments arrive, without being told what any station is worth. Two grants at B give the blank reading. One grant at D gives a different reading. This rules out valuing B at half of D **for this shared response**. Whether an electric probe agrees is a separate, testable question.

[Four-frame replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=three-listeners) · [Predictions before each acquisition](PLAN.md) · [Paid records](books.json.gz) · [Timing control](resolution.json.gz) · [Electric test](ELECTRIC.md)

## 2a · Who hears what?

Start on the [Level 202 release from 1940](../../../../../../../experiments/particle_identification/photon/charged_target/converted_pair/CATCH.md). The flight reaches B, then T, B again, D and finally X. Let the workers finish. Make matched copies. Allow seven stations to pay, with the exterior held. Fill the vacancies at N and Z, give D three extra grants and let the seven clear. Give the hidden test batch and clear again.

On each copy ask one question repeatedly. Give the indicated worker one grant and let the seven finish. A separate neighbour then makes three payments in one full turn. Exactly one reaches the listener and closes that question. The listener counts a hit if the worker paid it before that closing ticket. Otherwise it records a gap. Each compares by question number on its own clock.

| Listener | Worker receiving the probe grant | Outer worker | Clock neighbour |
|---|---|---|---|
| L 32676876 | X 32676889 | R 32676866 | 32670739 |
| U 32676874 | B 32676891 | T 32676884 | 32676965 |
| V 32676868 | N 32676893 | Z 32676882 | 32674307 |

D is 32676894, adjacent to X, B and N. The probes use separate copies because asking changes the next response. Setup receipts, funding labels and final task prices are kept for audit. The listener decodes **only its own follow-up hits and gaps**. The controller supplies the question schedule. There is no comparison of elapsed times across copies.

Each listener hears 18 hits in 40 questions, then the same sequence again. Start by treating rotations of a sequence as the same pattern. Give all 56 batches of at most five grants at T, R and Z. Join patterns belonging to the same trial across listeners. The 15 patterns at each listener fall into **three shared groups**. Name the groups 0, 1 and 2 using the blank, one T and two T. Freeze this calibration before decoding the other 24 batches.

## Which five-grant preparations agree?

The [earlier two-listener experiment](../README.md#what-would-make-this-electric) left two ways of adding receiver counts that give X three times the value of D. They disagree at B. If B counts zero, A should match H. If it counts half of D, A should match J. A common cost eliminates a fixed offset per grant as the explanation for the difference.

| Hidden batch | Value if B is zero | Value if B is half | Earlier integer $s$ | Dated position $w$ | Circular group |
|---|---:|---:|---:|---:|---:|
| A · 5D | 5 | 5 | 5 | 5 | 1 |
| H · X + 2B + 2D | 5 | 6 | 5 | 5 | 1 |
| J · X + 4B | 3 | 5 | 3 | 0 | 0 |

**A matches H.** The half-value assignment gives the same number to A and J, so no function of that number can predict even the circular reading. This test leaves room for other observables. B moves the dated position by six, even though it leaves the circular reading unchanged. Full local histories may distinguish preparations with the same shared reading.

## 2b · How much can three observers agree on?

Keep the starting question this time. In the [finite calculation](predict.py), consider every possible setting of the seven next doors. Three priming grants at D send the 2,187 settings to 960 positions. Each single grant permutes these 960. Starting at the measured opening, batches at X, D and B alone reach every one. Grant-by-grant calculation covers batched admission by the [legal clearance argument](../README.md#why-this-covers-arbitrarily-large-batches). All seven workers return to one holding before each question. The 40 questions restore their doors exactly.

Make a vertex for each listener and possible answer sequence. Connect vertices for matched preparations. A result that each listener can recover independently must be constant along every link, hence on each connected component. Conversely a listener can report its component from its own sequence. This counts all possible shared answers, including nonlinear ones. Pooling raw records would be a different experiment.

| Data retained | Distinct sequences at each listener | Answers common to any chosen pair | Answers common to all three |
|---|---:|---:|---:|
| All 40 local dates | 540 | 225 | 15 |
| Only the circular pattern | 15 | 3 | 3 |

**The 39th answer matters.** With just the first 38 answers the graph for all three is connected. At 39 it has 15 components. In a separate acquisition L heard exactly the same first 38 answers for **3B** and **D + 2T**. The last two were gap then hit for 3B and hit then gap for D + 2T. The dated positions were 3 and 5. This pair tests the predicted boundary. The full graph establishes the count.

Number the 15 components by giving D zero through fourteen grants from the opening. Write lower-case letters for grant counts. The verifier checks the change under each possible next grant on every position, giving

$$w=d+6(x+b+n)+2(t+r+z)\pmod{15},\qquad \text{circular group}=-w\pmod3.$$

As a separate check, recover the [85-site calibration](../../../../../../../experiments/particle_identification/charge/README.md) from its archived rosters. All exits from the seven workers have zero weight in that calibration. With the same door order and the opening subtracted, its offset sum equals the learned circular group at **all 960 positions**. The 960 comparisons use enumeration. The 56 calibration trials, 24 withheld batches and two timing controls use actual payment books.

**Can a remote listener recover this reading?** [Observer 32670725](REMOTE.md) loses every common distinction when N opens on a five-worker path. On seven workers, changing which end receives the inquiry restores the three-valued reading.

## What survives changing the apparatus?

Restrict to grants at X, D and B. The earlier apparatus, with B either held or working, has common integer $s=3x+d$. The three new listeners can independently recover $w=6x+d+6b$ modulo 15. Even with all dates retained, **exactly three answers are common to both procedures**.

Indeed $w$ and $s$ agree modulo three. At any fixed $s$, take $x=0$, give D exactly $s$ grants and vary B from zero through four. This reaches all five compatible positions. Any function of $w$ that agrees with a function of $s$ must therefore depend only on the residue. [Lean proof for arbitrary decoders and composable phases](CommonResidue.lean)

The distinction is visible in the books. Eight grants at X, eight at B, eight at N and three at D give identical future payment sequences over all 80 questions at each probe and identical final worker prices. Their setup books differ. On the common input menu the earlier integer reads **24** for eight X, **0** for eight B and **3** for three D.

A nontrivial multiplicative phase recoverable from both readings must give a third root of unity at D and the blank phase at B and X. The paid experiment supplies no physical electric turn. [Three independent phase comparisons](ELECTRIC.md#does-the-common-three-valued-count-measure-charge-modulo-one) test that identification without fitting a gain at B. A comparison to the electron unit, coverage of isolated products for OW-01 and the constituent and separation tests for OW-12 remain open.

## Reproduce

Run `python3 -IBS read.py` here to reconstruct the listeners’ decisions, replay all payments and check the finite table. With the reference simulator dependencies run `python3 -IB acquire.py` and `python3 -IB acquire.py --resolution`. Both check both circulation senses and physical collars of widths 3 and 4 against the stored books. From the repository’s Lean directory run `lake env lean` on the absolute paths to `CommonResidue.lean` and `Electric.lean`.
