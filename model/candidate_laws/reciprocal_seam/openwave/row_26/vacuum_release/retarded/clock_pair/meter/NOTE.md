# A colour hand that keeps its phase

One of the two balancing colours at receiver B can keep the same hand through successive readings. The active pair and its field are renewed on each reading. For a pair with dressed swap expectation $x$ and exchange exposure $b$, the hand advances by $\arctan(x\tan b)$ for $|b|<\pi/2$. Changing $x$ to $-x$ reverses the advance at **exactly the same visibility**. This separates a signed phase reading from a loss of contrast.

These are predictions for a commissioned receiver. The [two-station calculation](../NOTE.md) determines how the source changes $x$. This check tests whether an observer can read that change as the phase of a hand. It uses the [same law and booked apparatus](../../../../../../SPEC.md), with the field parked during the local exchanges. No archived release or clock observations enter.

## A comparison the owners can make

Take three neighbouring owners in path order C, L, R. L and R hold one colour and one lower in either order. C holds the neighbouring compensating colour. The other compensator stays parked. Before the source acts, the colour of the active pair is in a known reference direction, independent of its position. C carries the hand in an equal superposition of the reference and marked directions, called blue and red. The material directions all have charge $+1$ in thirds. Neither the active colour nor C has to move during the preceding field comparisons.

1. At the agreed receiver record, with all other operations parked, C transfers the colour hand to the active colour without recording its location. The two owners apply a sign to red at L, run their dressed contact for exposure $b$, and undo the sign. C then uses the same transfer to take back the hand. A matched unit-gap exchange gives $\sin^2(b/2)$ for the flip probability, on the commissioned first branch.
2. At C, on replicas stopped after the same number of cycles, read the colour in each of the [four calibrated qutrit bases](../../../../../row_12/INTERIOR_REFERENCE.md). Use every output. For their projectors $\Pi_{ak}$ and probabilities $p_{ak}$ the colour density matrix is $\sum_{ak}p_{ak}\Pi_{ak}-I$. The hand is $m=2\langle\mathrm{blue}|\rho_C|\mathrm{red}\rangle=\langle X-iY\rangle$. Its phase is positive for a positive small exposure on an even order. One may reconstruct $m$ directly by weighting each recorded colour by $2\langle\mathrm{blue}|\Pi_{ak}|\mathrm{red}\rangle$ and summing the four means.
3. Between cycles keep C's colour and refresh the other inputs, including the dressed order and the source history, independently of the hand. Each refresh must restore the same charges, comparison frame and clock schedule. The experiment supplies these preparations. No colour readout or copying occurs between cycles of a continuing run. Ordinary full exchanges along a booked corridor of equal-charge colours also move the retained hand to a fresh anchor with zero electric increment. A shared electromagnetic environment across cycles would require checking the independence assumption anew.

C counts completed comparison records. The quoted rates are per calibrated active exposure or per cycle. Converting to a rate per C tick requires measuring the duration of the entire cycle, including preparation and transfer, on C's record clock. A comparison at fixed cycle duration cancels that common divisor.

## Local pulses and unconditional transfer

For an oriented port with unit real colour axis $u$, expose it and its antipode by the same signed angle $t$. The two orthogonal colour projectors sum to $I-uu^\top$ and the weak projectors sum to $I$. The [registered generators](../../../../../../coupled/make_tables.py) give the joint pulse
$$
 D_u(t)=\exp[it(I-uu^\top)]\quad\text{on colour},\qquad e^{-it}I\quad\text{on weak}.
$$
Book each word as a single sealed local operation with no intervening electric advance, swap or copied label. Its net charge change vanishes. The sign at L is $D_u(\pi)$, six standard exposures on each of two antipodes. Marked red lies along $u$. Blue is perpendicular to $u$. Both blue and the lower get $-1$, red gets $+1$. Up to a common sign this flips just red at L.

The transfer needs a different sign that distinguishes either hand colour from a lower. There is a finite pulse word for it. Take $u,j,k$ from ports 0, 1, 8. Their three pairwise inner products have magnitude $1/\sqrt5$, and their product is negative. Set
$$
 W=D_k(\theta)D_j(-\theta),\qquad
 4\sin^2(\theta/2)=5/(1+1/\sqrt5).
$$
Then $u^\dagger Wu=1-|e^{i\theta}-1|^2(1+1/\sqrt5)/5=0$. Choose blue orthogonal to both $u$ and $Wu$. The pulse $D=W D_u(\pi/2) W^\dagger$ gives $i$ on both hand colours and $-i$ on the lower. This construction uses the same signed port generators at the calibrated additional angle $\theta\simeq2.38541$. It assumes adjustable exposures for the transfer. The basic sign and single comparison can instead be used on a hand prepared directly on the active colour, with both endpoints reporting their terminal colour outcomes.

Write $S_{CL}$ for the full exchange with its [native electric write](../../../../../../electric.py) and $H=\exp[-i\pi(I-S_{CL})/4]$ for a half exchange. The loads are equal. Apply
$$
 E=D_L^\dagger H D_L H.
$$
On two colours the pulses commute with the swap and $E=H^2=S_{CL}$. With one lower, conjugation reverses the sign of the swap, so $E=-iI$ and no electric word is left over. Transfer is $S_{LR} E S_{LR} E$. This addresses both possible locations using only the two adjacent edges. The intervening full swaps route one position through L and restore it. Their electric writes cancel since each $E$ restores the charge of each endpoint. Each order receives one colour exchange and one factor $-i$. This proves the transfer even when the order is entangled with the field. The two transfers together cost a common phase $-1$.

## What makes the phase persist

Let $S$ be the dressed L–R swap, $P=(I-S)/2$, and $x=\langle S\rangle=1-2\Pr(\mathrm{odd})$ on a fresh unmarked opening. On blue the exposure acts by $U=\exp(-ibP)$, and on red by $V=\exp[-ib(I-P)]$, because swapping the order changes the red sign. Thus the returning hand is multiplied by
$$
 z=\langle V^\dagger U\rangle=\langle e^{ibS}\rangle
   =\cos b+i x\sin b,\qquad |z|^2=1-(1-x^2)\sin^2 b.
$$
No factorization of the order and its electric environment is used in this step. Under independent renewal, $m_n=m_0\prod_{j=1}^n z_j$. Identical copies give $n\arg z$ in unwrapped phase, and visibility $|z|^n$. Reconstruct winding from successive stopped runs with the small-increment branch fixed in advance. For a finite total exposure $t=nb$, taking $b=t/n$ gives $m_n/m_0\to e^{ixt}$. This limit uses increasing numbers of preparations. It supplies no free oscillation with infinite coherence at fixed cadence.

For a source parameter $\epsilon$ the exact phase response per cycle at a fixed calibration is
$$
 \partial_\epsilon\arg z=
 \frac{\sin b\cos b}{1-(1-x^2)\sin^2 b}\,\partial_\epsilon x .
$$
Consequently the small-$b$ rate per active exposure tends to $x$, and its fractional response to $\partial_\epsilon x/x$ for $x\ne0$. In a two-setting comparison with the same blank $x$, the same coefficient multiplies the difference of initial slopes. When averaging settings first, use an independent draw each cycle and the average $x$. Repeating a fixed setting through all cycles and averaging the resulting complex hands would instead average $z^n$.

## Controls and resolution

The [replay](meter.py) uses the [flat charge-four one-hop calibration](../../release/readings.json), $x=0.9605141776$, as the input moment. It propagates all 27 states of the three owners with one lower and returns every probability of the four detectors. The [tests](test_meter.py) also vary both electric Fourier phases and correlate phase with order. Those checks test the detector separately from the source calculation.

| Opening at $b=1/32$ | Phase per cycle | Visibility after 256 renewals |
| --- | ---: | ---: |
| Flat calibration | 0.03001682 | 0.990373 |
| Opposite order sign | −0.03001682 | 0.990373 |
| Which order copied | 0 | 0.882479 |
| Sharp even | 0.03125000 | 1 |

[Full detector banks](readings.json). The flat hand advances 7.684307 radians. Keeping the **same** order and field through repeated exposures gives $\cos(nb)+ix\sin(nb)$, since $S^2=I$. At 256 exposures its wrapped phase is 1.722727 radians versus 1.401122 with renewal. The isolated swap eigenvalue gap remains one. A source change invisible to the dressed swap moment is also invisible to this hand.

For $M$ independent readings per basis, each real or imaginary weight is bounded by one. With probability at least $1-16e^{-M d^2/2}$ the complex error of a single four-basis reconstruction is at most $4\sqrt2 d$. At a true visibility $V>4\sqrt2 d$ the corresponding phase error is at most $\arcsin(4\sqrt2 d/V)$. Additional reconstructions require a joint error budget. The flat test reports predicted probabilities. It does not claim a resolved remote frequency shift, a universal clock law or a proper-time interpretation.

From the repository root run

```sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.clock_pair.meter
python3 -B -m "$p.meter"
python3 -B -m unittest "$p.test_meter"
```
