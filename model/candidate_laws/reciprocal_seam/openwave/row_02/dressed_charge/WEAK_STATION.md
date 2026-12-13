# Can a neutral supplier pay for the charge while it can move?

**X gives up 2.0338 to 2.0399 neutral exchange units. The charged chamber reads 3.4171 to 3.4206.** The difference is the exchange energy of the blank replaced by the charge. On fresh simulated copies 774,259,924 of 774,260,231 lower receiver readings agree with both readings at X. The other end can be any of four chambers. Their location and exchange records select a standing wave on this apparatus.

[Simulation](weak_station.py) · [Independent evolutions and integer tests](test_weak_station.py) · [The reference](WEAK_REFERENCE.md) · [Energy of the active contacts](WEAK_ACTIVE.md) · [Earlier supply with a correlated witness](WEAK_SUPPLY.md)

## Local preparations and records

Use the [four-chamber opening](WEAK_REFERENCE.md#four-blanks-of-equal-price) on replicas of booking 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The receivers in order A,B,H,Z are 1553752664, 1553752667, 1553752688 and 1553752996. Use the same donors and backing, including both signed copies of every link. X 1553752998 holds two neutral uppers uniformly mixed over the 66 unordered pairs of ports. Its divergence is zero. Prepare X independently of all other owners. No entangled witness is used.

Keep the odd background and test for the incoming transverse singlet $u$ at B, the equal sum of the first two singlets in the opening. The joint probability is $1/(24\cdot4)$. The singlet test occurs at insertion, after the early wait. Before it the whole background has a sharp exchange sign. Apply the [strict B service](WEAK_REFERENCE.md#who-supplies-the-charge) with both coins and the uniform donor return. Keep every price of the odd angular four with weak doublet. Before the vacancy and angular tests the two donor flags and order give another factor $1/(12^2\cdot2)$. The donor loses one load and one negative charge. The chamber gaining both is identified at the end by outward flux $-6$ thirds in place of $-3$.

X reads its original internal exchange frequency on a local clock. At insertion measure its occupied pair $w$. Retain all outcomes $|w\rangle\langle w|$ in distinct records. Leave X in that word. Measure its final frequency. For spectral projectors $P_i,P_j$ at X the weight before timing selection is
$$
 b_{ij}=\frac1{66}\sum_w(P_i)_{ww}(P_j)_{ww}.
$$
The initial frequency meter can be applied before the experiment because the input is maximally mixed. Its output conditions the initial spectral weights by the meter response. The final frequency and the charged internal frequency commute with the cut and each other. The clocks, coherent timing, local controls and preparation are supplied. As in the previous comparison the energy account concerns the endpoints, with degenerate control memories there. It omits intermediate work during the gates.

## All possible bills

Write $r=(5-\sqrt5)/2$ for the exchange price on each blank. There are exactly three internal prices $x$ on the angular selection.

| $x$ | Weight before the common divisor 27648 | X before | X after |
|---|---:|---|---|
| $5-\sqrt{10}/2$ | $11(1+7\sqrt2/10)/192$ | $5-\sqrt{10}/2$ | $r$ |
| $r+3$ | $1/32$ | 3 or 6 | 0 or 3 respectively |
| $5+\sqrt{10}/2$ | $11(1-7\sqrt2/10)/192$ | $5+\sqrt{10}/2$ | $r$ |

To check completeness use $D=2K$ on the 660 placements of U,L,L. In port order take $v=(0,1,-1,0,0,-1,1,0,0,0,0,0)$ and form $z=5v+\sqrt5\,A_{\rm port}v$ with the chamber adjacency. Its normalization gives $u$. Put $z_k-z_i$ on U at $i$, L at zero and $k$. Apply 30 times the odd angular projector and three times the doublet projector to get $W$. The integer tests keep the two rational columns separately. They give
$$
 (D-11+\sqrt5)(D^2-20D+90)W=0 .
$$
The contractions of $W$ against itself, $DW$ and $(D^2-20D+90)W$, divided by $90^2\cdot24\|z\|^2$, determine the three weights by interpolation. The lower weight including flags agrees with the previous single tag launch.

Use the [active sum](WEAK_ACTIVE.md#measuring-an-energy-while-the-tag-can-change-chambers) with the same gain $g$ on the blank and occupied waits. Relative to the full blank at fixed $x$, the result is $(x-r)I+T$ with
$$
 T=\operatorname{diag}(1/2,-1/4,1/4,5/4)-gL/2
$$
for the star Laplacian $L$. This follows from the signed cut prices and the alternating order of the three spectators. It holds for every outgoing angular column. At $g=1$ the characteristic polynomial of $4T$ is $t(t^3+5t^2-17t-53)$. The only zero mode has column $(3,2,6,-2)/\sqrt{53}$. Its squared overlap with B is $4/53$. Two lower positional modes exist.

For an eigenvalue $\eta$ of $T$, exact balance requires $x-r+\eta=y_i-y_j$ at X. The table gives **all** solutions. Each has $\eta=0$. The [neutral annihilator](WEAK_SUPPLY.md#exactly-which-lines-can-be-supplied) isolates sixteen prices. For each required rational irreducible factor, applying the product of the other factors to pair $(0,1)$ gives a nonzero vector. This rational vector has support on every conjugate root of the omitted factor since its minimal annihilator divides that factor. Thus even a single common word proves positive transition weight. The test isolates all positional roots by sign changes of the integer characteristic polynomial at rational endpoints. Of 3072 comparisons, all remaining detunings exceed .00169127 in magnitude. At half or double contact gain, with the opposite background sign, or with triple H field duty, **no** equality remains. Each change preserves the angular service and the neutral opening.

## A finite comparison

Split $M-1$ increments of $1/5$ neutral exposure between the two waits, with $M=2^{25}$. Keep the uniform return of the timing control. For each fixed $x,i,j$ calculate the four amplitudes
$$
 \frac1M\sum_{n=0}^{M-1}\exp\left[-in\big((x-r-y_i+y_j)I+T\big)/5\right]e_B .
$$
Here $n$ counts increments after insertion. A phase common to all four terms drops out. Sum positional **amplitudes** before squaring at each site. Multiply by the tabulated launch weight divided by 27648 and by $b_{ij}$. The first and last X readings are separate measurements on the same supply. No wait is interpreted as cosmic time.

These waits are a supplied measurement of the active sum. One can implement the positional part without looking up an angular price. Between complete transpositions the common internal exchange commutes with the site operations. The blank contributes its scalar parity price. On the occupied columns, a whole transposition acts as minus a permutation for odd spectators and as the permutation for even spectators. After removing the blank phase, the [controlled parity pulse](WEAK_WEDGE.md#moving-the-measured-output) therefore gives either sign of a phase on the antisymmetric site pair. A phase on one occupied site uses a reversible test of its signed cut and erasure of the test. On a two-site plane the two controls give rotations about perpendicular axes up to a common phase, which the site phases can also supply. Other pairs are reached by conjugating through the hub. Eliminating entries by two-site rotations and applying diagonal phases gives the desired four-site unitary. Its settings use the field prices, measured sign and gain. This construction assumes ideal phase synthesis and the calibrated internal exchange waits. It does not assert that a free gateway implements this unitary.

Every detuning $d$ has $|d|<15$. The nonzero ones have squared timing response at most $(5\pi/(M|d|))^2$. The total probability bound follows by summing over the four orthogonal outputs. It does not apply separately at a site where amplitudes interfere. The [short independent calculation](test_weak_station.py) evolves all charged words, the spectator orders and all X transitions for seven timing choices. It checks each cut and a parity output with and without a copy of the timing choice.

## What the observers recorded

Run `python -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_station`. Seed 79044661258063 gives aggregate simulated counts with $2^{59}$ starts per bank. Each bank starts with the ordered blanks. The balance of the starts outside the reported selections records failure. Neutral zero and unit standards on $2^{42}$ starts each give bins 0 and 20861. All three frequency readers use the [four amplitude windows](WEAK_SURVEY.md#exposure-and-reference) with $2^{18}$ addresses and step $1/2$. All relevant internal prices fit in one period. Pick the maximum count bin and its six neighbours each way. Bracket by twenty bins each way, including the guard for leakage. The receiver survey on 1,080,663,186 successes selects 71320. Freeze this receiver window before separate X surveys. X selects 71320 before and 28829 after, giving 3.4171–3.4206 and 1.3806–1.3833. Subtracting the unrounded intervals gives the quoted work.

Freeze all three windows before a joint bank. On the lower receiver window, 129 trials miss only the final X window, 145 miss only the original X window and 33 miss both. The triple coincidences are as follows.

| Cut with the extra negative | A | B | H | Z |
|---|---:|---:|---:|---:|
| Count | 131482180 | 58429083 | 525926706 | 58421955 |
| Exact balance prediction | $9/53$ | $4/53$ | $36/53$ | $4/53$ |

The location frequencies alone also admit an incoherent mixture. On separate banks without any frequency cut, read the parity of the B–Z exchange. The positive outcome tests the **difference** of their amplitudes on this odd background. The zero mode gives $8/53$. Copying location first halves that to $4/53$ while preserving every cut probability. The measured fractions are 163114288/1080615362 and 81562652/1080665600. The finite timing calculation also retains the small contributions from the other modes.

| Timing success on the angular selection | Count |
|---|---:|
| Ordinary | 1080709510 |
| Half or double contact gain | 3 or 4 |
| Even preparation | 4 |
| Three exposures at H | 135 |
| Timing choice copied | 90041 |
| Only 32 timing choices | 398719111418 |

Use radius $\sqrt{\log(8192N/.01)/(2n)}+10^{-7}$ for a selected frequency window on $n$ accepted trials with $N=2^{18}$, subtracting $13(2/14)^8$ for leakage. Use $N=1$ for each conditional cut or parity fraction. The union bound including the two [single standards](weak_survey.py) gives at least 99% joint counting coverage on the ideal settings. The radii for the four locations are below .000094 and those for parity below .000080. The small control counts illustrate finite leakage. The exact exclusions follow from the rational comparison.

The lower bill agrees with the [independently timed insertion](WEAK_REFERENCE.md#a-scale-against-that-reference). It measures a stationary excitation with a specific contact setting, an excited reference and a compensating donor. A common energy per load still cancels. Neither the sign of the background nor a sharp neutral bill identifies an electron rest mass.
