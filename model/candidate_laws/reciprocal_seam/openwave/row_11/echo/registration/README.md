# Can two observers recognize the same charged label?

**Yes on this instrument.** The observers can recover which cycle labels survive delivery even when the two detectors have different reference charges and every output cable is unmarked. They start with one localized negative charge per trial. They need no assigned mass, prepared flavour, or selection on a successful port.

The [signed transfer](../landmarks/README.md) on [Level 202 footprint 79044096602096](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044096602096) fixes the order of the positions. On this orientation, receivers at offsets 1365534112, 1365534656 and 1365534032 compare their records with 1365534480, 1365534560 and 1365534160. The two groups agree on the correspondence of the three positions through the [delivered electric and material words](../tours.json). All readings below use fresh preparations on those contacts. The archive supplies no coherent detector counts.

[Calculation](register.py) · [Predictions and seeded counts](readings.json) · [Pilot determinant and whole turns](Registration.lean) · [Independent exchange comparison](../HAND.md) · [Free wait](../PASSIVE.md)

## How the calibration works

Bypass the forward and backward cycle calls, leaving each detector's two reference circuits connected. All branches return the carrier to the same position. Count every output. At each station order its three cables by **brightest, dimmest, intermediate**. In the signed convention of the [two-circuit instrument](../README.md) that order is port 0, 1, 2 for both settings. This uses the signs and ranges of the two phases. Reversing a circuit without recording the change can interchange the rotating labels. A calibration at zero phase leaves two cables tied.

| Calibration circuit | Phase | Port 0 | Port 1 | Port 2 |
|---|---:|---:|---:|---:|
| Colour at launch | $-2/9$ | 0.943621 | 0.000271 | 0.056108 |
| Neutral after delivery | $-1/6$ | 0.955699 | 0.001650 | 0.042651 |

For $\omega=\exp(2\pi i/3)$ the analyser on port $j$ acts as
$$
B_j=\big[I+(e^{i\delta}\omega^{-j}R+e^{-i\delta}\omega^j R^\dagger)/\sqrt2\big]/\sqrt6 .
$$
Replacing $R$ by the identity gives the calibration. With the cycle connected, a tag $k$ has $R$ eigenvalue $\omega^k$. Port $j$ reads the pilot probability at $j-k$ modulo three. The probabilities for all tags are cyclic shifts of one row. For pilot row $(a,b,c)$ summing to one, the determinant of this matrix is
$$
a^3+b^3+c^3-3abc=\big[(a-b)^2+(b-c)^2+(c-a)^2\big]/2.
$$
A nonuniform row gives an inverse. Distinct entries are needed to register unknown cables by brightness alone.

## Which observable is recovered?

Randomize the launch uniformly among the three sharp words on independent copies. Average over that choice. The resulting input is $I/3$ on the three-word space. Each first port then leaves a mixture diagonal in the cycle basis because its operator is a function of $R$. Let $P,Q$ be the two calibrated response matrices, rows indexed by tag. For an intervening channel with operators $K_m$, define

$$
D_{kl}=\frac13\sum_m |\langle l|K_m|k\rangle|^2,
\qquad J=P^T D Q .
$$

The second equality follows by conditioning on each first output. Observers measure $J$, the table of pairs of ports. They infer $3D$, the conditional transition probabilities of the tags. This requires the same channel for all first outputs, faithful bypass calibration, constant wiring per station, coherent recombination and closure on the measured words. Additional losses require their own outcomes. The protocol does not assign a tag with certainty on an individual noisy shot or establish coherence between different tags.

| Operation after the first reading | Fraction of matching registered ports | Inferred tag transition |
|---|---:|---|
| Deliver | 0.904211 | Each label survives |
| Deliver and interchange the last two positions | 0.333333 | 0 stays, 1 and 2 exchange |
| Deliver and copy the occupied position | 0.333333 | Every output tag has weight 1/3 for every input |

The last two controls have identical agreement rates. The full joint record separates them. Each station by itself has three equally likely ports in all three experiments. The calculation propagates the complete matrices on all launch words and recovers the table for all 36 independent cable permutations. The swap is the first three signed comparisons in the receiver cycle. Copying uses three position projectors with the result unread. A supplied asymmetric phase ramp sends $k$ to $k+1$ and tests the direction of the inversion.

### Resolution

The seeded illustration uses 524,288 independent trials for each pilot and each of the three joint tables with one pair of fixed cable permutations. The recovered fraction of surviving labels for ordinary delivery is 0.999568 with a simultaneous lower limit of **0.98995** for this simulated sample. The two controls give approximately one third. The model prediction is exactly one for ordinary delivery. This confidence calculation concerns simulated sampling error, with no uncertainty assigned to the assumed coherent controls.

For an indicator matrix $A$ of the same or reflected label, score each joint reading with the corresponding entry of $\widehat P^{-1} A\widehat Q^{-T}$. Its expected value with exact calibration is $\sum A_{kl}D_{kl}$. Use $r=\sqrt{\log(24/0.01)/(2N)}$ for six pilot proportions and the six scores divided by their ranges. Hoeffding's bound and the union bound give 99% simultaneous coverage, conditioning on the independent pilots for the scores. Both observed pilot gaps exceed $2r$ at both detectors. For three bins, total variation distance equals the largest absolute coordinate difference. Each estimated product row thus differs by at most $2r$ in total variation. Including joint sampling error gives a radius of $3r$ times the score range. Only the final intervals are intersected with $[0,1]$.

## Can whole turns hide the difference?

The [zero-transfer proof](../PASSIVE.md) forces all three matched phase readings to coincide at every free field record **if** the three cycle tags persist. Suppose each of their energies is a common constant plus a common nonzero multiple of the exact port probability and the phase per record has one common nonzero conversion from energy. Both gaps relative to tag 2 must then give integer multiples of a full turn. The ratio of those gaps must be rational.

Put $s=\sqrt2\cos(-2/9)$ and $t=\sqrt6\sin(-2/9)$. Six times the three probabilities at port zero are
$$q_0=(1+s)^2,\qquad q_1=(1-s/2-t/2)^2,\qquad q_2=(1-s/2+t/2)^2.$$
If $n(q_1-q_2)=m(q_0-q_2)$ with nonzero integer $m$, then
$$
(2n-m)^2(s-2)^2(6-3s^2)-9m^2(s^2+2s-1)^2=0 .
$$
The polynomial evaluated at 2 is $-441m^2$. It is nonzero. But $s$ is transcendental. If $s$ were algebraic, $z=\exp(-2i/9)$ would be algebraic from $z^2-\sqrt2 s z+1=0$, contrary to [Lindemann's theorem](https://encyclopediaofmath.org/wiki/Lindemann_theorem). [Lean](Registration.lean) checks the integer relation and polynomial contradiction conditional on this transcendence. The distinctness of the three readings follows from the [rational bounds](../readings.json). The proof excludes an exact identification of those port probabilities as three energies on this passive clock, even allowing a common offset and an unknown number of turns. It does not exclude rational approximations from finite counts, other clocks or other carriers.

## Reproduce

Release `20261203-electric-seams-v1`, Level 202, radius 7,904. The native manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [catalogue check](../landmarks/README.md#reproduce) and [native replay](../README.md#reproduce-from-the-rer-root) establish the two input receipts.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_11/echo/registration
python3 -B "$d/register.py" --verify
proof="$PWD/$d/Registration.lean"
(cd Lean && lake env lean -DwarningAsError=true "$proof")
~~~
