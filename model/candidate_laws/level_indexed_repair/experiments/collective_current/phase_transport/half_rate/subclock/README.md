# A second clock contact resolves four orbit preparations

On the [same freely released eight-contact orbit](../README.md), observer **65180** receives payments from three neighbours. The original clock payer is 65157. A second off-orbit payer, **65171**, sends one payment between successive clock payments. These appear in **different groups**, separated by 65180's own issue. In each group 65180 also checks for a payment from the same orbit neighbour, 65183. This supplies a new phase bit before its second original tick.

| Early preparation | Bit on first 65157 receipt | Bit on following 65171 receipt | Next two bits |
| --- | ---: | ---: | --- |
| Neither release | 1 | 0 | 10 |
| Both releases | 0 | 1 | 01 |
| First phase | 0 | 0 | 11 |
| Opposite phase | 1 | 1 | 00 |

The measurement uses a later issue to certify the end of each receipt group. The two-bit prefixes distinguish all four enrolled preparations. With equal priors a reader using only the original first **phase bit** succeeds on at most half; 65180's full earlier journal was not restricted in that way. The blank also has a rhythm on this finer record. Taking the opposite-phase bit minus the first-phase bit removes any common additive background and gives the signed contrast $(+1,+1,-1,-1)$ at the four successive marks.

The native rerun kept the original preparation, opening stock and free service and archived all three payers. Both off-orbit payers' books agree byte for byte with the blank through their enrolled payments to the receiver. Every directional contact and its ordered payloads match at the two ends. The four mark/bit forecasts passed on all **32 exposures**, including the two opposite intake priorities and service enumeration orders on bounded Level 202 and complete Level 5 at the original rotation. Of the 160 enrolled bits, 96 are from Level 202 and 64 are from Level 5. On Level 202 the initial run of matching receipt groups lasts 31–36 marks; on Level 5 it lasts 17–22. These counts do not assume observer-independent time. [Original preparation](PLAN.md) · [New bilateral books](books.json.gz)

### Which frequencies do the intervening marks distinguish?

The new contact establishes an **intervening event**. If the original marks have physical period $T$ and the new payer has the same period, a fixed delay $\delta=\alpha T$ anywhere within $0<\alpha<1$ is consistent with the order of those two clock series. Their interleaving alone supplies neither equal half-intervals nor a continuous phase between receipts. The experiments compare the same ordinal events on matched preparations.

Even *granting* $\alpha=1/2$, two distinct real tones give the entire four-mark contrast indefinitely in an ideal continuation. At the half ticks, both
$$
\cos(\pi t/T)+\sin(\pi t/T),\qquad
\cos(3\pi t/T)-\sin(3\pi t/T)
$$
read $(1,1,-1,-1)$. Both tones have peak magnitude $\sqrt2$. The experiment verifies the finite sequence above. Neither source phase provides an independently calibrated signed quadrature or a peak amplitude.

**A clock calibration alone could sometimes choose between these tones.** For a zero-centred real harmonic of frequency $m\pi/T$ with value one at the primary mark and the same positive value at the next secondary mark, both readings are compatible exactly when $\cos(m\pi\alpha/2)\ne0$. The least possible peak is $1/|\cos(m\pi\alpha/2)|$. Write the tone as $\cos(m\pi t/T)+b\sin(m\pi t/T)$ and solve for $b$. When the two phases coincide, peak one suffices. At $\alpha=1/3$, a third harmonic must have the *opposite* sign on the second mark; the fundamental can reproduce the observed sign. This sign test also works for a zero-threshold instrument without amplitude readings. With finite timing uncertainty and no amplitude bound, frequencies very near a sign reversal can fit by increasing the unobserved quadrature.

For equal-sign endpoints of verified magnitude at least $a>0$ and an independently calibrated peak bound $M$, the midpoint identity gives $a\le M|\cos(m\pi\alpha/2)|$. For example, at $M=2a$, a certified delay strictly between $2T/9$ and $4T/9$ excludes $m=3$ while allowing $m=1$. Alternatively, take **one further sign reading** between the two equal-sign marks. If their separation exceeds $T/3$ while *both* subintervals are shorter than $T/3$, the fundamental retains the endpoints' sign and the third harmonic has its opposite. To see this, for subintervals $b,\delta-b$ the interpolated value is
$$
x(b)=\frac{x(0)\sin(\omega(\delta-b))+x(\delta)\sin(\omega b)}{\sin(\omega\delta)}.
$$
The numerator has the endpoints' sign for both proposed frequencies. The denominator switches sign for $3\pi/T$. The comparison assumes one pure mode measured with the same zero and positive gain between marks. A detector offset, other harmonics, or an uncalibrated fraction permits other answers. This gives a discriminating test for the frequency alias in the [three-station comparison](../spatial/PLAN.md); it does not yet supply that physical calibration or a wavelength.

Run `python3 -IBS read.py` for the receipt comparison, four-way discrimination and exact half-tick counterexample. Run `python3 -IB acquire.py` with native dependencies to reproduce the three neighbours' full books against the archive.

Counting issues as well as receipts gives [four paid marks per cycle of the primary clock](work_ticks/README.md). Those marks date an independently priced work comparison.
