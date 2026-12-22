# A native guard and a measured wave recurrence

**Scope**: The echoed calendar on the inherited electrical route. Native pulses restore the binary dimer inventories at the end of the inter-dimer layer. Separate observations verify a finite recurrence of orientation records. The result uses a shutter and a phase-control calendar.

## Native link and amount read

On a link between dimers, write $C=65/2$ for the unlike cost, $J=1/2$ for exchange, and $V=32$ for the degree-five double's private reference energy. The degree-six rail has no private offset. Order the unequal words with the degree-five rail initially empty first. Removing the common phase, the actual half-dwell rotation is

$$
W=\begin{pmatrix}a&b\\b&\bar a\end{pmatrix},\qquad a\bar a-b^2=1.
$$

A shuttered native wait applies $D=\operatorname{diag}(1,-r)$ on these two words, with $r=a/\bar a$ determined by the two conditional return phases. The matched angle follows from this local comparison and the independently addressed degree-five phase. Matrix multiplication gives $WDWD=rI$. On all four binary words, the complete link sequence at active duration $t$ is diagonal with phase

$$
\exp[-iCt\,{\bf 1}_{\rm unlike}]\,g^{\,\#\mathrm{doubles}},
\qquad g=r e^{-i Vt/2}.
$$

The unused endpoint rails carry phase $g^2$ per double at degree five and one at degree six. Two half-layers separated and followed by whole-dimer native swaps make the endpoint contributions constant on the amount-two stock. Both swaps are exact on the equal-degree dimers. The unlike phase survives because complementing both neighbors leaves their comparison unchanged. This implements the inter-dimer diagonal action on every permitted starting word, with actual swaps permitted during each active dwell. [Protocol](PROTOCOL.md) · [Native column and full-word check](verify.py) · [Lean algebra](../../../../../../Lean/SourceLaw/IntervalEchoHeadCharge.lean) · [Passive obstruction](../../row_30_collective/electric_guide/PASSIVE_NETWORK.md)

The checker uses the full 99-state native columns, the actual guide addresses and complete binary matrices on two, three and four dimers. With the ordinary link dwell, all eight or sixteen prepared orientations on three or four dimers retain every amount-two record by the exact formula. Halving only the private phase term during the shuttered waits gives maximum amount-change probabilities of $1.8205\times10^{-6}$ and $2.7308\times10^{-6}$, respectively. The same check covers half and double link duty. At full duty the elapsed cycle, including all phase waits and swaps, is 6.80088439 local exchange-clock units. [Complete amount records](receipt.json)

## Two observers and one recurrence

Let $Z_i$ and $Y_i$ be the two orientation quadratures of a balanced dimer and $X_i$ its exchange parity. The sender and receiver compare the products of $X$ on preceding dimers with the last dimer's orientation read. Both signs at both appointments enter the complete joint bank. Separate two-sign calibrations on one dimer and one inter-dimer link give the two rotation angles $a$ and $b$. Distances use positions on the inherited dimer route. Write $z_i(s)$ for the correlated product at receiver $i$ after $s$ periods in the alternating orientation convention.

The two native matchings act as rotations on these strings. In the interior their matrix $R$ satisfies $R+R^{-1}=2\cos a\cos b\,I+\sin a\sin b(S+S^{-1})$. Finite left and right route ends are outside the compared receiver stencil. Therefore

$$
z_i(s+1)+z_i(s-1)=2\cos a\cos b\,z_i(s)+
\sin a\sin b\,[z_{i-1}(s)+z_{i+1}(s)] .
$$

The native matrices on up to four dimers reproduce the string update and the four sequential sign outcomes. The 23- and 45-dimer records satisfy this recurrence to within $10^{-10}$ in calculated probability units using the independent angles $a=b=0.125$. The displaced sign contrast reaches 0.13688. Half link duty still gives 0.07195 displaced contrast and misses the native recurrence by 0.01143. It satisfies the recurrence with its own measured $b=0.0625$. The angles come from the isolation benches. [Wave protocol](WAVE_PROTOCOL.md) · [Joint probabilities](wave_receipt.json) · [Readout and native reduction](recurrence.py)

For an interior oscillatory mode with ordinary spatial phase $k$ and period $T$, the recurrence gives $\sin^2(\omega T/2)=\sin^2((a-b)/2)+v\sin^2(k/2)$, where $v=\sin a\sin b$. On the principal frequency branch this has the ordinary low-wave-number form $m^2+c^2k^2+O(k^4)$ for $\omega^2$. Here $m=|a-b|/T$ is the rest phase-gap frequency and $c^2=v|a-b|/(T^2\sin|a-b|)$, with the continuous value at equal angles. Put $z_0=\sin^2((a-b)/2)$ and bound $z=z_0+v\sin^2(k/2)$ above by $z_*<1$. The magnitude of the squared-frequency remainder is bounded by

$$
\frac{k^4}{T^2}\left[\frac{v}{12(1-z_0)}+\frac{v^2}{8(1-z_*)^2}\right].
$$

This follows by applying Taylor's theorem to $4(\arcsin \sqrt z)^2$, whose first two derivatives are bounded above by $4/(1-z)$ and $4/(1-z)^2$, and using the cosine remainder. The full duty gives zero rest phase. Half duty gives a rest phase-gap frequency of 0.00918998 in exchange-clock units.

The lowest phase lines on the 23- and 45-dimer full-duty runs have calculated ordinary cycle energies 0.619707 and 0.604591 above their matched cold stock. Including the two full swaps in the time and energy ledger gives an isolated parent gap of 0.942258. The phase lines fail the ten-percent ordinary lightness test. The exact guard supplies a source for the wave measurement and an explicit adverse test for using the same full calendar for the light decay claim. [Native small-chain and full-cycle energy audit](energy_audit.md)

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
pkg=model.candidate_laws.interval_echo.openwave.row_20_electric.guard_echo
.venv/bin/python -B -W error -m "$pkg.verify"
.venv/bin/python -B -W error -m "$pkg.recurrence"
~~~
