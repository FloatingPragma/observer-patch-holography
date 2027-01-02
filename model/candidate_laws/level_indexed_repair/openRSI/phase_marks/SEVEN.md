# Seven distinguishable dates at W

**2a and 2b · OW-03 calibration · whole Level 0 opening 5007.** On a copy of the free release, worker 35, called W, can ask a later question that tells receipt 25 from receipt 31. It can do the same for 26 and 32. Under the physical assumptions below this gives a strict prediction for the duration T of the first six gaps, from 25 to 31.

$$
 \boxed{ET/\hbar>36\pi/7.}
$$

Here E is the mean excitation of the whole autonomous predictor. **For seven pairwise orthogonal dates alone, $36\pi/7$ is the sharp minimum.** Unequal gaps cost more than $36\pi/7+0.001$. The eighth date rules out equality even if the first six gaps are equal. No bound on the duration from 31 to 32 is needed.

[Signed releases and questions](../../openwave/anchor_test/full_opening/release/early/README.md) · [Early comparison](SIX_GAPS.md) · [Integer replay](seven.py)

For a finite predictor the same strict bound holds for the [energy of the questions](RESET_COST.md). A [third visit](SPLIT.md) gives a stronger constraint if the early clock attains its minimum.

## The extra information at W

Use the equal-donor [5007 preparation](../../openwave/anchor_test/full_opening/release/early/README.md#one-question-at-w). After initial clearance give one unit to 25 and then one to the bidder, clearing after each. Release n units each at 0 and 1 together, with n equal to 96 or 102. Fix the bid, n and priority. Mark positions just after W receipts 25 through 36 on the free release. Each of these receipts forms its own intake. On a fresh copy wait d more free receipts at W and add three units there. Count new receipts from the intervention. A company bit is one if that new receipt shares an intake, zero otherwise. An issue closes the intake.

* The [early test](SIX_GAPS.md#which-comparison-distinguishes-the-positions) uses the **second** new company bit. Every pair of positions in 25 through 36 whose difference is not six has some common delay $0\le d\le5$ giving different answers. This includes 25 and 32.
* The [later test](../../openwave/anchor_test/full_opening/release/early/README.md#does-w-actually-return-to-the-first-position) uses $d=0$. For positions i and $i+6$, $25\le i\le30$, ask about new receipt $n-i-13$ on both copies, or $n-i-9$ on bids 7 and 20. For example with 96 per donor use 58 for 25 versus 31 and 57 for 26 versus 32, or respectively 62 and 61 on those two bids. All are inside the common ten-bit report at receipts $n-43$ through $n-34$. Each comparison finishes at a closing issue with no need to infer clearance.

The [replay](seven.py) checks the openings, unchanged W prefixes and closing issues on 48 free releases and 864 single interventions. The early question separates 2,880 pairs and the later one the remaining 288. The 66 pairs per preparation include every pair among 25 through 32.

**Physical premises.** Require reproducible marked dates on one undisturbed autonomous evolution per preparation. Include all the clocks, controls, records and environment used to predict the answers. Each selected question has to be a common measurement on either candidate input at the starting position. The question may depend on the pair, but the instrument receives no extra information about which member was selected. Use fresh independent apparatus prepared alike and require the answers to be certain. Pay for the free evolution up to the specified dates. The later commands are probes on separate copies. They may consume the predictive memory. If an outside countdown to exhaustion is available, it belongs in that memory.

The effect for a distinguishing answer acts as identity on one input support and zero on the other, so these supports are orthogonal. The archived deterministic programs supply the questions and answers. The test of a closed quantum predictor, physical durations at W and absolute excitation remain open.

## Seven arbitrary dates

Let $H\ge E_0 I$ be one time-independent generator. Write $E=\langle H-E_0 I\rangle<\infty$ and measure each gap in units $\hbar/E$. Orthogonality implies $E>0$. In the initial spectral probability law put $X=(H-E_0 I)/E$. Then $X\ge0$, $\langle X\rangle=1$. Pairwise orthogonality of the seven samples gives
$$
 F(t)=\langle e^{itX}\rangle=0
$$
at every sum of consecutive gaps, including the sum of all six. This follows by undoing the common earlier evolution. A mixed preparation can be purified with an idle reference. The six dimensionless gaps sum to $ET/\hbar$.

Use three earlier bounds. A run of k equal gaps l gives $l\ge k\pi/(k+1)$ by the [equal-spacing theorem](PERIOD.md#a-finite-word-fixes-three-minima). Two different gaps anywhere sum to more than $16/3$ by the [two-zero bound](QUARTERS.md#two-distinct-zeros). Two adjacent different gaps sum to more than $2\pi$ by the [three-zero certificate](SIX_GAPS.md#three-zeros-from-an-unequal-split).

Let j count the occurrences of the shortest gap l. Write $B=36\pi/7+0.001$.

* For $j\le3$ take one adjacent pair consisting of a shortest and a larger gap. The other four sum to at least $2(l+h)$ where h is the smallest larger length in the original list. The total exceeds $2\pi+32/3>B$.
* For $j=4$ two minima are consecutive, giving $l\ge2\pi/3$. If the two larger gaps can each be paired with an adjacent minimum using disjoint pairs, the total exceeds $4\pi+4\pi/3>B$. Otherwise the two larger gaps are consecutive at one end. Indeed two consecutive interior gaps have a minimum at each outer edge. Two separated larger gaps have distinct neighbouring minima unless the unique minimum available to each lies between them, impossible on six positions. With both larger gaps at one end the run of four gives $l\ge4\pi/5$. Pair one larger gap with its adjacent minimum and the other with another minimum. The total exceeds $2\pi+16/3+8\pi/5>B$.
* For $j=5$ the six-zero proof below gives a total greater than B.
* For $j=6$ all six equal gaps give zeros at the first six multiples of l. The equal-spacing theorem gives $l\ge6\pi/7$. Equality requires the seven excitation energies $2\pi\hbar k/(7\Delta)$ with weight $1/7$ each, $0\le k\le6$, where $\Delta=T/6$. Indeed the interpolation bound forces those nodes with no extra turns, and the six nonconstant Fourier coefficients of their weights vanish. Conversely the equal-amplitude superposition advances by one orthogonal Fourier vector per step. This proves sharpness for seven distinguishable dates.

## One longer gap

For $j=5$ let h be the longer gap, $r=(h-l)/(h+l)$ and $x=X(l+h)/2$. At least three minima are consecutive, so $l\ge3\pi/4$. The total is $(6-4r)\langle x\rangle$.

* For $r\le0.22$ the [three-zero certificate](SIX_GAPS.md#three-zeros-from-an-unequal-split) gives $\langle x\rangle>3.156$. The total exceeds $5.12(3.156)=16.15872>B$, using $\pi<355/113$.
* For $r\ge0.30015$ the total is at least $(6-4r)(3\pi/4)/(1-r)$. This is increasing and already exceeds B at $r=0.30015$.
* For $0.22\le r\le0.30015$ the certificate below gives $\langle x\rangle>3.37$, enough since $(6-4(0.30015))3.37>B$.

Put $y=rx$. Use the following six rows for
$$
 D=x+\frac1{100}\sum\big[c\sin(ax+by)+d\cos(ax+by)\big].
$$

| a | b | c | d | Gap sum |
|---:|---:|---:|---:|---|
| 1 | −1 | 288 | 101 | $l$ |
| 1 | 1 | −8 | 97 | $h$ |
| 2 | 0 | 26 | 32 | $l+h$ |
| 2 | −2 | 54 | 28 | $2l$ |
| 3 | −3 | 30 | 46 | $3l$ |
| 3 | −1 | −11 | 36 | $2l+h$ |

Each angle is X times an available consecutive sum for every position of h. Thus $\langle D\rangle=\langle x\rangle$. The absolute coefficient sum after division by 100 is below eight, so $D>3.37$ for $x\ge12$.

On $0\le x\le12$ first cover $0.22x\le y\le0.30x$. The [integer checker](seven.py) takes $x=i/20$, $y=j/1000$ for $0\le i\le240$ and $11i\le j\le15i$. As in the [three-zero grid](SIX_GAPS.md#exact-certificate-for-the-three-sectors), joining the lower available vertices in consecutive columns gives triangles of widths at most 0.05 and 0.016. The absolute second derivatives xx, xy and yy are bounded by 22, 17 and 16 by summing the absolute coefficients times $a^2,|ab|,b^2$ respectively. In the barycentric average of the vertex Taylor expansions about a point in the triangle the linear terms cancel. Coordinate variances are at most one quarter of the squared widths. Cauchy–Schwarz bounds the mixed term. Thus interpolation costs at most
$$
 (22(0.05)^2+34(0.05)(0.016)+16(0.016)^2)/8<0.011.
$$

All grid angles are multiples of 0.001 between 0 and 36. Starting at one multiply by the unit complex number $(3999999+4000\mathrm{i})/4000001$ at each step, rounding down each component to a multiple of $10^{-11}$. Its angle is $2\arctan(1/2000)$, differing from 0.001 by at most $2/(3\cdot2000^3)$ by integrating the derivative of arctangent. Since rotations preserve distance, errors add to at most $36000(2/(3\cdot2000^3)+2\cdot10^{-11})<10^{-5}$. The minimum on the rounded grid is 3.4 at the origin.

Finally $|\partial_y D|<10$ by the coefficient sum weighted by $|b|$. Extending to $0.30015x$ costs at most $10(12)(0.00015)$. Thus
$$
 D\ge3.4-8\cdot10^{-5}-0.011-10(12)(0.00015)>3.37 .
$$

## Why receipt 32 excludes equality

Suppose W achieved equality on 25 through 31. In the purification the entire autonomous orbit lies in the span of just seven vectors, the seven spectral projections of its initial vector. Degeneracy of the levels changes nothing. The seven orthogonal samples already span it. Position 32 is orthogonal to positions 25 and 27 through 31 by the early question, and to 26 by the later question. A unit vector orthogonal to that whole span is impossible. This proves the strict inequality for the specified T. In fact the same argument works for each six-gap window within 25 through 36 using any eighth position in the list.

**How close can a predictor come?** The extra distinction alone supplies no fixed positive excess for the first window when the next gap can be arbitrarily long. Take a product of two Fourier clocks, each initially in its equal-amplitude superposition. The first has seven levels with spacing $2\pi\hbar/(7\Delta)$. The second has three levels with spacing $2\pi\hbar/(21K\Delta)$ for a positive integer K. Both start their spectrum at zero. Use the sum of the two generators. Assign elapsed dates
$$
 t_{25+j}=\Delta\big(7K\lfloor j/7\rfloor+(j\bmod7)\big),\qquad 0\le j<18.
$$

Different residues give orthogonal first factors. At equal residues different blocks give orthogonal second factors. Hence all 18 marked vectors are orthogonal and a fixed measurement for each question can return its recorded answer at each applicable date on one bid. On 25 through 31,
$$
 ET/\hbar=36\pi/7+4\pi/(7K).
$$

This shows the infimum for the sampled answer constraints. The construction supplies the dates and measurement tables. It does not account for the generation of W's receipts, the full apparatus or the intervening histories. An independent upper bound on the gap from 31 to 32 would test this construction.

For the conditional rest-energy comparison $E=mc^2$ the proposed rest-frame de Broglie frequency would obey $mc^2 T/(2\pi\hbar)>18/7$. This uses the entire predictor's excitation. A rest energy for just one component would need independent accounting. No elapsed time or mass is inferred from receipt counts alone.

Run **python3 -IBS seven.py** here. The standard-library replay checks both archives, all three earlier sectors and the two-zero bound, the six-row certificate and the arithmetic for the gap cases and two clocks.
