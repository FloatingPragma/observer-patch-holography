# Can an alternating exchange imitate the measured charged energy?

**Four finite launches recover a signed even-seat energy of 0.03957 to 0.04390 above the fitted centre.** The independently counted electric work predicts $1/24$. A fifth collision changes the delivered packet and passes the predicted clock reading. Separate local checks on all 66 seats and 65 bonds leave **less than 0.000109** neutral exchange units of unexplained diagonal energy at any seat relative to the parked calibration.

The comparison resolves the sign of the alternating energy, a common reference shift and two different bond strengths. It gives no absolute energy per charged stock. The same lower is present in both clock alternatives.

[Detector and inverse](response_balance.py) · [Independent checks](test_response_balance.py) · [Collision and reference clock](PULSE_RECOIL.md) · [Electric measurements](NATIVE_ARM.md)

## What do the receivers measure?

Use Level 4 of `20261203-electric-seams-v1`, seed 2026120113. Observations manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`, journal SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. The archive establishes the contacts of the strict 2661–2663 service. On replicas use its two partners in the [same 72-record collision](PULSE_RECOIL.md), with observer 2661 counting continuing records and equal counts at the participating receivers. Store the upper at 2682, retain every upper outcome and compensate the transfer phases. The apertures, coherent control, release and counts are supplied. The post-flight tests leave the collision unchanged.

Use four unit-contact launches in order of incident $r=1/18,1/4,1/2,1$. Hold back the $r=1/2$ launch with half strength on the occupied contact. On separate copies of each delivered lower, measure three probabilities.

* $e$ is the probability of an even seat, numbering from zero.
* $p_0$ is the probability of an odd dressed exchange on the matching starting at even seats. Only the occupied pair can give this outcome.
* $p_1$ is the same probability on the other matching. The two unmatched ends contribute zero and remain in the denominator.

On a further bank measure the signed imaginary returns at delays one to six for the [parked comparison](PULSE_RECOIL.md#which-records-enter-the-inverse). The branch with the charged stock held at seat zero has exchange disabled. Subtract one neutral unit in processing. Recover the first moment $u=\langle G\rangle$ of the resulting generator. This experiment uses neither the second moment nor the pulse's Fourier histogram.

## Which terms can be separated?

Let $Z$ be the alternating sign, positive at zero. Write $P_0,P_1$ for the odd exchange projectors on the two matchings. On a paired bond the odd projector is half the identity minus half the dressed swap. In particular $P_1$ annihilates both unmatched ends. Test the family
$$
G=cI+MZ+J(P_0+P_1-I)+D(P_0-P_1).
$$
The strengths on even and odd bonds are $J+D$ and $J-D$. For any input including a mixture the row $a=(1,2e-1,p_0+p_1-1,p_0-p_1)$ gives $u=a(c,M,J,D)^T$. The first four measured rows form an invertible matrix. Only after solving compare with the observed squared fields 238 on even seats and 235 on odd ones. Their half difference in the electric meter is $(238-235)/72$.

| Fitted quantity | Estimate | Simultaneous radius, rounded up |
| --- | ---: | ---: |
| Centre $c$ | −0.041688 | 0.000606 |
| Signed energy $M$ | 0.041734 | 0.002160 |
| Mean strength $J$ | 1.000006 | 0.000360 |
| Alternating strength $D$ | 0.000042 | 0.002068 |

The fifth packet's three probabilities predict 0.202772. Its independent clock gives 0.202773, with a combined discrepancy allowance below 0.000092. Changing the post-flight clock controls distinguishes competing explanations.

| Intervention on all five copies | Recovered change or decisive comparison |
| --- | --- |
| Reverse the electric diagonal, keeping the reference | $M=-0.041711$ |
| Shift just the active branch by $1/32$ | $c=-0.010421$ |
| Reduce all exchange strengths to $31/32$ | $J=0.968737$ |
| Strengthen even bonds by $1/16$, weaken odd bonds equally, then reverse | $D=0.062465$ and $-0.062514$ |
| Add $1/16$ only at seat 32, owner 5017 | Fifth discrepancy 0.003904, over forty times its allowance |

The slower exchange keeps the same contacts, alphabet and reflection symmetry. The other interventions are detector controls. We chose seat 32 after comparing the five launch profiles. The same local defect applies throughout the calibration and test.

## Why the local checks matter

Five first moments can miss a real detector bias. Take the five rows of lower probabilities on seats 29 through 34. This matrix has six columns, so there is a nonzero diagonal change invisible to every row. The [calculation](response_balance.py) takes one null vector of the predicted probabilities, scaled to maximum magnitude $1/16$. This adversarial choice uses all five profiles. All five first moments stay equal before sampling, despite the bias. Other delay statistics may distinguish the controls.

On new copies clock each sharp seat separately to obtain $q_i$, then the dressed symmetric sum on each adjacent pair to obtain $s_i$. Allow a distinct strength $j_i$ on **every** bond. In the real nearest-neighbour exchange family the off-diagonal entry is $-j_i/2$. Consequently
$$
 j_i=q_i+q_{i+1}-2s_i,\qquad
 R_i=q_i+1-\tfrac12(j_{i-1}+j_i)-(C_i-C_0)/36 ,
$$
where the exterior strengths vanish and $C_i$ is the sharp squared field total. The local inversion uses no period-two restriction. It resolves both the single-site and six-site changes to within 0.000097. In the ordinary experiment $\max_i|\widehat R_i|<0.000012$. The inferred gains all differ from unity by less than 0.000019 before adding the 0.000078 gain radius. Complex link phases, longer-range terms and changes during the measurement need their own comparisons. A phase proportional to conserved load cancels throughout.

## Count uncertainties

All counts are simulated binomial draws, seed 26615019, $2^{42}$ trials per mean. The three probability banks per packet are shared across controls. The 8 clocks each have 6 delays on 5 packets, 66 seats and 65 pairs. For all 6,543 means take $\epsilon=1/380000$, including a numerical allowance of $10^{-10}$. Hoeffding on the range $[-1,1]$ and a union bound give total failure probability below 0.0074. For a probability use half this radius. The six [clock weights](pulse_recoil.py) and the $10^{-8}$ series bound on $\|G\|\le1.09$ give $E=\epsilon\sum_k|w_k|+10^{-8}$ for one first moment. Each local gain and residual costs at most $4E$ and $5E$ respectively before display rounding.

For measured rows $A$ and moments $b$, put $v=A^{-1}b$ and let $n_i$ be the absolute row sums of $A^{-1}$. Each nonconstant row entry has error at most $\epsilon$. If $x$ is the true coefficient vector, $\|Ax-b\|_\infty\le E+\epsilon\sum_{i>0}|x_i|$. Substituting $x=v+A^{-1}(Ax-b)$ bounds this by
$$
 T=\frac{E+\epsilon\sum_{i>0}|v_i|}{1-\epsilon\sum_{i>0}n_i}.
$$
Require a positive denominator and invertible $A$. Use $n_iT$ for each coefficient and $(1+\|a_5A^{-1}\|_1)T$ for the fifth comparison. This last bound includes the measured fifth row and its clock. The fit and acceptance decisions use rational arithmetic on counts. The bounds assume the calibrated detector, stable gains for all copies and the stated family. They exclude physical preparation error.

~~~sh
python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.response_balance
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_response_balance.py
~~~
