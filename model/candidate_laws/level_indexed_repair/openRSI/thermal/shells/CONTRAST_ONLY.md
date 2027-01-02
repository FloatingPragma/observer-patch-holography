# Predict one unread-clock contrast from eight others

**2a and 2b · [PC-015017](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/) · OW-26/27 · conditional theorem.** On the [three matched preparations](FRINGE.md#register-the-same-trials), leave the clock unread. Keep the balanced clock input and the ordinary interference scan with **no path-selective clock gate**. With three additional scans using one more hold length one can replace the five two-quadrature measurements by eight normalized squared contrasts. For some data they predict a unique ninth contrast. For others the ambiguity is real. The [reader](contrast_only.py) gives a sharp finite test for either outcome, including interval readings.

The records establish the grant comparisons. This protocol assumes a functioning interferometer, repeatable independent copies, matched external overlap, a nonzero reference, and clock and timing calibration as in [the fringe proposal](FRINGE.md). No such visibilities have been measured on the signed books. Use the [reference and loss controls](../../clock/VISIBILITY.md#records-and-test) separately. A normalized contrast here compares two scans and may require many copies.

[Six scans with rational weights](SIX_SCANS.md) use a different set of grants. The [two-transition controls](DETUNING.md) bound a specified field shift.

## Four holds at 40

Use a, b, c in decreasing order of the stationary duration ratio $x_i$ at 19 relative to 40. Freeze $s=(x_b-x_c)/(x_a-x_c)$ before the scans. The root clock gives about 0.4923466 and the linear comparison gives $24/49$. Require $0\lt s\lt 1$, $s\ne1/2$. Set $S=sT$ and $H=T/2$ on 40's clock. For the linear comparison, holds of 98, 49 and 48 equal windows would suffice. The [receipts](DETUNING.md#where-19-and-40-can-trigger-the-pulses) can signal these endpoints in every trial, given the calibration of those windows. Keep H and S experimentally distinct. For the root prediction the difference is only about 0.00765 of T.

| Hold | Measure at | Reserve |
|---|---|---|
| 0 | a, b | |
| H | a, b | |
| S | a, c | |
| T | a, c | b |

The [five original settings](FRINGE.md#a-quantum-prediction-with-one-scan-withheld) are retained. The additions are a and b at H and a at T. Balancing the inputs gives $W=(1+\cos\delta)/2$. Only W is measured. Changing a common input superposition cannot by itself distinguish the relative unitary from its adjoint in the ideal diagonal model since every input gives the same squared modulus under conjugation.

Use the same phase law $\delta_i(t)=d_i+f(t)+\omega x_i t$. Offsets may vary by preparation. A common time-dependent shift f is arbitrary and must be shared exactly at matched holds. Absorb c's offset and slope into f. In turns, with each phase understood modulo one, write

```math
a_t=f_t+\alpha+k t/T,\qquad
b_t=f_t+\beta+sk t/T,\qquad
c_t=f_t,\qquad k=\omega(x_a-x_c)T/(2\pi).
```

We test consistency without an independent upper bound on k. Any additional gap or frequency calibration can further restrict these predictions.

## Exact phase consistency with no phase orientation

Choose a sign for each principal angle $\arccos(2W-1)/(2\pi)$. Simultaneous sign reversal preserves the entire contrast prediction, so only 128 choices are needed. For each choice compute

```math
D=a_0-b_0+b_H-a_H,\qquad E=a_S-c_S+c_T-a_T.
```

**Keep precisely the branches with $E=2D$ modulo one.** On each surviving branch the prediction is

```math
y=b_0-a_0+a_S-c_S+c_T,\qquad W_b(T)=\tfrac12(1+\cos 2\pi y).
```

Empty means the calibration fails. Retain all distinct predicted contrasts. One need never infer a signed phase from the shape of a single fringe.

For necessity $D=-(1-s)k/2$ and $E=-(1-s)k$, and substitution gives the withheld phase y. For sufficiency choose any positive k solving the first congruence. Set $\alpha=a_S-c_S-sk$, $\beta=\alpha+b_0-a_0$, $f_S=c_S$, $f_T=c_T$, $f_0=a_0-\alpha$, $f_H=a_H-\alpha-k/2$. This reproduces every measured phase. Thus the surviving possibilities are exact. Either overall sign is consistent with a positive slope by choosing another winding. A known k would instead require both original congruences with that same k.

With H equal to half the hold, even a clock with different rates must satisfy the ordinary extrapolation if the offsets and slopes are stable. Testing the geometric prediction also requires the registered S. Ordinary extrapolation of the b versus a phase from zero and H gives $b_T=a_T+a_0-b_0+2(b_H-a_H)$. The geometry uses the a versus c change at S. Equality is precisely the cycle test. The geometric information enters through the chosen S. Compare both proposed calibrations on one apparatus by measuring two separate S rows while keeping the other rows fixed. To compare the two hold choices experimentally, keep the common offsets on matched copies. Each proposed rate law has its own k unless independently calibrated.

## Sharp intervals without phase unwrapping

Use simultaneous error bounds on the eight W readings including reference, loss and preparation uncertainties. Intersect with $[0,1]$ and invert using the decreasing principal arccosine. An empty intersection rejects the model. For each sign assignment let $I_j$ be the signed interval in turns in order

```math
(a_0,b_0,b_H,a_H,a_S,c_S,c_T,a_T).
```

The coefficients of $E-2D$ and y are

```math
l=(-2,2,-2,2,1,-1,1,-1),\qquad m=(-1,1,0,0,1,-1,1,0).
```

Set $[L_j,U_j]=l_j I_j$. Enumerate integers N between $\sum L_j$ and $\sum U_j$, inclusive. For each N start with $y=\sum (m_j/l_j)L_j$. Divide $N-\sum L_j$ among capacities $U_j-L_j$. The minimum y comes from filling in increasing order of $m_j/l_j$, and the maximum from the reverse order. Indeed transferring any available increment to a cheaper slot cannot increase cost. The section is convex, so every intermediate value is possible. Map the resulting closed interval through the cosine using endpoints and any included integer or half-integer extrema. Keep the union. This is sharp for rectangular principal-angle bounds and exact shared holds. Outward rational bounds on the angles give a conservative test from measured W. Timing error needs a separate bound on phase changes over the mismatched holds. An arbitrary common f alone supplies no such continuity estimate.

## Three exact controls

The following are **synthetic** principal angles in units of $1/256$ turn. An integer j means a measured normalized squared contrast $(1+\cos(2\pi j/256))/2$.

| Eight principal angles in the stated order | Allowed principal angles at b, T |
|---|---|
| 69, 84, 44, 61, 37, 88, 74, 87 | 38 |
| 64, 84, 44, 61, 37, 88, 74, 97 | 43 or 85 |
| 69, 84, 46, 61, 37, 88, 74, 87 | None |

In the first case the next sign assignment misses the cycle by 12 units. Half-unit errors at all eight settings leave exactly $[36,40]$ for the withheld angle. In the second case flipping only the sign of 64 changes D by half a turn while preserving the test. The two withheld contrasts are complementary. No method using these eight readings under just the stated assumptions can always give a unique answer.

In the third case an extra b phase increasing linearly from zero by four units over T changes its H entry by two. No orientation now fits, even with quarter-unit errors on every reading. In general adding $\epsilon_i t$ turns gives the signed cycle residual

```math
T\big[s\epsilon_a+(1-s)\epsilon_c-\epsilon_b\big].
```

The common shift cancels. A nonzero residual on one branch can be hidden by windings or other sign assignments. A shift affine in the three rates passes identically and can change the inferred frequency. Even a different stationary rate law can be mimicked by a suitable differential detuning. Independent control of such shifts remains necessary for attribution.

## Why fewer extra scans can be unreliable

Keep the five original zero-gate settings. Allow only a, b and c, an unrestricted positive slope, arbitrary common phases at different holds and no orientation reference. With at most two more settings there is no generic stable resolution for irrational s.

* Without a at T, the common phase at T can reflect c's angle alone and change the withheld contrast. Without another b, an analogous change of its free offset reflects its zero-hold angle. If the only additional b is at a new hold with no other measurement, its common phase there can absorb the reflection.
* The only remaining two additions are a at T and b at S. The two independent cycle readings then require $E=-(1-s)k$ and $a_0-b_0+b_S-a_S=sE$ on unwrapped phases. For any signed data fit the first modulo one by choosing a winding. The values of the second are dense modulo one for irrational s because successive choices of k change it by s up to sign. For example the pigeonhole principle gives positive multiples with arbitrarily small nonzero distance to an integer, whose successive multiples approximate the circle. The remaining free phases can be chosen as in the sufficiency construction, using $f_S=c_S$ and omitting H. Thus any sign assignment fits arbitrarily closely, and generically distinct contrasts at the withheld cell survive arbitrarily small positive error allowances.

For the root calibration s is irrational. If it were rational, $1=sp+(1-s)q$ with $p=7\sqrt3/12$, $q=7\sqrt2/10$ would give a rational value of $\sqrt6$ on squaring. The minimality statement concerns these extra measurements and finite precision. It does not apply with a prior frequency bound or at rational s.

Run **python3 -IBS contrast_only.py** to check the phase identity, exact constructions, three controls and sharp intervals.
