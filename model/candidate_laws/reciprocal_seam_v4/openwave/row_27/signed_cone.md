# Can steering a probe preserve the pulse response?

**A second colour sees a signed tail on the weighed pulse. A positive mixture of delayed copies of the causally gated blank cannot explain it.** The change vanishes in the independent-direction field limit. Even steering a probe coherently through all available directions leaves a quantitative limit on how many recorded comparisons it needs.

[Predictions](signed_cone.json) · [Calculation](signed_cone.py) · [Local sign replay and controls](test_signed_cone.py) · [Earlier four-point comparison](probe_change.md)

## 2a · Measure the entire signed response on four stops

Use the [compact signed launch](../row_26/mark_limit.md) of width 1/80 on the two 3088-holder E and D paths at N=960 sweeps per delay unit. At sweep 360 use the four places starting at 1542 on each path. One sweep costs two continuing writes. The phase axes, launch, matched origins and directions are supplied. These are simulated follow-ups on prepared v4 paths. No physical rim or common proper clock is assumed.

Keep the colour-2 pulse intact until the probe. Its joint two-mark amplitude A at that cut is the [echo preparation](../row_26/mark_echo.md), with \(b=\|A\|^2=.14487294\) and sweep price \(M_N=27.62439\). On a pair with angular weight w put \(\xi=tw\), for drive t. The hidden-sign average gives the blank and unnormalized A with weights \(1,\xi\) divided by \(1+\xi b\).

Probe with colour 3. Write J for the product of the two [tap sums](../row_28/guide_current.md) of local 1–3 flips, with respective weights \((1,1,0,0)/\sqrt2\) and \((1,1,-1,-1)/2\). At positive lag l in sweeps recover \(W_l=\langle J(l)J(0)\rangle\). Report \(R_l=-2\Im W_l\), choosing the sign for a positive blank front. This is minus the commutator convention in [the earlier probe](probe_change.md#which-part-survives-as-a-field-response).

On each guide rotate one tap i by \(\exp(-i\theta X_i)\) and read X or Y at tap j at the terminal stop. Use \(Y|1\rangle=i|3\rangle\), and score zero on 2. Use fresh copies and all outcomes. For each guide take the linear combination
\[
 D(\theta)=i\sum_{i,j} f_i f_j\,
 \frac{\langle X_j+iY_j\rangle_{+\theta}-\langle X_j+iY_j\rangle_{-\theta}}2,
 \qquad D(\pi/4)+(1-\sqrt2)D(\pi/2)/2 .
\]
Apply the **product of the two linear combinations to joint outcomes**, since A generally entangles the two paths. Only sine harmonics 1 and 2 enter the odd part. This combination gives half its derivative at zero, recovering the ordered insertion since there is initially no 3. The independent test replays the rotations and signs. The calculation instead inserts a single 3 on each path, evolves both marks with the v4 exchange and contracts the two return matrices against A.

| Lag | Blank R | Slope per ξ at zero | R at ξ=1 |
|---:|---:|---:|---:|
| 1 | 1 | −.02731780 | .97613901 |
| 2 | 0 | +.00110524 | .00096538 |
| 3 | 0 | +.00146277 | .00127767 |
| 4 | 0 | −.00007130 | −.00006228 |

The change equals the slope times \(\xi/(1+\xi b)\). Gate the blank **before** applying any delay. The equal-time commutator vanishes and a probe cannot affect a record already taken, so set \(G_j=0\) for \(j\le0\). On the positive lags above the calibrated blank gives \(G_j=\mathbf 1_{j=1}\). At unit load the fourth reading alone rejects every model \(\sum_{d\ge0}w_d G_{4-d}\) with \(w_d\ge0\), given absolute error below .00006 in R. A common complex rescaling of **all** W also fails since \(W_2-4W_3=0\) on the blank with slope of modulus above .003.

**Why the gate matters.** The stationary blank's two-sided commutator instead has \(G_{-1}=-1\). Delaying this odd function before selecting the four positive lags gives \(w_{j-1}-w_{j+1}\). The exact unit-load values above are reproduced by
\[
 (w_0,\ldots,w_5)=(R_1+R_3,R_2,R_3,0,0,-R_4).
\]
All are nonnegative with sum below one. Any remaining probability can go at delay six. This uses negative relative lags and gives \(-R_2\) at zero lag. It is a control for shifting a correlation record, outside the causal delay model. R is an interference measurement. It need not be a probability or identify a travel time. Frequency-dependent filtering remains possible.

## 2b · A common cone test under refinement

Consider real unit directional weights u,v of a launch and receiver, with independently chosen delays per direction. Distinct guide pairs commute. Within a pair the 3-probe preserves colour-2 count. Acting on any input with no 3, each tap sum has norm at most one there because the different placements of 3 are orthogonal. Cauchy–Schwarz therefore gives \(|W|\le1\) at **any** two stops. With \(a_*=\max_j b_j w_j\) the occupied probability per pair is at most \(ta_*\). Summing with \(\sum|u_jv_j|\le1\) bounds the change in R at fixed settings by \(4ta_*\). Even multiplying by the point-field normalization \(N^2/(4\pi)\) leaves a vanishing bound when \(N^2\max w_j\to0\) and b stays bounded. For the original 2-probe commutator the same argument gives \(32ta_*\) using \(\|J\|\le\sqrt8\) and averaging the sign on each diagonal term. Its symmetric correlations can still change.

At common lag one, \(|R-u\cdot v|\le3ta_*\). Starting with u=v, a loss \(1-R=ct+o(t)\) therefore requires
\[
 \liminf_{t\downarrow0}\frac{\|u-v\|}{\sqrt t}
 \ge\sqrt{2\max(0,c-3a_*)}.
\]
Smooth changes of normalized weights cannot generate a surviving linear loss here. For a control on blank guides alone, rotate the receiver in a fixed plane by either sign of \(\arccos(1-ct)\). The direct loss is ct. The orthogonal component averages to zero for a fair sign, but the product of two independent estimates with the **same** rotation averages to \(2ct-(ct)^2\). This distinguishes that supplied misalignment from scalar attenuation. An unknown orientation redrawn independently can defeat this check.

## A bound even with coherent steering

Allow d stages. At each, a probe and memory can interact with one pair per route, in an arbitrary coherent superposition of routes. Allow fixed mixing, measurements, waits and feedback. Count every access, including any terminal inspection of a source pair. Only the probe, memory and recorded answers are then read. Unaddressed pairs evolve independently. Neither the controls nor an extra clock receive a separate copy of the drive or its hidden sign. Compared with [access to a fixed set](../row_26/mark_echo.md#2b--a-sharp-restriction-on-an-early-return-survey), this permits even the first stage to address every direction coherently.

For any event in the complete record, with \(\theta=\arctan\sqrt{t a_*}\),
\[
 |P(t)-P(0)|\le\sin^2(\min(\pi/2,2d\theta))\le4d^2t a_* .
\]
To prove this absorb the packet phase in its unit vector and write the launch on pair j as
\(\cos(c_j\theta)|0\rangle+\sigma\sin(c_j\theta)|1\rangle\)
where \(c_j\theta=\arctan\sqrt{t b_jw_j}\). For this comparison keep \(0\le c_j\le1\) fixed and vary the angle. In the probability expansion any ket and bra route together touch at most 2d distinct pairs. The others trace to one. Each touched pair contributes entries of a density matrix with frequencies \(0,\pm2c_j\). Averaging the common sign makes the answer even. This proof allows arbitrary operations within an addressed pair.

First take \(c_j=m_j/n\) rational. Then \(2P-1\) is a polynomial of degree at most \(k=2dn\) in \(x=\cos(2\theta/n)\), bounded by one on the whole interval \([-1,1]\). Between 1 and the next node \(\cos(\pi/k)\), interpolate at the nodes \(\cos(j\pi/k)\). In the difference of evaluations at 1 and x, the coefficients have alternating signs starting positive. Indeed the first basis polynomial decreases from one to zero there, and every other one has just its numerator factor \(x-1\) negative before division by its signed denominator. Thus the largest difference is attained by alternating values, the polynomial \(\cos(k\arccos x)\). Dividing by two gives the bound. Outside the first interval use probability one. Rational approximation proves the result for arbitrary weights on each finite menu.

**Sharp scale and scope.** For K equal pairs let a supplied coherent path register start uniform. Flip phase on paths whose addressed E guide has a 2, then reflect the path register about its initial vector. Repeat d times and test for departure from the initial ray. With m occupied pairs this is a two-dimensional rotation giving probability \(\sin^2(2d\arcsin\sqrt{m/K})\). Only m=1 contributes to the initial slope, giving \(b\sin^2(2d\arcsin(1/\sqrt K))\), asymptotic to \(4bd^2/K\) for \(d=o(\sqrt K)\). This needs controlled phase and recombination beyond the local signs. It detects occupancy without timing a flight.

At \(K=N^4,\ N=d=960,\ t=1\) every event changes by less than \(6.29\,10^{-7}\). Under [the field scaling](../row_28/current_field.md), even \(d=O(N)\) loses any fixed probability contrast. This restricts route access. Parallel measurements on all pairs, inversion of tiny frequencies over many launches, selected rare histories or a new physical coupling call for separate bounds. It gives no general obstruction to gravity or to a separately established change of clocks.

Reproduce from RER with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.signed_cone`.
