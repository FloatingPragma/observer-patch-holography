# Can the field clocks supply the angular survey?

[Exchange replay and integer certificate](dates.py) · [Receipt](result.json) · [Independent full-sector tests](test_dates.py) · [Area survey](../angular/README.md) · [Source comparison](../propagation/README.md)

**2a · Two local clocks see the source.** On all 98 matched preparations, 796's signed echo determines the transfer fraction and predicts a **sign reversal** in 790's comparison with 1113. The first dates of all 60 directed neighbour and next-neighbour echoes stay fixed. This distinguishes a waveform change from a flight delay without assigning a proper duration to a record.

**2b · Nine reciprocal timing triangles suffice for a null test.** On the 1113 fit, even unequal, uncalibrated home clocks would determine whether a positive quadratic lapse changed shape, provided each home keeps its own proper rate across preparations and the dates measure reciprocal propagation. Unknown symmetric guided delays and endpoint lags cancel. Under this calibration the measured dates force **no change in shape**. If a date specifies only the first detectable visit, both signs of the fixed-volume area response survive, even with all clock rates fixed and a quadratic lapse.

## The dated signal

Use [Level 202](../../../../../cloud/receipts/level202-r13952/manifest.json), shot 0, SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. Add 1597150000 to short names. Retain the 14 links of the [consensus tree](../../consensus/README.md) in their registered five layers. The [opening comparison](../records.json) has 432 signed words, including archived word 340. The following are calculated follow-ups with supplied tag preparations. Every trial prepares label 4 among 5, using the retained fields and a fixed consistent exterior for that launch. All loads are single, so the primary preserves them. The [v5 law](../../../../../SPEC.md#release-and-detection) gives charge contrast −3. In particular this is the launch species of the two positive nested examples 161→149 and 368→359.

For sender $i$ and marker $j$, on matched copies compare the sender's terminal hit with and without one **unread** location question at $j$. Count lists by each home’s last local appointment, dating the sender's first completed list zero. For $j$ ask at the end of the first list in which arrival is possible. No external clock origin enters. Repeated ordering and matched triggers are supplied. A local question commutes with subsequent disjoint gates and idle diagonal phases, so the calculation can use the complete list.

Let $a$ be one plus the number of descents in the path's successive layer indices, and $b$ its reverse counterpart. Along the unique path each descent forces one extra list. Since adjacent indices differ, $a+b=d+1$ at graph distance $d$. For the sender's actual one-tag return $U$ with transported links the marked-hit amplitude and unrestricted amplitude are
$$
 z=(U^b)_{ij}(U^a)_{ji},\qquad h=(U^{a+b})_{ii}.
$$
The signed response is $D=|z|^2+|h-z|^2-|h|^2$. It vanishes before sender date $d$ by path support. A cancellation at $d$ is possible. Indeed the equal-charge control 790→796 gives zero despite joint probability $1/8$.

For contrast −3, 192-bit ball propagation verifies $|D|>0.000001793517$ on **25,920** directed comparisons through distance two. The minimum over the 98 mixtures with transfer fraction $2/5$ exceeds 0.0000885845. Thus the first detected change dates are exactly one or two for these readers. An absolute error of $3\cdot10^{-7}$ in each of the two hit rates would separate the pure-word changes from earlier zeros with threshold $8\cdot10^{-7}$. These are probability calculations. The tests separately build the registered joint word, links and primary, and exponentiate the generator for six fields including the archive.

| Sender → unread marker | $D$ at $E_{11}=0$ | $D$ at $E_{11}=-3$ |
|---|---:|---:|
| 796 → 790 | 0.116138229 | 0.331317797 |
| 790 → 1113 | −0.062867097 | 0.011000230 |

The same numbers hold to the displayed accuracy across all 98 pairs. For the first row the joint probability stays 0.124924474. The change is interference. For an unknown mixture, use affine interpolation of the first row to recover its fraction and predict the other row on separate copies. At $2/5$ the predicted second contrast is −0.033320166. An absolute error $e$ in the first contrast contributes less than $0.344e$ to this prediction. These are retrospective comparisons on the specified arms. At other fractions a cancellation can move the first marginal date, so timing is assessed on the arms separately or on the specified mixture.

## How to eliminate clock gains

For each source arm separately suppose the measured spans $m_{ij}$ are exact and satisfy
$$
 u_i m_{ij}=L_{ij}+\alpha_i+\beta_j,\qquad
 L_{ij}=L_{ji},\qquad u_i=\delta_i/\Omega_i .
$$
Here $\delta_i$ is the proper duration of one local list, $\Omega_i$ the static lapse, and $L$ an optical round-trip duration. Allow arbitrary symmetric path durations, source-dependent clock origins and different sender and reflector offsets. This does require direction-independent endpoint lags at a given home, and reciprocity when exchanging launch and marker. A disturbance caused by the launch itself can violate that premise.

Antisymmetrize and sum round a triangle. On a two-edge path $x,y,z$,
$$
 u_x(m_{xy}-m_{xz})+u_y(m_{yz}-m_{yx})+u_z(m_{zx}-m_{zy})=0 .
$$
The measured one- and two-list spans give $u_x=u_z$. If each physical span differs from its named date by at most $\epsilon$ lists, the corresponding inequality is $|u_x-u_z|\le2\epsilon(u_x+u_y+u_z)$. First-neighbour readings alone give no cycle. All two-edge tests have rank 13, allowing one arbitrary rate per tree parity. With unrestricted reciprocal path delays these two rates really are possible, as the [lag control](test_dates.py) checks. A further reciprocal three-edge reading 796↔1118 with spans both three would close the remaining freedom by the triangle with 790. That row is a design check.

**The shorter quadratic test.** Take positive quadratic lapses $\Omega_0,\Omega_1$ in the same [fitted spatial coordinates](../../join/placement.py) and assume $\delta_i$ stable across arms, without requiring equality across homes. The first eight [listed triangles](result.json) connect all nine even homes by two-edge steps. Thus $\Omega_1=\lambda\Omega_0$ there for some $\lambda>0$. The ninth gives equal lapse ratios at the odd pair 1107 and 1118. Exact integer elimination on the ten degree-at-most-two monomials shows that the quadratics vanishing at the nine even sites form a line. Its generator normalized to one at 1118 takes value **−4.476413787** at 1107. But $\Omega_1-\lambda\Omega_0$ must have the same sign at these two sites or vanish at both, by positivity and their common ratio. It therefore vanishes identically. This is a finite check on this particular placement.

A common absolute scale remains free. With the same central lapse calibration the functions coincide, predicting equal areas at equal proper volume. Alternatively one independently stable nonzero optical interval can fix the scale after endpoint corrections. Nothing in the counted lists establishes either absolute calibration. The [colour and modular clocks](../../lapse/cap/README.md) date returns but also leave the local proper conversion open. The [Level 10 booked signs](../../../band/README.md) use another cohort and clock.

## A control with the same timing bins and opposite area signs

Keep the same optical chart about 1113 and the same proper durations at every home in both arms. Let $\Omega(r)=1+a r^2$ for $a=0,\pm1/1000$ on the local patch. Choose reciprocal guided round trips proportional to graph distance with common count conversion $24/25$ in the flat arm. For instance choose 50 proper units per list and optical round trips $48d$ along fixed delay lines. The true spans in list units then satisfy
$$
 d-1 < (24/25)\,\Omega(r_i)d \le d
$$
for all 210 directed pairs. The reader returning the first following list gives the same integer dates in all three cases. This tests a **conversion** of the support dates only. The registered gate probabilities above do not depend on this conversion. Coupling a measured sub-list phase to the optical span would be additional information.

Here optical and proper spheres are concentric by symmetry. At proper volume $4\pi/3$, integrate $r^2(1+a r^2)^3$ to the optical boundary and evaluate $A/(4\pi)=r^2(1+a r^2)^2$ there. Rational bisection gives **0.99919858, 1, 1.00079859** respectively for negative, zero, positive $a$. Thus even this narrow family leaves the sign free under binning.

For these three alternatives a single calibrated **fractional** change suffices. At 790, with fixed optical path and corrected endpoint lags, compare the proper 790→1113→790 span between arms. Dividing by the flat reference cancels its local unit and gives $1+a r_{790}^2$. A ratio precision better than 0.000123 separates all three. The signed echo actually measured there identifies the source. To make it a proper clock reading requires an independent link from its phase or another observable to that sub-list span. More visits which report only the same bins do not provide this link.

## Replay

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.common.nesting.optics
.venv/bin/python -B -m "$p.dates"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/nesting/optics
~~~
