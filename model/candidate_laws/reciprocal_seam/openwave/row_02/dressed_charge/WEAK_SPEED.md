# Can averaging the directions give one rest energy?

**The two pushes give incompatible rest energies.** Averaging removes orientation dependence. For every common impulse weighting that allows both lines to absorb weak work, the lower line would require a rest energy above **½** neutral exchange unit at pulse 2 and below **½** at pulse 3. This excludes a single sharp free translation on both the internal and electrical readers. It uses no price for the donor and no gap transfer between readers.

Even without pulse 3 the two internal levels would require a spacing above **4.79**. The [internal clock](WEAK_ORBITAL.md) gives $\sqrt{10}$, about 3.16. With the electrical reader the required gap exceeds **4.09**. That instrument has no independent stationary gap in this calculation.

[Calculation and detector banks](weak_speed.py) · [Direct current check](test_weak_speed.py) · [Single-axis comparison](WEAK_RECOIL.md)

## Three readings at B

Use [booking 79044661257994](STOCK_BALANCE.md) on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. On replicas H 1553752688 keeps the upper after the strict comparison. A 1553752664 holds or delivers the lower to B 1553752667 at port 10. B compares its stationary weak singlet with either selected weak doublet line after delivery. Use the same supplied clock, support and selectors. Keep A's internal exchanges, the bridge and field updates parked during the pulse comparison.

Choose uniformly among B's thirty contacts. On separate copies ask whether its unordered contents are lower and vacancy, upper and vacancy, or lower and upper. Call these classes 1, 2 and 3. For each question score +1 for yes and an even exchange, −1 for yes and an odd exchange, zero for every other result. The content flag commutes with the exchange. Keep every output including the field. Thirty times the mean is the signed exchange sum $T_j$ of that class.

The internal exchange calculation gives the following expectations for **every** orientation in each preparation. Use $s=-1,+1$ for lower and higher energy. These signs label the two lines and are separate from the weak labels L and U.

| Contents | Held | Delivered |
|---|---:|---:|
| L, vacancy | 2 | $15/22-s\,23\sqrt{10}/44$ |
| U, vacancy | 2 | $63/22-s\,29\sqrt{10}/220$ |
| L, U | $-1/2$ | $-29/66-s\,83\sqrt{10}/660$ |

The integer check uses the [selection matrices](weak_orbital.py). With $p=30P$ on unordered pairs, $D=2K-10I$ on those pairs and $Z$ the weak embedding, use columns $V=Zp(D+s\sqrt{10} I)$. They span the selected line by $D^2p=10p$ and the [weak-sector checks](test_weak_orbital.py). For each class sum the word permutations restricted to that class. The code verifies $V^\dagger T_j V=t_j V^\dagger V$ separately in both rational coefficients, where $t_j$ is the table entry. The held columns are the upper-lower differences of the four supplied axis vectors. This covers mixtures and untouched references.

The [separate electrical preparation](ORBITAL_FIELD.md) multiplies the first and third rows by the common coherent overlap $\eta=0.94780537\ldots$ on each charged exchange. The second row is unchanged. For internal contacts take $\eta=1$. The electrical result concerns instantaneous response on the prepared copies.

## Measuring current and work

On a fresh copy choose one of the twelve slow bearings uniformly, independent of the preparation. For each kind of stock sum its axial positions on that bearing. A phase pulse $qX$ weights the two sums by $a,b$ for L and U. Average over bearings. Measure total odd work before and after the pulse, then subtract the held response. Also measure the instantaneous current of $X$ on fresh copies. On each edge e compare the mean of $X$ after $(I+iS_e)/\sqrt2$ and $(I-iS_e)/\sqrt2$. Sum half their differences to get $i[K,X]$, with $K=\sum_e(I-S_e)/2$. Use the even part of work and odd part of current under pulse reversal. Both include departures from the selected lines.

Normalize $b=1$ by rescaling $q$ and put $r=a/b$. The case $b=0$ has negative high-line curvature for any nonzero $a$. The three classes have phase weights $z=(r,1,r-1)$. For every edge the absolute height change takes the values $0,d_1=1-1/\sqrt5,d_2=2/\sqrt5$ four times each. Thus the added work is a sum over classes of
$$
(T_{sj}-T_{0j})[2-\cos(qd_1z_j)-\cos(qd_2z_j)]/6 .
$$
Here 0 denotes the held bank. Differentiating gives the current. Define $A_{sj}=(1-1/\sqrt5)(T_{sj}-T_{0j})/3$. The curvature at zero and the current at $q=2$ are
$$
C_s=\sum_j A_{sj}z_j^2,\quad J_s=\sum_j A_{sj}g(z_j),\qquad
g(x)=x\frac{d_1\sin(2d_1x)+d_2\sin(2d_2x)}{d_1^2+d_2^2}.
$$
For pulse 3 use 3 in place of 2 in the sine arguments. The direct check uses all twelve bearings and sums over 132 held or 660 delivered words with the signed exchange. For U alone the lower-line current changes from 0.39623 to 0.27426 internally and from 0.39078 to 0.27049 electrically.

## A necessary clock comparison

Test the following joint interpretation. For each line the two subtracted means give the kinetic increment $W$ and signed velocity $J$ of one sharp free translation from rest. The two lines share units of energy, length and clock exposure. Use $R_s>0$ for the rest energy in the work units. For a relativistic particle with energy $E=R_s+W$ and momentum $p$, the [mass shell](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean) $E^2=R_s^2+c^2p^2$ and the velocity rule $J=c^2p/E$ imply
$$
J^2=c^2[1-(1+W/R_s)^{-2}].
$$
Here $c$ is unknown and common. A common rescaling of the velocity units rescales $c$ too. No phase strength is assigned a mechanical momentum. The hypothesis requires the whole measured current to give axial speed in a single fixed calibration from weak pulses through the finite settings, with no transverse motion. It takes the average itself to describe a sharp translation. An average over distinct free speeds need not satisfy this relation.

Near zero pulse $W=C_s q^2/2+O(q^4)$ and $J=C_s q+O(q^3)$. Negative curvature already fails. If the leading work were of higher order $n$, the leading powers on the two sides would be $2n-2$ and $n$, which disagree. The certificate below keeps $C_->0$ wherever $C_+\ge0$. At a zero of $C_+$ the high line still responds. Indeed $C_+(0)>0$ as a function of $r$, so the zero has $r\ne0$. In the certified range only class 2 then contributes frequency $d_2$, with a positive coefficient.

Thus $C_s=c^2/R_s$ in current units. If the rest energies differ by the clocked gap $\Delta=R_+-R_->0$ of this very preparation, eliminating the unknown zero gives
$$
R_-=\frac{\Delta C_+}{C_--C_+},\qquad
c^2=\frac{\Delta}{1/C_+-1/C_-}.
$$
The lower-line current at $q=2$ must have magnitude below $c$. Hence
$$
\boxed{\Delta>J_-^2(1/C_+-1/C_-)}.
$$
This step needs no conversion from finite pulse strength to momentum. Both pulse regimes must use the same velocity calibration.

## Covering every real weight

The code encloses $\sqrt{10}$ and $1/\sqrt5$ in rational intervals of width $10^{-8}$ and allows another $0.00030$ error in each coefficient $A_{sj}$. It takes the maximum of each high coefficient and the minimum of each low coefficient over the corners, independently. The resulting high curvature is concave, with vertex inside $[-.15,.35]$ and both endpoints negative. Its leading coefficient is negative, which also settles $b=0$. On that interval the lower envelope for the low curvature is positive and decreasing.

For $y=x^2\le1.15^2$ the sine series through degree seven gives
$$
g(x)\ge P(y)=2y-.88446y^2+.13037y^3-.00961y^4.
$$
The sine arguments have magnitude below 2.06, where the alternating terms decrease. The [rational checks](test_weak_speed.py) bound all three rounded coefficients outwards and verify $P''<0$ and $P'(1.15^2)>0$. For each of ten intervals of width .05 ending at $t$, use the low curvature at $t$ and the high maximum at the nearest point to its vertex. Drop intervals with nonpositive high maximum. Bound the low current below by
$$
A_{-2,\min}P(1)+A_{-3,\min}P((1-t)^2),
$$
dropping the nonnegative first term. Substitution gives **4.79424** as a lower bound internally and **4.09281** for all $\eta\in[.94,1]$.

At unit gain the internal clock resolves 0.41874 to 0.41899 and 3.58100 to 3.58126 above the same reference. Even its upper gap of 3.16252 fails. The electrical comparison supplies a necessary minimum for a future clock on that preparation.

## Can an unknown electrical gap rescue the comparison?

For any $r$ in the surviving interval consider only the low line, writing $C=C_-$ and $R=R_-$. Substituting $c^2=CR$ into the velocity rule gives
$$
J^2=\Phi(C,W,R)=CR[1-(1+W/R)^{-2}].
$$
This increases in each positive argument. In particular the derivative in $R$ is $CW^2(3R+W)/(R+W)^3$. On both readers the following bounds hold throughout the entire weight interval, including the coefficient error.

| Pulse | Comparison with $R=1/2$ | Required rest energy |
|---|---:|---:|
| 2 | $J^2-\Phi(C,W,1/2)>0.009$ | $R>1/2$ |
| 3 | $\Phi(C,W,1/2)-J^2>0.002$ | $R<1/2$ |

For pulse 2, $W\le2C$ by the quadratic cosine bound. Use the same lower current as above and the upper curvature at each interval's left endpoint. For pulse 3, $1-\cos t\ge t^2/2-t^4/24$ gives $W\ge1.5C$ since
$$
\frac92-\frac{81}{24}\frac{d_1^4+d_2^4}{d_1^2+d_2^2}\,1.15^2>1.5.
$$
All terms in the current are nonnegative since $3d_2\cdot1.15<3.1$. The degree-nine upper sine bound gives
$$
g_3(x)\le 3y-2.985y^2+.991y^3-.164y^4+.017y^5,\qquad y=x^2 .
$$
This polynomial is below .86 at $y=1$. It is concave up to $1.15^2$ and its tangent at .72 is below .96 throughout. The three current factors are therefore at most $3r^2,.86,.96$, using $\sin t\le t$ for class 1. Take the largest squared endpoint for $r^2$, the upper coefficients and the lower curvature at the right endpoint. The ten rational comparisons yield the table. The high line only restricts the allowed weights here. No clocked separation enters.

The [passive clock](../../row_27/phase_source/stationary/medium/autonomous/clock/NOTE.md) changes line strengths at leading order on a different receiver. The [separated work meter](../../row_14/separated_clock/README.md) prices a whole conversion. Neither fixes this receiver's energy zero or proper time. Binding, motion of the support, a spread of velocities and a different translation observable remain possible. This test leaves the electron rest mass open.

## Counting and controls

Use the first normalized axis difference of the stored pair and the raw line selectors without attenuation. Success including the herald is 0.5 held and approximately 0.037704 and 0.019587 on the two deliveries. The last two include the vacant gateway and the [line effect](WEAK_ORBITAL.md#what-survives-delivery). Simulate the number of failed starts before $N=2^{38}$ successes, then the three score counts. Use seed 79044661258012. Each of the 18 independent banks covers one content, one preparation and one apparatus. Hoeffding's bound on scores in $[-1,1]$ and a union bound give simultaneous 99% coefficient radius
$$
20(1-1/\sqrt5)\sqrt{2\log(36/.01)/N}+10^{-10}<.000086.
$$
The factor includes subtraction of the held bank. Substituting these intervals instead gives necessary gaps **above 4.88** internally and **above 4.24** electrically and preserves both pulse inequalities, conditional on the supplied settings. These are simulated detector counts. The archive supplies the booking only.

As a changed-law control keep the contacts and symmetries and change the field action normalization from 18 to 2.25. The charged overlap becomes $\eta^8=0.65126\ldots$. For U alone the required minimum from this speed test drops to 2.64655. A hypothetical gap of $\sqrt{10}$ would pass this inequality. No gap is assigned to that control.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_speed
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_weak_speed.py
~~~
