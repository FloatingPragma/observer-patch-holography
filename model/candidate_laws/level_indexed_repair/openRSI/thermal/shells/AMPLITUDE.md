# A light measurement predicts the change in two releases

**2b · OW-26 and OW-27 · conditional.** On the [eleven recorded purchases](FRONTS.md) a proposed clock calibration makes a prediction even before an optical measurement. Two observers repeat a local release at X = 312 and 728. Each compares the change with a local length survey at 520. The difference of their two **signed** answers must lie between **0.3151 and 0.3664**. A single light train from 8 to 3 would predict both answers individually.

## What to withhold

Use the first lap of opening 1486, command, route and shift zero. Work within each priority. Each supported observer i = 19 or 40 performs the following test.

* Release a probe from rest. Measure the initial inward **fractional** areal acceleration $J_i=-\ddot R/R$ on the probe's proper clock at release. Register successive areas of the same family of symmetry spheres. Equivalently measure minus half the initial second derivative of log area since initial velocity vanishes.
* At 520 measure $h_i=\partial_l\log R$ by the [local transverse survey](SWEEP.md) in light-time units. Keep the same local standards across trials. Neither clock synchronization between stations nor an absolute radius in metres enters.
* Withhold $Q_i=(J_i(728)-J_i(312))/h_i(520)^2$. Require separately measured releases and survey, with error intervals. An area computed from a fitted lapse would beg the question.

Assume the [stationary spherical vacuum band](SWEEP.md), fixed station radii $R_i$, common $\lambda$, variable nonnegative geometrized source M and positive $F_i^2=1-2M/R_i-\lambda R_i^2$. Then $h_i=F_i/R_i$ and [initial release](RELEASE.md) gives $J_i=M/R_i^3-\lambda$. Assume each complete exposure lasts $g_i\sqrt{N_i}$ on that observer's clock for fixed positive gains and receipt counts $N_i$, sampling matched stationary intervals. These are tests of one proposed description of the same records.

## The interval from the records

Set $z=(X-520)/520$, $w=2/5$, $a=5/13$. The endpoint records are $N_i=156(1+a_i z)$ with $a_{19}=a$, $a_{40}=-a$. Write $g_i^2 N_i=D^2 F_i^2$ with D a free common normalization for each comparison. No observer reads D. The [two independent count rows](README.md#what-to-test-with-light-and-a-released-probe) determine $D^2$ and $D^2M$ as linear combinations of the counts. Thus

$$
 D^2=D_0^2(1+Bz),\qquad M=M_0(1+Cz)/(1+Bz).
$$

At balance $M_0>0$ since otherwise nonnegativity at both extremes forces M identically zero, contradicting the varying ratio of counts. Put $t_i=M_0/(R_i F_i(0)^2)>0$. Equating slopes gives

$$
 a_i=B-2(C-B)t_i,\qquad a<|B|<|C|\le1,\qquad BC>0 .
$$

Both slopes lie strictly on the same side of B, and $1+Cz$ is nonnegative through both extremes. Subtracting the two releases at a station now gives

$$
 Q_i=\frac{w(B-a_i)}{1-B^2w^2},\qquad
 \boxed{\frac{52}{165}< Q_{40}-Q_{19}=\frac{2aw}{1-B^2w^2}<\frac{100}{273}}.
$$

The two changes must have the same sign. At least one must exceed $52/165$ in absolute value. A common zero response fails even if the mass ordering is unknown. This finite prediction concerns a normalized change. It sets no lower bound in SI acceleration units.

## One train fixes the two readings

Extend the same clock and band assumptions to the [eight stations](BEARINGS.md). On 312 send two identified, freely travelling pulses along one stationary oblique path from 8 to 3. Let A be the arrival-to-launch sine ratio divided by the cube of the arrival-to-launch proper interval ratio in matched units. No unmeasured variable wait is allowed. The signed books give the coefficients of the train test, including 132 direct payments on this link. They do not supply the bearings.

The train relation gives $32A=7+25H$ where $H=(R_{19}F_{19}^2)/(R_{40}F_{40}^2)$ at 312. The two slopes give $H=(11/15)t_{40}/t_{19}=(11/15)(B+a)/(B-a)$. Hence

$$
 \chi=Bw=\frac{2}{13}\frac{48A+17}{48A-38},\qquad
 Q_{19}=\frac{\chi-2/13}{1-\chi^2},\quad
 Q_{40}=\frac{\chi+2/13}{1-\chi^2}.
$$

Require the [allowed train intervals](BEARINGS.md). A second test uses three releases at **one** station without a survey. Write U and V for the consecutive changes of J from 312 to 520 to 728. The same formula for M gives $(U-V)/(U+V)=\chi$. This also holds for independently weighed source energies if their changes are proportional to changes in M with one fixed conversion. An affine price for the purchase gives equal changes or no change and cannot serve as that source. A measured change in **areal** acceleration is $\delta M/R_i^2$. Establishing its physical strength still requires an independent link from the same source energy to $\delta M$.

## A separate local test with no light train

Measure the [tidal ratio](SWEEP.md) $d_i=\Delta_i/(3h_i^2)$ at both stations at balance. The readings must equal $t_i$. They determine $B=a(t_{40}+t_{19})/(t_{40}-t_{19})$ and $C=B+a/(t_{40}-t_{19})$, predicting all twenty remaining readings

$$
 d_i(z)=t_i\frac{1+Cz}{1+a_i z}.
$$

Let T be the larger balanced ratio, t the smaller and $c=|C|$. Then $T\ge(9/4)t+5/8$, since $c\le1$. At the station with T, call the readings at $z=\pm w\,\mathrm{sign}(C)$ respectively $d_+,d_-$. With $T>a/(c-a)$ the smallest possible difference is approached as $c\to1$ and $t\to0$:

$$
 d_+-d_-=\frac{2wT(c+a)}{1-a^2w^2}>\frac{39}{55},
 \qquad \frac{d_+}{d_-}>\left(\frac{15}{11}\right)^2 .
$$

Any deterministic reader of the [identical signed pasts through receipt 93](FIRST_TIDE.md) alone must therefore err by more than $39/110$ in absolute units on one reading, and by more than $52/173$ in relative error on at least one. The stronger bounds use fixed individual radii and common $\lambda$. The [delayed grant](RESERVE.md) can distinguish the preparations earlier with unchanged totals. It supplies no independent tidal reading.

**Sharpness and control.** For either sign choose $a<|B|<|C|\le1$ with the same sign. Set $\lambda=0,M_0=D_0=1$, $R_i=2+1/t_i$, $g_i^2=F_i(0)^2/156$. This realizes the two endpoint count rows throughout the scan. Taking $|B|$ to a or 1 approaches the respective release limits. For the tidal difference hold $|C|=1$ while $|B|$ tends to a. For the relative bound take both toward a. These are distinct limits of the algebraic fit. Setting $B=1/2,C=2$ still fits the central three purchases with nonnegative mass and violates the tidal difference bound. It would require negative mass at X = 0. This is why the extremes matter.

[Exact replay and constructed controls](amplitude.py) · [Independent entropy comparison](DUAL_VOLUME.md). The records establish the counts and causal order. Independent releases, surveyed areas, train measurements, source identity and the applicability of the stationary description remain open.
