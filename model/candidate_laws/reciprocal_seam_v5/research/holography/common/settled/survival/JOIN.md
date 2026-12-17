# One record stream, two estimates of the first variation

[Plan](JOIN_PLAN.md) · [Observer apparatus](README.md) · [Counts](join.json) · [Joint sampler](join.py) · [Uncertainty](precision.py) · [Bounds](precision.json) · [Tests](test_join.py) · [Lean implication](Balance.lean)

**2a · Common input.** Use the very same offered counts for D, B and blank before the gate of [the two-program experiment](../scatter/redistribution.json) and before H records a [first disclosure](../inclusion/README.md). The two readers use independent subsequent trials conditional on these counts. We have no individual archived pairs of actual flight and emission times. The comparison has a common preparation and a common sufficient statistic for the continuation.

**2b · Result.** The first reader reconstructs spatial changes from polar outcomes and blanks. The second reads the entropy change of successively larger public records. At all eight apertures the two agree within their sampling bounds. For an actual metric these would be a change of area at fixed volume and a change of volume at fixed range. Here they are independently computed changes of a calibrated statistical ruler. Whether this ruler governs the clocks, light and freely moving matter of those observers is open.

## How the two readings are kept separate

Use the [v5 World registration and observer addresses](README.md#what-the-observers-compare). There are $S=2^{27}$ offers per program per sign of $t=\pm1/16$. Attach one relay to each offer. A relay reads no entropy, aperture or expected force. It takes the same decisions for all three labels, stopping at station 21 of 24, beyond all eight apertures. All visits along a relay carry the same original label. Every repeated visit counts. Each station mixes the arriving reports with its balanced reference, then asks a fresh admitted probe for a polar sign. The gain is the local-to-centre rate on independent [paired clocks](../skytime/README.md). H separately reads only its own disclosure journal, whose stops are set by an AC pilot. The gain and reference settings of each reader stay fixed between the two preparations.

**One spatial sample across all apertures.** For each label let $U_i,D_i,L_i$ be the numbers of up steps, down steps and waits before stopping. At the outer receiver $D_b=0$. If $s$ indexes the launch station of each path, the net crossing identity is
$$
 U_i=D_{i+1}+\#\{s\le i\}.
$$
Draw independent departure tapes at each station. Given $U_i$ the failures before that many up steps are negative binomial, split between waits and down steps by their relative probabilities. Compute from the outside inward. This is exact because the final departure from every visited station is upward and $U_i$ depends only on the launches and the tapes farther out. Rejections of the finite-window test are charged separately. This method preserves the full joint occupation law. It does not simulate every contact individually. [An independent short replay](AUDIT.md) uses the direct signs.

For each station the three final answers are $A,C,\text{blank}$. Write $Y=A+C$ and $M$ for all answers. For $B_i$ reference tickets and relative source intensity $z=1/2$ the reported weak slope is
$$
 \widehat h_i=\frac{(Y-M/2)_+-(Y-M/2)_-}{2|t|\,z B_i}.
$$
Subscripts designate intervention signs. This is a signed count contrast. It extrapolates to zero intensity using the additive [visit formula](README.md#how-visits-change-admission). The nominal calibration also multiplies by
$$
 \frac{N_i}{\widehat N_i}\frac{z B_i}{2S k T\pi_i}.
$$
This undoes the actual clock gain and ticket rounding against the finite-window rule. Both estimates are retained. The calibration is taken before consulting H. The entropy and area derivatives are per unit active transfer, with area expressed per unit incident intensity at zero intensity. Equating these units is part of the proposed physical identification.

## Integrating geometry without an entropy input

Let $R=\sin X<1$ and $N(R)=\cos X$. On the reference hemisphere the radial and transverse lengths acquire the common first-order factor $1+h(\chi)\,zt$. For the remainder write $\delta$ for the mixed derivative in $z,t$ at zero. Set
$$
 L_X=\int_0^X h(\chi)\,d\chi,\qquad I_X=\int_0^X h(\chi)\sin^2\chi\,d\chi .
$$
Fixing areal radius, volume and proper range requires three **different** changes of endpoint angle, respectively $-R h(X)/N(R)$, $-3I_X/R^2$ and $-L_X$. The directly integrated predictions are
$$
 \frac{\delta\ell|_{\rm areal}}a=L_X-\frac{R h(X)}{N(R)},\qquad
 C_R=\frac{-\delta A|_V}{8\pi a^2}=3\frac{N(R)}R I_X-R^2 h(X),\qquad
 D_R=\frac{-\delta V|_\ell}{4\pi a^3}=R^2 L_X-3I_X.
$$
The distance between two fixed areal stations uses the difference of the first expression at the endpoints. This construction includes volume compensation in the calculation. No control moves a detector according to the predicted entropy.

Between adjacent stations use $H=h/N$ affine in $F=(2r^2-1)/(rN)$. This is the continuation selected by [constant signed crossing on every subdivision](FLUX.md) without intervening sources. The first interval inside station one has constant $H$. The finite data alone do not determine interpolation. The receipt also uses ordinary linear interpolation of $h$ in $\chi$. Both integrals are evaluated by antiderivatives and [checked by quadrature](test_join.py). A global addition of a constant times $N$ to $h$ leaves each of the three readings invariant. It could still change comparisons with other instruments.

## The sign of contraction

With $m=-dH/dF$ as in [the flux proof](FLUX.md), integration by parts gives
$$
 \begin{aligned}
 C_R &= \frac{N(R)}R \int_0^R\frac{r\,m(r)}{N(r)^3}\,dr
       =\int_{[0,R]} \frac{1-N(R)/N(r)}R\,dm(r),\\
 D_R &= \int_0^R \frac{(R^2-r^2)m(r)}{r N(r)^3}\,dr .
 \end{aligned}
$$
One can also differentiate the proper length at fixed areal radius to obtain $m/(r N^3)$, integrate over shells and compensate their common endpoint. The centre is regular at each fixed grid. Thus positive cumulative inward loading over a nonzero interior interval, with nonnegative cumulative loading everywhere up to the cut, makes **both contractions strict**. The area and the volume statements hold under different experimental constraints. A transfer of either sign is possible. A surface bound alone gives no sign. At fixed range a central atom has a divergent linear coefficient in the zero-core limit. Keep the core finite or a regular source profile.

H's independent [journal](../inclusion/README.md) assigns the coefficient $g_R(r_i)=[1-N(R)/N(r_i)]_+/R$ to each marked launch. It obtains that coefficient through a first threshold crossing. The integral above obtains the same weight through the independently reconstructed area. For matched radial sites, [Balance.lean](Balance.lean) links the resulting edge sum to the first variation of the public entropy with the finite multiplier $\sin(\pi/n)/(\pi/n)$. It takes the geometric integral as a weighted sum, checked here analytically. The realized origin in the journal has $r=0$, whereas the walk enters at $r=\sin(\pi/(2n))$. The actual [finite comparison](BALANCE.md) includes that difference.

The conventional calibration is $\eta\,8\pi a^2=\ln2$. Under this calibration $\eta\,\delta A|_V+\delta S=0$ holds for the ideal matched readers as the long-window and spatial refinement limits are taken in that order. Under the **additional** assumptions of [the normal implication](../scatter/CUTS.md#two-readings-imply-the-normal-equation-on-two-shells) this gives the normal Einstein response for the supported spherical variations. Neither the clock duration in physical units nor the pressure in other frames is inferred here. The corresponding continuum first-law comparison is discussed by [Jacobson and Visser, section 3.3.2](https://arxiv.org/pdf/1812.01596#page=20). The theorem here concerns the specified observer instruments.

## Held comparisons

Each row is another cut through the same experiment. Bounds on the last three columns are in nats per unit transfer. The predicted entropy column is $C_R\ln2$ using measured data with nominal calibration. The two different centre bins, finite spacing and pilot thresholds make the two finite expectations slightly different.

| Rim contrast | $C_R$ | Area prediction | H's journal | Half-width of the difference |
|---:|---:|---:|---:|---:|
| 1/3 | .08255 | .05722 | .05879 | .01274 |
| 3/5 | .16458 | .11408 | .11581 | .01354 |
| 3/4 | .18067 | .12523 | .12541 | .01383 |
| 7/9 | .16577 | .11490 | .11405 | .01568 |
| 7/8 | .11376 | .07886 | .07802 | .01527 |
| 15/17 | .10958 | .07595 | .07424 | .01851 |
| 31/33 | .07486 | .05189 | .05077 | .01787 |
| 63/65 | .05234 | .03628 | .03578 | .01705 |

At $R=.75$ the finite noiseless spatial prediction in entropy units is .12559. Linear interpolation in $\chi$ gives .12689 on the same measured data. The fixed-range volume derivative is $-.62168\pm.00503$ in units of $4\pi a^3$ with the flux interpolation. The normalized distance derivatives between the two pairs of fixed areal stations are

| Station radii in units of $a$ | Actual clock gates | Nominal calibration | Sampling bound on nominal |
|---|---:|---:|---:|
| .30 to .60 | .486425 | .486685 | ±.007103 |
| .72 to .74 | −.000012 | −.000012 | ±.002325 |

The inner and outer predictions before finite spacing were [+ .488462 and zero](../scatter/CUTS.md#two-readings-imply-the-normal-equation-on-two-shells). The outer result is consistent with zero. It does not bound the response of a different probe or an arbitrary physical metric.

## Statistical checks

**Single-station experiment.** In [relay.py](relay.py) a launch from $j$ first reaches station $i$ with probability $G_{ji}/G_{ii}$ where $G=(I-Q_{\rm transient})^{-1}$. From the first hit the number of visits, including the hit, is geometric with mean $G_{ii}$ by the Markov property. The joint probability of a hit and a given colour multiplies by the launch fraction of that colour. For $n_s$ launches and a recorded hit count $h$ in one colour class use the absolute count bound
$$
 G_{ii}\left[\sqrt{n_s x/2}+\sqrt{2hx}+2x+2\right],\qquad x=25 .
$$
The first term follows from Hoeffding on the hits. For the others write the sum of $h$ geometric variables as the index of the $h$th Bernoulli success. The upper tail at $G_{ii}(h+b)$ is bounded by the probability of fewer than $h$ successes in $\lfloor G_{ii}(h+b)\rfloor$ trials. The expectation is at least $h+b-1$. For $b=\sqrt{2hx}+2x+2$, $(b-1)^2\ge2x(h+b-1)$. The lower tail at $G_{ii}(h-b)$ uses the upper binomial tail with target $h$ and expectation at most $h-b$, or is empty. Chernoff gives $e^{-x}$ per tail. Apply this to occupied and blank separately. The additional admission error conditional on all visits is at most $\sqrt{Mx/2}$ by Hoeffding. The odd bank has $2^{27}$ trials per label and sign. Factors of four for selection and $2|t|$ for the signed difference are included. A union bound of $1000e^{-25}$ covers the reported single-station contrasts conditional on the calibration. This argument permits dependence between repeated visits.

**Common paths.** [precision.py](precision.py) uses the observed number of visits per station to bound each geometric functional directly. Freeze the gain tapes. Let $w_i$ be the coefficient on $h_i$ from the integral or interval, and put
$$
 a_i=\frac{w_iN_i}{4|t| S kT\pi_i},\quad
 u=(I-Q_{\rm transient})^{-1}a/2,\quad u_{\rm stop}=0.
$$
Each visit contributes its intervention sign times its original occupied-or-blank sign times $a_i/2$ in conditional expectation. For a path from $j$, the sum of these signed rewards differs from its expected value by the centred launch sign times $u_j$ and a stopped sum of increments $\pm(u_{\rm next}-(Qu)_{\rm current})$. This follows by telescoping. Write $v_i=(Qu^2)_i-(Qu)_i^2$ and $M_i$ for total visits across all signs. The predictable variance and a uniform increment bound are
$$
 V=2S(1-4t^2)\sum_{j\in\{1,n/2\}}u_j^2+\sum_i M_i v_i,\qquad
 c=\max(2\max_j|u_j|,\|u\|_\infty+\|Qu\|_\infty).
$$
Take $x=28$ and freeze $s=(\sqrt{E V/(2x)}+c/3)^{-1}$ from the model before seeing the counts. For a centred bounded increment $Y$, expand its conditional exponential and use $|Y|^k\le c^{k-2}Y^2$, $k!\ge2\cdot3^{k-2}$ for $k\ge2$. The exponential with the variance compensator $s^2V/[2(1-sc/3)]$ has expectation at most one by iteration, stopping at a bounded length and applying Fatou. Thus each tail of the path error exceeds $x/s+sV/[2(1-sc/3)]$ with probability at most $e^{-x}$. Conditional on paths and colours the remaining gate and reference errors use independent answers. The two-sided Hoeffding width is $\sqrt{(x/2)\sum_i P_i(a_i/\widehat N_i)^2}$ with $P_i$ all opportunities including the reference tickets. Add the widths.

The 24 functionals and two station intervals have total exception probability at most $104e^{-28}$. Add [H's bound](../inclusion/README.md) separately. No independence of the two readers' inputs or of the different cuts is required. The bounds concern the model's draws at the finite conditioning depth with the nominal calibration. Their targets can be calculated by the finite transition table. Finite spacing, the core assignment, transfer to other geometries and the physical choice of instrument are separate.
