# Can observer 10 tell two coherent arrivals from one ray?

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, opening 1486.** A five-frame comparison predicts a strictly positive difference in the tidal readings for two nonparallel transverse Maxwell waves of positive directional intensity, even with interference. Any single positive ray of fixed direction gives a nonpositive difference. The same five readings can test one more prediction about the relative polarizations. The inference uses only two combinations of the small-ball balances for the first test. It does not require a complete reconstruction of curvature.

**What 10 already records.** On the [704 preparations](FIVE.md), take the [contact pair at 10](KICKS.md#which-contacts-the-observers-can-match). Count $125+6s-(a\mathbin{\mathrm{xor}}c)$ completed entries, where $s,a,c$ are the shift, route and command. The next two entries are receipts from 3 and 23 in that order in 352 cases, in reverse order in 352. No local grant intervenes. The [replay](coherent.py) matches them by directed payment occurrence. The nominal calendar groups them. The books establish neither physical overlap nor two directions of propagation. Both must be checked locally.

## The measurement to reserve

Use a local orthonormal frame of 10 with unit future velocity $t$, signature $-+++$. Match the two arrivals to one exposure by independent local timing. Let 10 measure distinct unit propagation directions $e_1,e_2$ and angle $\alpha$ between them. With $l_i=t+e_i$, set

$$
 U=\frac{l_1+l_2}{\sqrt{2(1-\cos\alpha)}},\qquad
 Z=\frac{l_1-l_2}{\sqrt{2(1-\cos\alpha)}}.
$$

Their norms are $-1,+1$ and they are orthogonal. In frame U the directions are opposite along Z. Take transverse axes $x,y$ carried by that frame. This choice uses local angles and relative velocities. It introduces no common time origin.

Five freely falling groups cross the same event. Each measures $A(V)=-\operatorname{tr}K(V)$, the negative trace of relative acceleration per unit separation in its own initially comoving triad on its own proper clock. Match units. Put $V=(5U+4n)/3$ and take

* $n=+Z,-Z$ for readings $A_+,A_-$,
* $n=x,(-x+\sqrt3 y)/2,(-x-\sqrt3 y)/2$ for readings $B_0,B_1,B_2$.

Form the mean $\bar B$ of the last three, then compute

$$
 X=\frac9{16}\left(\frac{A_++A_-}{2}-\bar B\right),\qquad
 Y=\frac9{80}(A_+-A_-),\qquad M=X-|Y|.
$$

If $A(V)=R(V,V)$ by geodesic deviation with Ricci tensor R, the two combinations give $R_{ZZ}-(R_{xx}+R_{yy})/2$ and $R_{UZ}$. The three transverse directions sum to zero and average their squared projections equally. This removes any common scalar offset, including a metric term, and any stress isotropic in **U**. A background isotropic in another frame can contribute. Measure or bound the other contributions before the comparison.

## What the microscopic measurement predicts

Measure the transverse electric and magnetic fields in U in common energy units. Test the two-mode description separately. Write $E=f+g$, $B=Z\times(f-g)$ with f moving along $+Z$ and g along $-Z$. Thus $f=(E-Z\times B)/2$ and $g=(E+Z\times B)/2$. Use independent directional or field measurements, keeping all tidal readings reserved. Require the same source, detector response, event and averaging window on both sides. Set $I_1=\langle|f|^2\rangle$ and $I_2=\langle|g|^2\rangle$.

With the [Maxwell stress tensor, equation 5.18](https://www.damtp.cam.ac.uk/user/hsr1000/part3_gr_lectures_2017.pdf#page=60) in units absorbing the common electromagnetic prefactor, $T_{ij}=\tfrac12(|E|^2+|B|^2)\delta_{ij}-E_iE_j-B_iB_j$ and $T_{Ui}=-(E\times B)_i$. Direct substitution gives, even before averaging,

$$
 T_{ZZ}=T_{UU}=|f|^2+|g|^2,\quad T_{UZ}=|g|^2-|f|^2,\quad T_{xx}+T_{yy}=0 .
$$

For a quantum description the same quadratic identities apply to symmetrized second moments with a consistent linear reference subtraction on both sides. This requires the identification of the measured modes and of their stress, including smearing, normalization and reference. Positivity of each directional contribution after subtraction is a premise. A coincidence count by itself does not supply these moments.

At fixed $\kappa>0$, the two balance comparisons below therefore predict

$$
 X=\kappa(I_1+I_2),\qquad Y=\kappa(I_2-I_1),\qquad
 \boxed{M=2\kappa\min(I_1,I_2)} .
$$

Equivalently, if 10 measures the two individual null intensities $\rho_i$ in its own frame, $I_i=\rho_i(l_i\cdot U)^2=\rho_i(1-\cos\alpha)/2$. Use either measurement with its own errors. The lower bound vanishes as directions coincide or an intensity goes to zero. The frame construction is undefined at exact coincidence.

For any one ray of positive intensity J in U, with absolute axial direction cosine $r\le1$, the same comparison gives
$$
 M=\kappa J\left[(3r^2-1)/2-r\right]=\kappa J(3r+1)(r-1)/2\le0.
$$
A flat control gives zero. In contrast, equal instantaneous $f=g=x$ give $T_{UU}+T_{xx}=0$, no flux and $M=2\kappa$. A single null contraction along $U+x$ in [the earlier test](KICKS.md#three-local-tidal-readings) can thus miss a coherent pair.

## Exactly which finite balances would suffice

Use the [small-ball premises OPH-13 through OPH-17](../../../REQUIREMENTS.md#one-list-for-every-candidate) on this same source and event. For five matched fixed-volume comparisons of positive radius $\ell$, let $c=4\pi\ell^4/15$, $\eta>0$ be a common independent area coefficient, and $\kappa=2\pi/\eta$. Use the variations $s,a$ of matter entropy and area in the conventions of [the scalar residual identity](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L129-L149). Write T, G and R for the five readings of the stress, Einstein and Ricci tensors on the velocities above. Match perturbations and references throughout, or carry their differences in the errors.

For either linear combination $L=X+Y$ or $X-Y$ of a five-vector, $L(G)=L(R)$ by the tensor trace relation. The common vacuum reference also cancels. The scalar identity gives

$$
 \eta c [L(R)-\kappa L(T)]
 = L(s-2\pi c T)+\eta L(a+cG)-L(s+\eta a).
$$

Thus it suffices to establish **these two combinations** of the modular response, geometric area response and fixed-volume entropy balance. Absolute bounds $b_L,d_L,h_L$ on the three respective combinations before the factor $\eta$ give
$$
 |L(R)-\kappa L(T)| \le (b_L+\eta d_L+h_L)/(\eta c).
$$
Even a residual vector $(7,7,12,3,6)$ in common units cancels in both combinations. Such cancellation would justify just this prediction. It leaves other directions of the Einstein equation open. The existing [five-frame trace theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/FiveFrameTidalTrace.lean#L46-L82) uses different boosts for a different target. This deduction applies the scalar identity directly.

Use a fixed calibration from outside this comparison. In particular, establish the area relation from matched regions and geometry, independently of the desired free accelerations. The exact prediction assumes vanishing residuals. For bounded residuals use the larger of the two bounds for M, the minimum of the two branches. The weights of each branch are $63/160,27/160$ on the axial readings in one order and $-30/160$ on each transverse reading. A uniform absolute error $\epsilon$ per reading contributes at most $9\epsilon/8$, attained by opposite axial and transverse errors. Include frame, matching, exposure, finite-scale, non-geodesic and background errors as well. Compare intervals for the observed M, the field prediction and the single-ray ceiling.

## An additional polarization check

A time average of one ray switching between $+Z$ and $-Z$ can also give $M>0$. The first test alone cannot establish simultaneity, coherence or a microscopic field identity. The same readings carry two more combinations

$$
 D=\frac3{16}(2B_0-B_1-B_2),\qquad C=\frac9{16\sqrt3}(B_2-B_1).
$$

With zero net transverse time-space components of Ricci these give $(R_{xx}-R_{yy})/2$ and $R_{xy}$. Transverse energy flow can imitate the effect. For this check require the residual bounds above also for D and C, and independent control of the transverse components. The two-mode Maxwell source has no transverse flux. Its additional prediction is

$$
 D+iC=-2\kappa\langle(f_x+i f_y)(g_x+i g_y)\rangle .
$$

Here i simply packages two real components. An instantaneous classical pair satisfies $D^2+C^2=X^2-Y^2$. For classical averages with a common nonnegative exposure weight, Cauchy gives $D^2+C^2\le X^2-Y^2$. For subtracted quantum moments check the actual covariance assumptions before applying such a bound. A single ray alternating along the two axial directions gives $D=C=0$. Rotating g from x to y with $f=x$ at fixed unit magnitudes changes $(D,C)$ from $(-2\kappa,0)$ to $(0,-2\kappa)$ while leaving X and Y fixed. A resolved nonzero transverse result excludes the purely axial alternation under these controls. Zero can also occur for a pair averaging to zero cross moment. For independent absolute bounds $\epsilon$ on the three B readings, the error vector in $(D,C)$ has length at most $3\epsilon/4$, by checking the vertices of the error cube.

## A seven-reading control for transverse flow

Add two more groups with boosts opposite to the first and second transverse groups, giving readings $B'_0,B'_1$. Set

$$
 p_0=(B_0-B'_0)/2,\quad p_1=(B_1-B'_1)/2,\quad p_2=-p_0-p_1.
$$

The odd part of each transverse reading is linear in its direction and the three directions sum to zero. Thus replacing each $B_i$ by $B_i-p_i$ in D and C cancels arbitrary transverse flow. The mean is unchanged. These corrected combinations recover the two transverse components for **any** symmetric Ricci tensor. Use the corrected weights also in the balance bounds. With uniform reading errors the worst transverse vector error becomes $9\epsilon/8$. The two extra measurements allow the same test even when the old transverse combinations would be biased.

## Why five and seven are minimal for these tests

Even deciding $M>0$ exactly for **arbitrary symmetric forms** requires at least five such scalar readings. Take any positive case of a deterministic protocol and freeze the velocities probed on that run. Adding any multiple of a form invisible at those velocities leaves every answer, hence every subsequent choice, unchanged. Both $X+Y$ and $X-Y$ must stay positive for all multiples. Thus both vanish on the invisible perturbations and X and Y lie in the span of the measured rank-one forms.

The symmetric coefficient matrix of $X+Y$ is invertible. In the orthonormal basis $U,x,y,Z$ it has diagonal $(0,-1/2,-1/2,1)$ with only off-diagonal entries $1/2$ at UZ and ZU. Hence the probed velocities span four dimensions. In the span of their outer products, projection onto the entries UU, Ux and Uy has rank three. Indeed, a linear dependence would give a linear form in the velocity components $v_U,v_x,v_y$ vanishing on all those velocities after dividing by $v_U\ne0$. Both X and Y project to zero. Two independent kernel elements plus three image dimensions require at least five readings.

Recovering the four independent components X, Y, $(R_{xx}-R_{yy})/2$ and $R_{xy}$ requires four kernel elements under that same projection, hence at least seven readings. This uses only indistinguishability along a frozen transcript, so nonlinear processing cannot lower the counts. The seven-reading minimum concerns recovery of all four. Restricted source families can admit simpler decisions.

Run `python3 -IBS coherent.py` here. The reader checks the directed contacts, all ten symmetric coefficients, the field quadratics by polarization and the error weights. It also checks controls for unresolved switching, transverse flux and the earlier null test. **The first open measurement** is whether 10 resolves the two identified arrivals as overlapping, directionally distinct field signals on this law. The field response, fixed-volume comparisons and free triads are still required. The finite result is conditional on these premises.
