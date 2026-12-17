# How much expansion can the recorded passages admit?

**2a · Local signal.** On two seven-station v5 guides, a sender chooses whether to measure its load once. The outcome stays at home. The remote observer's terminal load probabilities reveal the choice. The three observers can align the two experiments using undisturbed local measurements and then predict **all 15 first changes** on the second route. One change in how the centre marks a passage breaks agreement.

**2b · Conditional growth bound.** If those first changes bracket prompt optical access, the senders and receivers are comoving, and successive marks of L have constant proper duration $\delta_L$, any noncontracting scale factor satisfies
$$
a(L_{528})/a(L_{21})<7/5.
$$
An exponentially expanding model then needs $H\delta_L<0.000655892139$ by the stronger timing test below. It requires no clock conversion at the relay. **The readings do not select positive expansion.** One fixed triangle fits the first-change brackets for every $0\le H\delta_L\le10^{-4}$, including static space. A separate phase test rejects identifying every observer's own dephased local-hit reference with a common proper unit on this instrument. It gives a way to share one selected modular beat.

[Contact projection](contacts.json) · [Terminal readings](pulses.json) · [Phase comparisons](phase.json) · [Bounds](bounds.json) · [Lean inequalities](Transfer.lean) · [Independent checks](test_transfer.py)

## What is measured

Use [v5 Level 202](../../../../cloud/receipts/level202-r13952/manifest.json), radius 13,952, job 20261216-v5-r13952-02, seed 2026120202, shot 0. The manifest SHA-256 is `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The archive supplies the contact registration. The loads below are **simulated follow-ups**, using the [v5 recorded primary and free release](../../../../SPEC.md#release-and-detection). We keep the same endpoints and route selection as the two phase and motion panels. In station order these are

| Guide | L | 1 | 2 | Observer 0, C | 4 | 5 | R |
|---|---|---|---|---|---|---|---|
| via $A_1$ |1597150796|1597150785|1597151106|1597151118|1597151119|1597151117|1597151114|
| via $A_2$ |1597150796|1597150785|1597151106|1597151118|1597151113|1597151115|1597151114|

The [reader](pulses.py) checks both sides of every contact and recovers their order from sealed priorities. Number the six edges from zero along the path. The two orders are $(1,0,2,3,4,5)$ and $(4,5,3,1,0,2)$. Keep a common fixed exterior, one neutral label 4 at L, all other holders empty and zero internal flux. Make one recorded primary pass. It leaves equal probabilities at L and 1 on different tapes. Release each tape separately. A gate on its two active amplitudes is
$$
\tfrac12\begin{pmatrix}1-i&1+i\\1+i&1-i\end{pmatrix}.
$$
This is the exact v5 swap exponential in this sector. Disjoint gates commute. The number of disjoint layers differs between routes.

Each endpoint marks its own service. C marks its service toward R. Label the first such passage after primary by 1 at each holder. A trial stops at a named receiver's mark. On matched copies the sender either does nothing or makes one sharp local load measurement at an earlier mark and discards the outcome. This supplies a local intervention with no change to subsequent offers. All other propagation is unmonitored. Repeating the trial at a different stop requires a fresh copy.

Let $v$ be the amplitude at the receiver on an undisturbed tape, $u$ the sender amplitude at the challenge, and $K$ the transfer from there to the receiver. The two alternatives after a read contribute $|uK|^2+|v-uK|^2$ in place of $|v|^2$. Average over the two tapes. The test uses the terminal probabilities. Integer arithmetic also checks that $K$ vanishes at every preceding sampled mark after the challenge. A nonzero $K$ with cancelling interference would make this test inconclusive. Each first nonzero transfer here gives a detectable change. For instance L at 16 changes the first R reading by $-0.001134461672$ (undisturbed minus measured), and L at 528 gives $+0.0030518$ to seven decimal places.

These are computed means rounded to $10^{-12}$. The smallest resolved absolute change exceeds .00113. Error at most .0002 per probability would keep the first changes distinct with an absolute difference threshold of .0005. Zero transfer before them follows from the gate support. A finite experimental null alone would supply a sensitivity limit.

## Match the clocks before reading the signals

For each observer compare **only** its undisturbed loads at marks 4 to 19 with the second guide over integer shifts from $-3$ through 3. Only $(s_L,s_C,s_R)=(0,1,2)$ match, with every rejected shift missing by more than .125 on a comparison. Marks 64–66 and 528–530 also agree. For a first change at $j$ after a challenge at $i$, predict the second label difference by adding $s_j-s_i$.

| Direction | First guide | Second guide | Second guide using C after both contacts |
|---|---:|---:|---:|
| L to C |2|3|2|
| C to R |1|2|2|
| R to L |5|3|3|
| L to R |2|4|4|
| R to C |3|2|2|
| C to L |2|1|2|

Both guides give the same first changed **probabilities**, including the extra relay trials, after matching the marks. This is a retrospective check with settings selected on these guides. The first three lags sum to eight in either matched experiment. Marking C only after both contacts gives eight versus seven, impossible under any three integer origin shifts.

There is a structural reason. For each edge in the first sequence match occurrence $n$ to $n+d_j$ in the second, with $d=(0,0,0,1,2,2)$. The relative order of all occurrences on incident edges is then the same. Extra initial contacts in the second guide involve only vacancies before they receive any influence from the left. The remaining differences are permutations of disjoint operations. The correspondence preserves the designated local loads and their interventions. In the control C selects a different side of its second contact. This argument compares marks in separate preparations. It gives no simultaneous external clock.

## Can the observers share modular units?

[Phase reader](phase.py) · [Earlier hit-mixture construction](../../../../../reciprocal_seam_v4/research/carrier_motion/pace_clock.md) · [Surface history reconstruction](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean)

The phase calibration uses the same v5 guides on **separate coherent calibration copies**. The supplied uniform neutral mode $u$ and the normalized contrast $q_i=(e_i-u/\sqrt7)/\sqrt{6/7}$ at the sending station give the four launches $(u+zq_i)/\sqrt2$ for $z=1,i,-1,-i$. From the destination's occupations form
$$
m_n=\tfrac17+\tfrac{\sqrt6}{2}\left[(p_1-p_{-1})+i(p_{-i}-p_i)\right].
$$
Because every gate fixes $u$, these are the complex transfer entries from the chosen local marks. The pilot comparison requires coherent launch access. Its setting can change the initial remote load. Only the discarded local measurement above serves as a causal message.

At a single station $m_n=\sum_k w_k\lambda_k^n$ with $\lambda_k=e^{-i\omega_k}$. The first fourteen local comparisons give an invertible seven-by-seven Hankel matrix. Solve $\sum_{k=0}^7 c_k m_{k+j}=0$ for $0\le j<7$ with $c_7=1$. There are at most seven modes here, so the roots of $p(z)=\sum c_k z^k$ are all the visible phases. The coefficients of $\sum w_k/(z-\lambda_k)$ at infinity give the weights by residues. The receipt stores the resulting rational polynomials in $\tan(\omega/2)$ with seven isolated simple roots and strictly positive weights. It uses exact pilot means, with no statistical precision claim for estimating the roots from noisy data.

At C and R independently, measure the pilot from L for seven local lags. A Vandermonde solve with that receiver's own frequencies gives coefficients $b_k$. The two marks in a passage can differ. If $V_i$ is the unitary up through the local mark, and $v_k$ is the mode at a common cut, $b_k=(V_jv_k)_j\overline{(V_Lv_k)_L}$. Thus
$$
w_{L,k}=|b_k|^2/w_{j,k}.
$$
All seven weights of L return within $10^{-10}$ on both guides. The local and cross predictions at lags 16, 18, 21, 528, 532 and 535 also pass within $10^{-10}$. Reversing the sign of all local phases misses the complex reading at 16 by more than .11 at every station.

**Operational reference.** Prepare a local hit at L and randomize its free wait. For each distinct positive phase gap $g<\pi$ put $m=\lfloor\pi/g\rfloor$. Use waits $0,m,m+1$ with weights proportional to $\sin g,-\sin((m+1)g),\sin(mg)$. The three phase vectors sum to zero with these weights. Convolve over all gaps. This gives a finite mixture supported through 86 returns whose off-diagonal terms vanish. The observer can average the terminal statistics on copies with those waits. The reference has diagonal $w_{L,k}$ in the measured modes.

On a two-line comparison the modular action $O\mapsto \rho^{is}O\rho^{-is}$ agrees with the returned Heisenberg action for
$$
s_{ij}=(\omega_j-\omega_i)/\log(w_j/w_i)
$$
on the principal lift. With L's first line and zero mode the three observers therefore share a calibration of **0.31437703312 modular units per passage**. It is a selected beat on that comparison algebra. No step of the reconstruction equates the modular action on the entire guide to physical time. Different lifts, references and conversions remain possible.

**Control.** If C and L use the twirl of their own hits separately, the smallest larger-to-smaller ratio of absolute periods among all $21^2$ pairs of two lines is **1.0054088422**. This includes reversed orientations. For prompt transfer in a noncontracting comoving fit, C at 16 misses L at 17 and C at 528 reaches L at 530. The conformal span of L must be longer by subtracting the miss from the hit. If L starts its interval earlier it also ends later. Otherwise $d\eta/dt=1/a(t)$ is nonincreasing, so the later optical span requires a longer proper duration. Thus $512\delta_C<513\delta_L$. Reversing the roles forces $512\delta_L<513\delta_C$. The interval calculation rejects all 441 own-hit assignments under a single common conversion, even allowing independent relative errors of .15% in each period. Different station gains or nonprincipal lifts are outside this exclusion. Sharing L's reference passes this test.

## What would distinguish expansion?

[Optical brackets](bounds.py) · [Clock and volume comparisons](../README.md) · [Scalar diamonds](../../diamonds/README.md)

Take a common scale $a(t)>0$, unit signal speed in comoving conformal coordinates, and a fixed reciprocal optical length $d$ between the two stations. Identify the measured bracket with the earliest allowed influence, so the preceding miss means optical gap $<d$ and the hit means gap $\ge d$. This is a **physical calibration premise**. A scheduled gate can delay a signal. No ambient optical miss follows from a guide miss alone.

On the matched labels use two independent trials per row. The middle event serves once as receiver and once as sender on separate copies. We need reproducible dates and no asserted turnaround.

| Reference | Two misses | Two hits |
|---|---|---|
| L | L16 → R17 → L21 | L528 → R530 → L535 |
| C | C16 → R16 → C18 | C528 → R529 → C532 |

For L the early conformal interval is strictly below $2d$, the late one at least $2d$. Conversely, when the latter interval is longer, choose $d$ as half that interval and put the two relay readings at the two optical midpoints. Hence the comparison is sharp for those four inequalities with the relay dates free. With equal proper durations at L and $a$ nondecreasing,
$$
\frac{5\delta_L}{a(L_{21})}\le \Delta\eta_{\rm early}
 < \Delta\eta_{\rm late}\le \frac{7\delta_L}{a(L_{528})}.
$$
This proves the stated growth bound. C alone gives the ratio bound 2 between its 18th and 528th marks.

For the expanding de Sitter hypothesis $a\propto e^{Ht}$ and $h=H\delta_L>0$ the exact constraint is
$$
1-e^{-5h}<e^{-512h}(1-e^{-7h}).
$$
The ratio of late to early integrals decreases strictly from $7/5$ to zero, since increasing $h$ suppresses every late contribution more than every early one. The unique positive crossing is between .000655892138 and .000655892139. Allowing 1% relative errors independently in the three durations, replace 5 and 512 by .99 times their values and 7 by 1.01 times its value. The upper bound becomes .000701802234. For C the exact crossing is between .001351165874 and .001351165875.

**Compatible alternatives.** In units of a common fitted proper period, let L16, C16, R16 have epochs $0,.1,1.4$ and the comoving lengths LC, CR, LR be $1.5,1.5,2.85$. These form a triangle. For any $h\in[0,.0001]$ the integral from a launch $t\ge0$ to a hit $s>t$ lies between $(s-t)(1-s/10000)$ and $s-t$. All hit and preceding miss inequalities have margin exceeding .112. This is an existence check, with fitted epochs and lengths. The shared clock and signal comparisons alone leave this whole static-to-expanding family. Independent light access, proper clock rate and identification with the scalar diamond events remain open. The marks on these guides are distinct from the seven first-delivery journals.

## Reproduce

From RER use the committed projection. To re-extract, pass `--archive /path/to/observations/level202-r13952` to the first command. The sparse extraction checks manifest identity, file sizes, named keys and reciprocal contact records. It relies on the [campaign audit](../../../../cloud/RESULTS.md) for whole-array integrity.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.clocks.expansion
d=model/candidate_laws/reciprocal_seam_v5/research/holography/clocks/expansion
.venv/bin/python -B -m "$p.pulses"
.venv/bin/python -B -m "$p.phase"
.venv/bin/python -B -m "$p.bounds"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Transfer.lean")
~~~
