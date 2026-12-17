# A return measured by a home on the rim

[Exact placement and interval results](result.json) · [Replay](radar.py) · [Independent sector checks](test_radar.py) · [Entropy premise](../../loggate/README.md) · [Earlier gap test](../../loggate/rim/README.md)

**2a · Same release.** At 790 and 1118 an unread question at 1113 produces a detectable return. With two extra visits before that question, its signed response separates the transfer flag at 790–796 on **all 432 preparations**. Observer 0 can also read the four-arm mixture. The first possible detection dates stay fixed.

**2b · Same homes.** These two receivers sit on the boundaries of two fitted balls centred at 1113. Under static, spherically symmetric conformally flat optics a prompt centre reflection timed on the rim observer's own proper clock gives $A=\pi T^2$. The recorded returns count contact visits. Their conversion to that proper light time is open. Without angular symmetry all 19 home clocks and even the 171 inter-home lengths leave both areas free at fixed proper radii and volumes.

## Occupied boundaries

Use v5 job 20261216-v5-r13952-02, Level 202 [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. Add 1597150000 to short names. Keep the [joined chart](../../join/README.md), the [monitored regions](../../contraction/README.md) and their common 1113 reference. Choose the **closed** optical ball through its last included home. Exact squared distances put every other named home strictly inside or outside as claimed. These radii are fitted. No measured signal duration was used in the fit.

| Sector at 1113 | Inside, including boundary | Rim clock | Fitted radius L | Shared contact |
|---|---|---|---:|---|
| late tree, omit 0,3 | 790,1113 | 790 | 0.497985705 | 4 |
| separating tree, omit 0,6 | 790,1113,1118 | 1118 | 0.999939148 | 3 |

The [single-site clock check](../../calibration/single/README.md) on the separating tree recognizes return 13 from independent neutral readings. This is local contact 26 at 1113 and 790 and contact 39 at 1118. The recorded hidden-stop windows and hashes appear in the certificate. The present return uses the **shared contact** axis, with no conversion of a whole local list to a journal tick.

## A comparison from the rim, on the entropy preparations

1. Prepare the same −4 charged sector used for the [exit survey](../../contraction/survey.py), tag 1 at 1113 among labels 5, and a fixed signed profile. After a full list retain a sharp sighting at the chosen rim. Its probability exceeds 0.24750 on the first tree and 0.12398 on the second. Keep the charge-displaced links in that branch. A reset to blank links would change the comparison.
2. Call the next shared contact visit 0. On matched copies, immediately after visit $d$, 1113 either asks whether the tag is there and discards the answer, or makes no measurement. No earlier mark is made. At visit $d+1$ the rim home asks its own terminal tag question. Compare the first probability with the second, $\Delta_d=P_{\rm on}-P_{\rm off}$.
3. The shared link is a bridge and occurs once per list. Until its next occurrence the two sides cannot transmit this intervention. In the one-tag tree representation, all intervening gates are block diagonal across the cut. Tracing out the centre answer leaves all earlier rim probabilities unchanged. At the next contact let $b,c$ be rim and centre, $v$ the tag amplitudes just before the question and U the return from just after one shared contact to just after the next. Then $r=U_{bc}v_c$, $l=(Uv)_b-r$ and $\Delta_d=-2\operatorname{Re}(\bar l r)$. This is a statement about two terminal frequencies on fresh copies.

All 2,592 contrasts for $d=0,1,2$ over the 432 profiles and both trees are nonzero. The smallest absolute value exceeds 0.0002494. Thus the first changed visit is exactly $d+1$ on these copies. The contrasts at $d=2$ have the following enclosing ranges.

| Rim | $J=0$, $E_{11}=0$ | $J=1$, $E_{11}=-3$ |
|---|---|---|
| 790 | [−.043318,.134401] | [−.105539,−.103923] |
| 1118 | [−.033023,.025633] | [−.079127,−.042350] |

These are pure-profile statements. In particular all 98 pairs holding the other 15 links fixed have the signed decrease. At 1118 the same comparison singles out the archive-matched 340 with gap greater than 0.0001267858 from every other profile. At 790 the archive and its $E_{15}$ control coincide at this precision. Terminal probabilities known to within $0.00003$ each would suffice for the 1118 separation. These are predicted readings with 192-bit interval arithmetic. No new shot counts were taken. Direct exponentiation of the v5 sector on the four registered arms verifies both probabilities and the preceding silence.

**Mixtures.** On the accepted 1118 preparations order the fields 347,346,341,340 as $(J,B)=(00,01,10,11)$ with $E_{15}=-4B$. The four by four matrix with rows one and $\Delta_2,\Delta_3,\Delta_4$ has determinant above 0.000037 and inverse infinity norm below 134. Thus the three comparisons identify every mixture over these arms. A contrast error $\epsilon$ gives component error at most $134\epsilon$ at fixed calibration. The unused $\Delta_5$ equals the following combination up to rounding,
$$
 .142795641+.019699027\Delta_2+1.615869407\Delta_3+.462319012\Delta_4.
$$
This is an internal algebraic prediction, checked against direct propagation. Selection efficiencies must be held fixed or divided out to report preselection proportions. On these four arms the 1118 efficiencies agree within $10^{-12}$. The certificate stores probability entries as integers divided by $10^{12}$ with rounding error below one grid unit. The paired-change arrays give counts certified positive and negative and the extreme paired changes rounded in that scale.

## What the clocks actually constrain

There is a sharp independent timing bound for the outer pair. In the [registered consultation order](../../../diamonds/README.md) 1113 and 1118 have reciprocal threshold one for their complete chains, through counts $N=13951$ and $N+1$. Suppose the two chains have affine optical dates in a stationary light-cone chart. In units of the 1118 increment write these dates as $n+e_n$ and $n$, with $e_n=b+(q-1)n$ at 1113 and optical separation $\ell$. Each same-count pair is incomparable. The 1113 event lies between the two neighbouring 1118 events in the causal order. Therefore
$$
 |e_n|<\ell,\qquad e_n\le1-\ell,\qquad e_n\ge\ell-1\quad(n\ge1),
$$
where only the last inequality needs $n\ge1$. The first two alone give $|q-1|<1/N$ by the span of $e_0,\ldots,e_N$. This is sharp on these two chains. Take $\ell=1/2$ and $b=-N(q-1)/2$ for any rate in this open interval. With a separately fixed $\ell$ the last two inequalities give $(N-1)|q-1|\le2(1-\ell)$. This constrains optical increments. If the two proper durations per record are unknown, the ratio of those durations remains a factor in the lapse. The 790 home is present in the joint chart without a complete eighth chain. No such precision is assigned to it.

## The one local duration that would measure area

Assume static optics $ds^2=\Omega(x)^2(-dt^2+|dx|^2)$, unit signal speed, a fixed sphere of optical radius L and a prompt centre reflector. Use proper time between emission and return at a stationary rim home. Radial light takes coordinate time $2L$. At direction n the measured duration is $T(n)=2L\Omega(L,n)$. Consequently
$$
 A=\frac14\int_{S^2}T(n)^2\,d\omega=\pi\langle T^2\rangle.
$$
For spherical symmetry **one rim-side round trip** suffices. It removes the need to synchronize two clock origins or determine the centre's rate. A known reflector latency may instead be subtracted in rim units. An unknown fixed latency cannot be removed by differencing extra waits alone. The observed dates $1,2,3$ are compatible with many sub-visit flight times. Reading one visit as an exact source-independent proper flight in both arms of a given tree would predict zero area change, despite the signed response.

On the [entropy comparison](../../loggate/README.md) with fixed proper volume, a common positive coefficient $\eta$ and the same coarse flag, the conditional test is
$$
 \eta\pi(T_0^2-T_1^2)=s,\qquad s=\log(m_1/m_0).
$$
Here the subscripts denote the two conditional arms at one rim. Use the mean square for varying times. For a differentiable single geometry versus the fraction p, the corresponding requirement is $\eta T'=-s/(2\pi T)$. At the flat reference $T=2L$ and $s=\log(4/3)$ this gives $\eta T'$ of −0.0459712 and −0.0228944. The ratio of fractional slopes is 4.031933786 in the displayed order. This value uses the selected occupied radii. Neither a common proper calibration nor a physical volume match follows from the counted home volumes. The new comparison would test the geometric implication once the same time and volume measurements are identified.

## Why even a clock on each rim can miss the change

Allow angular dependence in the same static conformal class. The following construction preserves both proper volumes, both proper radii, every home clock and even all 171 inter-home proper distances. It changes the areas independently.

Use Euclidean radius r from 1113. At each occupied radius $L_i$, use the patch $|r-L_i|<1/20$, $|n+e_x|<1/20$. The certificate checks by integer projection that each named straight segment stays more than 0.19 from each of the two points at radii $1/2$ and 1 on the negative x-axis. Each patch lies within 0.11 of its corresponding point. Both avoid every segment.

Choose a nonnegative smooth angular bump h supported inside the patch directions with positive integral. At each radius take smooth radial bumps supported in its interval, with $f_i(L_i)=0$, $f_i'(L_i)=1$, and $g_i$ positive on a smaller interval strictly below the rim and zero elsewhere. Set
$$
 u=r+h(n)\sum_i(t_i f_i(r)+a_i g_i(r)),\qquad \Omega=|\nabla u|_{\rm Euclidean}.
$$
For small parameters $\partial_r u>0$, the metric is smooth and flat near the centre. In the spatial metric $|\nabla u|_{\rm proper}=1$ away from the centre. Every curve from the centre has length at least u, and following the downward gradient reaches the flat core and attains this bound. Thus u is the true distance. Both spheres are still proper distance spheres at precisely $L_i$. All named straight segments remain shortest. Any competitor entering the compact support pays a strictly positive Euclidean detour, uniformly for the finite set of pairs. Sufficiently small perturbations cannot overcome it. All null dates are unchanged by conformal rescaling and the clocks sit where $\Omega=1$.

The proper volume below $L_i$ is the integral of $\Omega^3$ over the same coordinate ball. Its derivative in $a_i$ at zero is $-6\int h\,d\omega\int r g_i(r)\,dr\ne0$ by integration by parts. The two by two volume Jacobian in the a variables is triangular. The implicit function theorem holds both volumes exactly fixed while varying $t_1,t_2$. On each rim $\Omega=1+t_i h$ and $A_i=L_i^2\int(1+t_i h)^2 d\omega$. The derivatives have independent signs. This ambiguity is kinematic. It assumes no gravitational field equation. In this broader class the angular mean square above, or an equivalent calibrated area reading, is the missing scalar at each rim.

## Replay

From the RER root with NumPy, SciPy, NetworkX, python-flint and pytest, run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.common.lapse.rim
.venv/bin/python -B -m "$p.radar"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true \
  model/candidate_laws/reciprocal_seam_v5/research/holography/common/lapse/rim
~~~
