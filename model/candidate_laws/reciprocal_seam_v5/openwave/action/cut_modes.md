# Does the electric price depend on spatial frequency?

**2a · What the observers infer.** Three spatial modes appear to have
strengths .020126, .005895 and .003453 per squared charge. Removing the
effect of the measured cuts gives **.01178926 on all three**. The test
allows a general real symmetric quadratic price, including interactions
between links. It also recovers the relative signs without preparing a
phase standard. On a new exterior and a different launch, observer 0's
predicted negative-charge rate is **.285934**. A rising price that
preserves every release on the reference exterior gives **.478687**.

[Simulation and inverse](cut_modes.py) · [Probabilities](cut_modes.json) ·
[Controls and precision](test_cut_modes.py) · [Registered action](README.md)

## Four homes and three cut readings

**2b · Scope.** Use the [seven-receiver World registration](../world/README.md)
of v5 job `20261216-v5-r13952-02`, shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Along the line add 1597150000 to **1115, 1113, 1118, 1106**. Number these
seats 0 to 3. Seat 2 is observer 0. The independent
[echo survey](../echo/survey.json) gives all twelve directed segment
lengths in additional sender visits, equal to the seat differences in
absolute value. Depths 3, 6, 15 order the three links from left to right.
In a complete continuing list the ends count one contact each and the
inner homes two. Use fresh copies for each stop, counting every launch.
These are simulated follow-ups with isolation, stocks, work, exterior
fields and matched stops supplied. The archive fixes the registration.

Here “line” means the isolated contact path. In the [four World
projections](test_cut_projection.py) every receiver sees seats 0 and 1
coincide in two charts and separate in two. The path bends in all four.
The modes below use the echo ruler. Interpreting them as physical
wavenumbers would require a separate distance calibration.

Place a 5 at seat $x$ among three 4s. Park three positive 1s outside,
with $n_i$ attached to seat $i$. Use held branches through (1112,1114)
as two leaves, (790,796,785) in series, (1119,1117) in series and
(1107,1104,1105) with the last two off 1107. The four disjoint sets of exterior
sites and their contacts are verified on the same panel. Unused sites can be neutral. The
outward field into a branch is minus the charge parked beyond that cut.
The branches supply boundary conditions only. Activate only the three
internal links. In declared thirds the rightward readings are
$$
 S_j=\sum_{i\le j} n_i,\qquad E_j(x)=S_j-3[ x\le j ].
$$
On separate setup copies check all three electric readings against
the charge sums. The
[primary](../../SPEC.md#primary) preserves the singles. The field
update keeps this relation at each exchange. No intermediate position
or field is read on a continuing copy.

## Reconstruct the action

On one visit to link $j$, test the family of actions
$$
 L_j=\tfrac i2(\psi^\dagger\dot\psi-\dot\psi^\dagger\psi)
 -g_j \psi^\dagger [ I-P_j+\operatorname{diag}_x U(x)]\psi,
 \qquad U(x)=W_x+E(x)^T K E(x).
$$
Here $P_j$ swaps seats, $K$ is in exchange units and $W$ is an unknown
fixed price per location. Use the same $U$ during waits. Varying
$\psi^\dagger$ on unit comparison intervals gives the exponential of
this generator. The [specified dynamics](../../SPEC.md#release-and-detection)
reduce exactly to this family because the four locations fix the links.
The decoder takes neither the value nor the locality of $K$ as input.

1. **Exposure.** Start at $j+1$ and ask at $j$ just after link $j$'s
   first visit. Earlier visits saw identical labels. First use a 2
   among 1s, with exterior charges $(−3,−3,1,1)$. The charge does not
   move. With no colour detuning the label switch reads $\sin^2g_j$.
   Each gives .5. Allow separate $0<g_j<\pi/2$ transferring across
   preparations. This tests neither an absolute time nor the lift.
2. **Magnitude.** Repeat with the 5 and ask for charge $−3$.
   Write $t_j=(U(j)-U(j+1))/2$. The two-order matrix after subtracting
   its scalar is $g_j(t_j Z-X)$, hence
   $p_j=g_j^2\operatorname{sinc}^2(w)$, $w=g_j\sqrt{1+t_j^2}$.
   The observed $p_j>.4996$ excludes $w\ge\pi$. Decreasing sinc
   on the first lobe gives $|t_j|$.
3. **Signs.** Use four exterior settings $n^{(i)}=e_3+2e_i$ and the
   three midpoints with $n^{(3)}$. Each $t_j$ is affine in $S$. Thus
   $4t_{\rm mid}^2-t_i^2-t_3^2=2t_it_3$, where subscripts here
   denote settings. To fix the three reference signs start the 5 at
   seat 0 on $n^{(3)}$. After two lists observer 0 at its fourth
   contact reads .252174. For each sign choice set $U(0)=0$ and
   $U(j+1)=U(j)-2t_j$. The positive triple gives the reading and
   each other choice predicts below .165. This uses interference
   on unmarked visits. It assumes the active diagonal and idle
   prescription above.
4. **All nine coefficients.** Moving two parked charges one seat to
   the right changes only $S_i$, by $-2$. Since
   $t_j=\mathrm{constant}_j-3(K S)_j$,
   $K_{ji}=(t_j(n^{(i+1)})-t_j(n^{(i)}))/6$. This cancels $W$.
   The measured matrix agrees with $I/(27\pi)$ within $10^{-12}$.
   Symmetry and equality of the diagonal entries can each fail.

## Three independent spatial questions

Let $D$ take a four-seat potential to successive differences in the
echo ruler. The modes of $DD^T$ have angles $k=\pi/4,\pi/2,3\pi/4$
per link and eigenvalues $\lambda=2-\sqrt2,2,2+\sqrt2$. For a unit
edge mode $v$, charge divergence $\pm D^T v$ has norm $\sqrt\lambda$.
Hence the coefficient per squared normalized charge is $v^T K v/\lambda$.
The inverse factor of $\lambda$ follows from the measured flux balance.
It accounts for the apparent factor of **5.83** between the extreme
charge responses. The mode matrix uses linear combinations of the
measured price differences. No fractional stock or continuously tunable
wave is assumed. The basis describes static variations on this finite
line. It does not establish physical scattering momenta.

## One forecast, a control and an ambiguity

Put all three positives in branch 1. The price differences are
$(3t(n^{(1)})-t(n^{(3)}))/2$. Supply 0644 on the line. The first
primary contact forms $(4544-5444)/\sqrt2$ with the matching link
change, for either private record. At its sixth continuing contact
observer 0 counts the negative charge. The forecast and the full
release agree within $10^{-11}$. No sharp reading on this exterior
enters the forecast.

For the counterexample let $K'=\bar K(I/2+DD^T/4)$ with
$\bar K=\operatorname{tr}K/3$. Its mode prices increase from .007621
to .015957. Add $E(x,0)^T(K-K')E(x,0)$ to $W_x$, where 0 denotes
$S=0$. This fixed correction preserves **every** reference evolution.
The seven settings recover the nonconstant matrix when run on this
control. The held birth distinguishes it by .19275. A separate control
rescales the three exposures by .92, 1.07 and 1.13 and recovers the
same original $K$. If $W$ can instead follow the parked charges, the
same correction evaluated at each $S$ hides any $K'$ on every trial.

Thus unlike a [delayed response](feedback.md) this checks the full
instantaneous quadratic price on three independent spatial modes.
It bounds variation inside this class. OW-23 still needs an intrinsic
change with physical scale and a threshold tied to the lightest charged
excitation. Additional dynamical channels, preparation dependence and
the conversion of the echo ruler remain open.

## Sensitivity

Allow $10^{-7}$ absolute error per input or held probability. The
colour rates give $|\Delta g_j|<2\,10^{-7}$. For $w<.8$ the magnitude
of $\partial p/\partial(t^2)$ is
$g_j^4\operatorname{sinc}(w)\int_0^1 x^2\operatorname{sinc}(wx)dx>.098$.
Larger $w$ is excluded by the rates. The derivative in $g_j$ at
fixed $t$ has magnitude at most one. Thus $t^2$ has error below
$3\,10^{-7}/.098$ and $|t|$ below .00009 in absolute error, using
the smallest nominal magnitude .01768 rounded down. Even six times the
error bound on $t^2$ is below every product contrast. Each entry error
in $K$ is below .00003. The operator norm error is below .00009, so the
maximum difference of mode prices is below .00018.

After scalar subtraction, a visit generator changes in norm by at most
$|\Delta g_j|+\sum_k |\Delta(g_j t_k)|$. Integrate the unitary
difference and sum over visits. The resulting probability errors
including detector allowance are below .0014 at sign selection and
.004 on the held setting, allowing a factor two on the extrapolated
$t$. These are resolution requirements on calculated probabilities.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.action
.venv/bin/python -B -W error -m "$p.cut_modes"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_cut_modes"
~~~
