# Ten paired clocks test both nonlinear equations throughout a region

[The phase comparison](../modtime/README.md) targets the clock ratio. The [two-launch observable](../radar/COMMUTATOR.md) gives an independent tidal test with unknown clock scale. Matching physical launches and comparing rates between opposite drives remain prerequisites.

**2b · Conditional equivalence.** Ten pairs of light-cone measurements and the variation of the local ratio of two proper time readings suffice to test the full Einstein–scalar equations at an arbitrary matched event. The ten comparisons determine the scalar potential and its force separately. An eleventh comparison is available as a check. No central symmetry, de Sitter subtraction, small scalar amplitude or assumed spatial profile enters this test.

**2a · Status.** These are required physical measurements. The [calibrated v5 source](MASK.md) is available on the H, D and B fork 204 follow-ups, Level 202 job `20261216-v5-r13952-02`, shot 0, [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. No matched proper-time ratios or small-light-cone data have been identified on that fork. The [independent numerical controls](test_reversal.py) evaluate local metrics with and without the field equations. They are geometric tests of the implication.

[Reader](reversal.py) · [Lean inference](Reversal.lean) · [Central comparison](BALANCE.md) · [Vacuum determination](VACUUM.md) · [Scalar model](README.md)

## Reconstruct the field from ratios

Identify events, tangent directions and emission–reception links independently in two opposite preparations. Require smooth Lorentzian metrics $g_+,g_-$ calibrated in one system of units, the same time orientation and conformal cones under this matching. Check that the proper interval ratio $\rho=d\tau_+/d\tau_->0$ is the same for all matched timelike vectors at each point. Equivalently $g_+=\rho^2 g_-$. Ten independent squared-norm probes suffice to check an equality of these symmetric forms once vectors are identified, with further probes available as controls. Put
$$
 \phi=-2\log\rho,\quad \hat g=\rho^{-1}g_+=\rho g_-,\quad
 d\hat\tau=\sqrt{d\tau_+d\tau_-}.
$$
Then $g_\pm=e^{\mp\phi/2}\hat g$. This is a reconstruction from the paired readings. Attributing it to a physical scalar in v5 requires the pairing and coupling hypotheses. A direction-dependent ratio or an arbitrary pointwise resetting of time units invalidates the construction.

Take the ten [unit directions](../../scopes/Window.lean) in a $\hat g$ orthonormal frame. For four independent paths (indices 0, 1, 3, 5), measure $-2\,d\log\rho/d\hat\tau$. Solving the four linear equations gives the covector $v=d\phi$. Thus for every unit $n$ we know $\nu_n=v(n)$ and $w_n=|v|_{\hat g}^2+\nu_n^2$, the spatial norm squared in that frame. This needs only first derivatives of the ratio. Acceleration of the comparison paths does not enter that derivative.

An alternative would be to infer the same ratio from independently calibrated local four-volumes. [The activation count test](COUNTS.md) fails for equal weight per active receipt, even allowing two free constants.

## Two equations from the same pairs

Use freely falling emitters with these initial directions on each side. Allow the paths to separate after the comparison. Take the [raw small-cone readings](VACUUM.md)
$$
 C_n^\pm=3\lim_{r\to0}\frac{\overline{N_\pm^2}-1}{r^2}
 ={\rm Ric}(g_\pm)(n_\pm,n_\pm),\qquad
 n_+=n/\sqrt\rho,\quad n_-=n\sqrt\rho .
$$
In each preparation receivers hold their measured area per emitted solid angle at $r^2$ on successive pulses. Use three orthogonal axes with both senses, or the full angular mean. All readings remain local to the emitter. In units of the reference length form
$$
 E_n=\tfrac12(\rho C_n^++C_n^-/\rho),\qquad
 O_n=\tfrac12(\rho C_n^+-C_n^-/\rho).
$$
At that event test exactly
$$
 \boxed{
 \begin{aligned}
 U(\phi)&=\nu_n^2+\tfrac18w_n-E_n &&\text{for each of the ten directions},\\
 U'(\phi)&=\tfrac23\left(\tfrac89\sum_{i=1}^6 O_i-\tfrac{28}{3}O_0\right).
 \end{aligned}}
$$
For the specified model $U=3-9\phi^2+8\phi^4$, $U'=-18\phi+32\phi^3$. Dimensional rates require both right-hand sides in inverse length squared and the chosen conversion of the potential to those units. The tests can also estimate the two functions independently and check whether the second is the derivative of the first across different records. This would constrain the previously free nonlinear part of the potential.

## Proof and separating controls

All derivatives in this calculation use $\hat g$. For a conformal change $e^{2f}\hat g$, the connection increment is $\delta^a_b f_c+\delta^a_c f_b-\hat g_{bc}f^a$. Contract its derivative and quadratic terms in four dimensions with $f=\mp\phi/4$. This gives, before imposing either equation,
$$
 {\rm Ric}(g_\pm)={\rm Ric}(\hat g)
   +\tfrac18(v\otimes v-|v|^2\hat g)
   \ \pm\left(\tfrac12\hat\nabla^2\phi+\tfrac14\hat g\hat\Box\phi\right).
$$
The factors of $\rho$ in the averages convert both readings to contractions with $n$. The even correction is $w_n/8$. The trace of the odd tensor is $3\hat\Box\phi/2$. For any symmetric tensor $S$ sampled at the rest normal and six axial boosts, summing opposite probes removes the mixed terms. The trace is $8\sum_{i=1}^6 S_i/9-28S_0/3$. Thus the second test is precisely $\hat\Box\phi=U'(\phi)$. The first ten tests give zero contractions of
$$
 {\rm Ric}(\hat g)-d\phi\otimes d\phi-U(\phi)\hat g .
$$
They force that tensor to vanish by the [OPH ten-normal bound](../../scopes/Window.lean). Conversely the field equations imply all the tests. [Reversal.equations](Reversal.lean) checks the finite inference with conformal matching and the curvature identity supplied. This is Einstein gravity in the canonical variables, equivalently the [stated scalar–tensor theory](README.md#2b--a-dynamical-completion-and-its-limitation) in the measured variables. It is not a derivation of a minimally coupled material stress for the measured metric.

The first equation needs ten independent scalar contractions in the class of unrestricted symmetric Ricci tensors at a point. Fewer leave a nonzero kernel. In normal coordinates any symmetric Ricci perturbation $B$ is attainable at the point by a conformal exponent with value and gradient zero and Hessian $-B/2+\hat g\operatorname{tr} B/12$. This leaves the odd reading unchanged there. Test this degeneracy before inferring a field from through-origin data on lower-dimensional cuts. Covering an open set requires independent probe frames throughout it. The initial ten source settings at the pole do not supply that coverage.

For errors bounded by $e$ in each first test, including common clock, field, frame and small-radius calibration, the componentwise Einstein residual is at most $41e/9$. If each odd reading has error at most $b$, its total contribution to the scalar test width is at most $88b/9$. Add uncertainty in the inferred force. A finite result also needs a radius remainder bound or controlled refinement.

**Numerical check.** [The tests](test_reversal.py) differentiate two metrics independently using [the 33-point curvature reader](../cross.py). The quadratic Taylor data at the origin prescribe a scalar value, four first derivatives, a Hessian with arbitrary trace-free part and a separate symmetric Ricci tensor. This is a test of the equations at one point. It makes no assumption that arbitrary Taylor data solve a Cauchy problem. Three positive controls recover both equations and the held comparison within $3\cdot10^{-8}$. A shear entry hidden from all seven axial probes changes a diagonal probe by over .19. Changing only the wave equation by .27 leaves the Einstein test unchanged. Changing the quartic coefficient from 8 to 11 changes both inferred functions while retaining the original linearization.

For an eleventh velocity with no additional parameters, predict the even reading using the ten estimates of $U$ and the measured first derivatives. Predict the odd reading by the linear decoder of the ten quadratic contractions. Use both to predict the individual clock readings. Agreement tests the shared geometry. Independent comparison with the [recorded source](BALANCE.md) and [directional sign](../cone/DIPOLE.md) is still necessary to identify the OPH field. Fitting a pair of metrics to the answers would invalidate this test.

From the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.raytensor.matter.test_reversal"
.venv/bin/python -B -m "$m.scopes.verify"
~~~
