# What can other observers predict from the same release measurements?

For each trial, register an emission, an arrival and a release on the participating observers' own clocks. The tests below assume independently measured areal radii, proper times and a stationary round description over the surveyed region. The time coordinate used in that description is reconstructed. A simulator turn supplies none of these calibrations.

## OW-27 · A bearing and a clock ratio

Let $a=-d^2r/d\tau^2$ be the inward areal acceleration of a probe released at rest, using its own proper time and units $c=1$. Let $\sqrt f=dr/d\ell$ come from an independent radial rod survey. For a light ray let $\alpha$ be the angle registered against a local outward marker, and $\phi$ the azimuth measured with a common angular convention along the ray. The static optical relation in the paper and the radial release equation give a prediction for the bearing difference:

$$
\Delta(\phi+\alpha)=\int_{\phi_1}^{\phi_2}
    \left(1-\sqrt f+\frac{ra}{\sqrt f}\right)d\phi .
$$

The starting bearing and two endpoints must identify the same nonradial ray. A separate pair of resting observers comparing identical local frequency standards should obtain the outer-to-inner rate ratio $q$, with $\log q=\int_{r_1}^{r_2}a/f\,dr$. This follows from $a=fw'/(2w)$ for positive squared lapse $w$. Both tests need independent coverage or error bounds *between* the stations. A pair of endpoint values alone does not bound either integral. The existing experiment records bilateral tickets and excludes one proposed distance ruler. The calibrated ray, rate ratio, and free motion on that annulus remain open. [Paper derivation](https://github.com/FloatingPragma/observer-patch-holography/blob/5eb42228cb/paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3469) · [Two-station survey](../../transverse_survey/focused_shell/annulus_clocks/README.md)

## OW-28 · One held release and an independent prediction for Λ

Use three surveyed radii $0<r_1<r_2<r_3$ in the same static round vacuum annulus. All three measurements must use the **absolute signed** acceleration at release. The matched source subtraction used in OW-26 removes precisely the common term under test. In the Kottler description $f=w=1-2\mu/r-\Lambda r^2/3>0$ up to a constant clock normalization for $w$. Thus $a=\mu/r^2-\Lambda r/3$. An extended source or changing stress in the annulus requires its own measurement. [Metric and optical geometry](https://uro.hmc.edu/sites/default/files/publications/2023-01/Kottler%20spacetime.pdf)

Define $x_i=r_i^3$ and $y_i=r_i^2a_i$, dividing the latter by $c^2$ if $a_i$ is in SI acceleration units. In this description $y_i=\mu-\Lambda x_i/3$. Before reading the middle probe, fix $u=(x_2-x_1)/(x_3-x_1)$. Its predicted reading is $(1-u)y_1+uy_3$. An absolute residual exceeding $e_2+(1-u)e_1+ue_3$, with $e_i$ the measurement errors in $y_i$, excludes **every** constant mass and Λ on that annulus under these assumptions. For uncertain radii evaluate the test over the joint calibration intervals.

The same endpoint readings imply $\widehat\Lambda=3(y_1-y_3)/(x_3-x_1)$ with error at most $3(e_1+e_3)/(x_3-x_1)$ for given radii. An observer could compare this interval with a value already predicted from the fixed screen and an independently established physical horizon. The three-shell relation alone supplies no value from the repair law and makes no cosmological extrapolation. The current slice supplies neither these three absolute falls nor the required horizon calibration. [Checked interpolation and error bounds](HeldShells.lean) · [Late-observer horizon test](../../horizon_inference/depth_reading/radar_lapse/relay_waits/README.md)
