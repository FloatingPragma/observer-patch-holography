# What can the angular readings predict about the interior?

**Read one mark at a time. Compare the resulting angular profiles. They predict the collision frequencies of two independently released marks, including after a change of receiver centre.** The same angular integral gives the spatial factor of the proposed surface current response at every frequency. [Two observers independently recover the separation from the first arrivals](README.md#can-one-receiver-infer-a-distance-from-its-own-first-arrivals) in a scattering experiment. Identifying it with a timed light path needs an independent comparison.

[Experiment and projection settings](angular_records.py) · [Registration and data hashes](angular_records.json) · [Calculated polarity frequencies](angular_records.npz) · [Reader](surface_kernel.py) · [Results](surface_kernel.json) · [Checks](test_surface_kernel.py)

## 2a · An angular measurement

Use the [two disjoint seven-holder arms](README.md#two-marks-and-two-receiver-centres) of release 20261203-electric-seams-v1, run level202-r3000, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The registration comes from the archive. All measurements below are simulated follow-ups. Use the nine preparations at continuing writes 3 and 7 on each arm. The labels match preparations and stops across fresh copies. The material clock and the logarithmic clock of the continuum current have separate calibrations.

For each copy choose D or F by an independent fair draw. Retain that output only. On the left use it directly. On the right use the two isolated visits with the intermediate phase described in [N.39](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=171). Read the positive and negative private answers, or a miss. The two booked ports set the analyzer. Its direction $n$ is a setting on the two-dimensional sphere of pure answers. The actor needs a calibrated common angular menu. Identifying this menu with angular channels of the surface field is a further experimental premise.

For preparation and stop $i$, define $f_i(n)$ to be twice the negative frequency divided by the sum of both polarities. Keep the misses separately. Positive efficiency factors common to both answers cancel. The reader uses these profiles and angular weights alone. Write $d\nu=d\Omega/(4\pi)$ and set

$$
q_i=\left(\int f_i^{-2}\,d\nu\right)^{-1/2},\qquad
g_i(n)=q_i/f_i(n).
$$

Thus $g_i^2\,d\nu$ is a probability distribution of directions. For two reports use the weight $g_i g_j\,d\nu$ normalized to total one. Let $L=\log(g_i/g_j)$. The prediction for the [alternating pattern](collision_source.json), conditioned on two arrivals, is

$$
d_{ij}^2=3\,\mathrm{Var}(L),\qquad
p_{ij}=\frac{q_iq_j}{16}\cosh d_{ij}.
$$

One can perform this operation before seeing a single collision, including a self comparison. The two reports may be obtained on the same arm in independent trials. Comparisons to the separate detector require the same distribution of answers for the corresponding input on either arm.

## 2b · Why the prediction works

Under the two-answer measurement law of [N.38](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=169), $f_i(n)=1-n\cdot v_i$. Integrating over latitude gives $q_i^2=1-|v_i|^2$. Use open-ball readings only. Define the future unit vector $X_i=(1,v_i)/q_i$ and $\xi=(1,n)$. In the Lorentz product with the time term positive, $g_i(n)=1/\langle X_i,\xi\rangle$. This representation serves the proof. The reader never fits $X_i$.

If a Lorentz transformation sends $\xi$ to $a(1,n')$ with $a>0$, then $g_i'(n')=a g_i(n)$ and $d\nu'=a^{-2}d\nu$. For the latter equality, differentiate the null vector. Its square and its product with its derivative vanish. The tangent length at $n'$ is therefore the old length divided by $a$. Both the joint weight and $L$ are unchanged. Bring $X_i$ to rest, with $X_j=(\cosh d,0,0,\sinh d)$. In this frame

$$
L=\log(\cosh d-u\sinh d),\quad -1\le u\le1,\qquad
g_i g_j\,d\nu=\frac{du}{2(\cosh d-u\sinh d)}
$$

after integration over longitude. Changing variables gives constant density $1/(2\sinh d)$ on $[-d,d]$ before normalization. Thus $L$ is uniform on that interval under the normalized comparison, and its variance gives the stated distance. At coincidence $L=0$. In particular the complete spectral response satisfies

$$
\int g_i^{1+i\omega}g_j^{1-i\omega}\,d\nu
=\frac{\sin(\omega d)}{\omega\sinh d}.
$$

Use $d/\sinh d$ at frequency zero and one at coincidence. This is a scalar example of the [split representation of a hyperbolic kernel](https://arxiv.org/abs/1404.5625). A product of two angular responses integrated over the boundary determines a function of an interior separation.

## How this uses the 2+1 dimensional continuum CFT

The [surface construction](../conformal_path/README.md) supplies a choice of current per angular channel in a regular limit. For the [positive-delay current comparison](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=142), write $s=e^{-t}f_i(n)$ and $J_{\log}(u,n)=e^{-u}J(e^{-u},n)$. With the common scalar gain $e^{-t}$ the proposed signal is

$$
\Phi_i(t)=\int f_i(n)^{-1}J_{\log}(t-\log f_i(n),n)\,d\nu.
$$

In the shifted coordinate $T_i=t-\log q_i$, multiplying by $q_i$ gives an angular weight $g_i$ and current argument $T_i+\log g_i$. The independent current covariance is diagonal in angle. Hence the angular factor of the two-frequency comparison at equal frequency is exactly the integral above. Equivalently, the ordered scalar covariance on this calibration is

$$
\frac{1}{2q_iq_j\{\cosh d_{ij}-\cosh(T_i-T_j-i0)\}}.
$$

This predicts the two signed lobes of the [existing log-window detector](sky_pulses.py). The setting $t$ is the receiver's selected offset in the continuum comparison. It is **not** a conversion of writes 3 and 7 into physical arrival times. The failure in [N.40](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=173) applies to the latter inference.

## What the two calculations resolve

The [angular calculation](surface_kernel.json) uses a Gauss–Legendre latitude mesh and equally spaced longitudes. The collision records enter only after the angular integrals and the 225 signed current samples are calculated. These are numerical comparisons of known probabilities on different detectors of the same prescribed law. The collision table was available when designing this test.

| Number of settings | Maximum error in a conditional pair probability | Maximum spectral error at frequency 7 |
| ---: | ---: | ---: |
| 72 | 0.000036 | 0.260 |
| 288 | 0.000000020 | 0.012 |
| 1,152 | 0.0000000010 | 0.00000034 |
| 4,608 | 0.0000000009 | 0.00000034 |

The entries bound the two charts, with 153 distinct unordered pairs in each. Frequencies 0, 1, 3 and 7 are checked. For case 0 at write 3 against case 8 at write 7, use width 0.12 and 225 offsets separated by 1/32. The largest error between the pulse computed by applying the current windows and the prediction from collisions is below 0.0000006. These are calculations on the supplied limiting current. No independent field pulse was observed on the two arms.

**Control.** Reverse the azimuth by half a turn only for the final input. Every distribution of readings by latitude survives. The largest error on a collision probability rises to 0.054375 for cases 5 and 8 at write 7. The current comparison misses by over 4.7. Matching directions has observable consequences even when all radial calibrations agree.

## What this gives gravity

The sphere in this integral labels directions. The time argument comes from current histories. The invariant $d$ is the distance of the spatial optical geometry of a static de Sitter patch, with arbitrary overall unit. A constant-time slice of anti-de Sitter space also has hyperbolic geometry. The same angular transform cannot by itself fix spacetime curvature.

In [AdS/CFT](https://arxiv.org/abs/hep-th/9802150) a Lorentzian boundary theory in 2+1 dimensions has the right dimension for a 3+1 dimensional bulk. [Strominger's dS/CFT](https://arxiv.org/abs/hep-th/0106113) places a Euclidean theory at conformal infinity. [The dS/dS proposal](https://arxiv.org/abs/hep-th/0407125) instead couples two lower dimensional theories with a cutoff and gravity. The two arms in this experiment do not establish those sectors. They provide a direct test of one representation used in holographic reconstruction.

The next observation is a matched pulse with no delay chosen from the mark readings. At each receiver compare its timed return with the predicted separation. Then perturb a measured source, hold the measured proper volume fixed and compare the change in accessible record entropy, area and material stress on the same observer regions. The [regional implication in the spacetime paper](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=19) states which premises turn these measurements into gravitational predictions. The [AdS entanglement first law](https://arxiv.org/abs/1312.7856) and [Jacobson's small-ball argument](https://arxiv.org/abs/1505.04753) motivate these tests. Neither supplies the missing OPH measurements.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
python -B -m "$m.angular_records" --verify
python -B -m "$m.surface_kernel"
python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_surface_kernel.py"
~~~
