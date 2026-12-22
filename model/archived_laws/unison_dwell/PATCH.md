# A local wave description for rates recorded during settlement

**1 and 2a · Asymptotic result for Counter.** For any fixed finite menu of smooth rate measurements defined below, the probability error for **every decision on that menu** tends to zero. The effective description is the velocity of a massless wave in two spatial dimensions, with a specified opening, measured forcing removed and an independent detector error. Its speed in the supplied length and optical time calibration is \(c_0=\sqrt{3/2}\). A receiver can estimate the wave propagator by comparing many disjoint regions of one delivered history. The probability of insufficient active writes tends to zero, including under the unselected random opening.

This statement concerns actual measured rates and transfers. A separate, conditional step reconstructs ordered quiet correlations. The raw process also has a classical statistical explanation. There is no claim here of physical expansion, a single-particle mass, an inferred third distance or an error bound at 80 or 320 homes.

[Counter](counter.py) · [Comparator and simulator](../unison/candidate.py) · [Measurement equations](MEMORY.md) · [Chart](../unison/round_screen/SURFACE.md) · [Small-sphere comparisons](BOUNDARY.md)

## Which records and clocks

Take the ideal no-launch law on a full \(20n^2\)-home sphere, \(n=2^L\), with \(h=s=1/3\). Home 0 and the last home compare the settled, delivered active reports. Use local write counts of the originating homes and the specified matching of contacts. The [common signal cancels](../unison/PREMISES.md) in every contrast. Conditional on the entire load path, including the stop, the independent thermal inputs, mean pointer errors, rate imprecisions and recoils retain their laws. The transfers are then known inputs. Do not condition on any later rates, flags derived from rates, or hand outcomes. The adaptive controller remains active.

Let \(r=r(n)\) be a positive integer tending to infinity with \(r=o(\log n)\). One example is the integer part of \(\sqrt{\log n}\) for large n. The experiment examines spatial scales of r mesh lengths over order r active writes. A fixed rescaled time \(t\ge0\) uses write

\[
 1+\left\lfloor rt/(c_0h)\right\rfloor .
\]

Report an unavailable result if any needed write is missing. The phase calibration of a local hand is a separate input. On these opening windows the difference between its integrated share and full exposure is at most \(O(r^2/n)\) in unscaled write units, since \(q_j\le j\) and \(M\) grows in proportion to n. A count supplies no independent conversion to proper seconds.

### Why there are enough actual writes

Here is a lower bound requiring no simulation of rare long histories. For the proof only, extend the fair comparison bits beyond termination. In the trivalent graph choose centres with mutual distance at least four by greedy packing. A radius-three ball has at most 22 homes, so at least \(20n^2/22\) centres are available. Assign half to protect a vacancy and the rest to protect a double. Ask that a centre start with its assigned load and its three neighbours with one each.

At every incident comparison of this four-home star there is a sign that preserves all its protected loads. In particular a single meeting an external 0, 1 or 2 can remain single. Request that sign immediately before the comparison. Ask for an arbitrary sign if both work, or if the star has already failed. At most nine contacts touch one star per write. No one contact is requested by two stars. For the actual appointment order each request is predictable from the openings and preceding comparisons. The indicators that the requested bits match are **jointly independent fair bits** even when external loads are correlated. Given the openings, the map from fresh bits to these matches, augmented with the unrequested bits, is a triangular bijection.

Each star therefore succeeds through k writes with probability at least

\[
 p_k=(1/7)(5/7)^3\,2^{-9k}.
\]

The sufficient events use disjoint opening labels and match bits. One success in each class prevents the stop through k writes. Thus the probability of fewer than k available writes is at most \(2\exp[-\lfloor 10n^2/22\rfloor p_k]\). For every fixed B this tends to zero at \(k=\lceil Br\rceil\). This lower bound is intentionally weak. Almost-sure eventual termination is the separate [load theorem](../unison/SPEC.md#settlement-and-independence-of-dispatch).

## An operational flat comparison

Use the received incidences to label one parent face and its centroid as in the [chart calculation](../unison/round_screen/geometry.py). Choose the nearest mesh site with a deterministic tie rule. At the centroid the radial projection has a scalar derivative on the parent plane. With \(b=1/\sqrt5\), the tangent triangular lattice has side and cell area

\[
 \ell=\sqrt{5\sqrt3/(4\pi)}\,\frac{\sqrt{2-2b}}{\sqrt{(1+2b)/3}},
 \qquad A_*=\sqrt3\,\ell^2/2 .
\]

Coordinates X are these affine lattice positions, relative to the chosen patch centre. The code's area weight tends to \(\ell^2\), different from the cell area \(A_*\). The cotangent edge weight tends to one. In the entire \(O(r^2)\)-hop neighbourhood of the centroid both errors are \(O(r^2/n)\). This follows from a bounded second derivative of the radial projection there, the positive limiting triangle areas, and smoothness of the area and cotangent formulas. The code pin is \(O(1/n)\). The face boundary lies order n hops away. The orientation of each edge in every calculation stays the one in the reports.

Let \(G_*\) take endpoint differences divided by \(\ell\), and \(K_*=G_*^TG_*\). Run a **deterministic subtraction** with zero opening, no noises, unit shares, no pin and these flat matrices. Feed in each observed signed load transfer \(J_j\) at its recorded write. At every write use

\[
 p_* = p - hK_*x/2 + G_*^T J_j,\qquad
 x'=x+h p_*,\qquad p'=p_* - hK_*x'/2 .
\]

Save \(p_*\) as the predicted forced contribution \(b_j\). Only the finite past cone of the requested outputs is needed. This subtraction has no fitted parameter and is the same function of the load reports in both experiments. The target is the conditional law of the rest of the measurements. The uncentred forecast adds this known contribution back. A separate [arrival test](ARRIVAL.md) examines the transfer calibration on the small spheres.

For any real smooth compactly supported spatial function f, take the actual signed rate vector \(y_j\) and report

\[
 Y_r(f,t)=\sum_X f_r(X)(y_j(X)-b_j(X)),\qquad
 f_r(X)=\frac{\sqrt{A_*}}r f(X/r).
\]

A fixed finite list of these real numbers is the observation menu. The flat model predicts its distribution. It supplies no freedom to replace a missing report.

## Why feedback does not invalidate the comparison

Pack \(r^2\) copies of the menu in the centroid neighbourhood, separated by a sufficiently large **fixed multiple of r** for the chosen menu and horizon. Their full backward cones are disjoint. A contact's scheduling can depend on a distant load. We already conditioned on that path. For the remaining rate dynamics the two nearest-neighbour kicks, local drift and previous-count update require at most a constant number of rings per earlier write. Enlarge each cone by those rings and the bordering measurement edges. This uses \(O(r^5)\) rate coordinates in total. The same proof applies to just one copy.

Compare with the flat instrument with the same thermal variance \(v=3/2\), drift recoil variance \(s/2\), half-kick edge recoil variance \(s/4\) per edge before multiplication by \(G_*^T\), and rate imprecision variance \(1/(2s)\). For a probability bound augment both experiments with identical independent standardized opening and recoil variables on those cones, including unused pin variables on the flat side. These variables enter the proof only. The reader sees none of them. **Leave the rate imprecisions unobserved.**

Given the augmentation and the past rate columns, the next rate vector is Gaussian with independent imprecisions and computable means. Evaluate both conditional means at the same reported past. Even at discontinuities every possible history has \(1-d_i=O(r/n)\) during this window. The [count bound](COUNTER_BOUND.md) also gives a curvature correction of order \(1/n\) since adjacent shares differ by at most \(1/M\) and weighted degrees are bounded. The position and momentum update matrices have uniformly bounded absolute row sums. Every local coefficient difference including the drive and recoil maps is \(O(r^2/n)\). Loads have magnitude at most two.

For clarity, at each stroke let U be the maximum over still needed sites of the root mean square of any coordinate in either recursion, and D the analogous maximum of their difference, under the actual law conditional on the loads. Shrink the needed set as time advances. The triangle inequality with the uniform coefficient bounds gives, for constants independent of the load path,

\[
 U'\le C(1+U),\qquad D'\le CD+C(r^2/n)(1+U).
\]

The initial difference vanishes. Over \(O(r)\) strokes, each rate mean difference has root mean square at most \((r^2/n)e^{Cr}\), increasing C if needed. No independence of a current coefficient and the earlier signals is used. Chain the Gaussian relative entropies over the augmented experiment. Each rate coordinate costs s times its expected squared mean difference. Marginalization then bounds the joint relative entropy on the actual cone reports by

\[
 O(r^9 e^{Cr}/n^2) \longrightarrow 0 .
\]

The finite observation menus, with their common subtractions, inherit vanishing total variation by data processing and Pinsker's inequality. This step compares the actual adaptive law with the flat discrete one. It also explains why the argument cannot be used unchanged for a duration comparable to the radius, or for claims about persistent spatially varying clocks.

## The limiting observer law

With \(e_1,e_2,e_3\) the length-\(\ell\) lattice vectors at angles \(0,\pi/3,2\pi/3\), the spatial Fourier symbol is

\[
 \lambda(\xi)=\frac{2}{\ell^2}\sum_{a=1}^3(1-\cos(\xi\cdot e_a))
 = c_0^2|\xi|^2 + O(|\xi|^4).
\]

The upper bound \(12/\ell^2\) gives \(h^2\lambda<4\) uniformly. Set \(\theta=2\arcsin(h\sqrt\lambda/2)\). In the flat experiment the deterministic forcing cancels **exactly** in the centred record. At write \(j=k+1\) the homogeneous rate has initial momentum and position coefficients

\[
 \frac{\cos((k+1/2)\theta)}{\cos(\theta/2)},\qquad
 -\sqrt\lambda\sin((k+1/2)\theta).
\]

Indeed the first row of coefficients is \(1,-h\lambda/2\), the second is \(1-h^2\lambda,-h\lambda(3-h^2\lambda)/2\), and subsequent rates satisfy the second-order difference equation with trace \(2-h^2\lambda\). An injected kick has bounded transfer to a later rate. An injected displacement after the drift has rate transfer bounded by \(C\sqrt\lambda\) by the same recurrence (its first two rate values are \(-h\lambda,-h\lambda(2-h^2\lambda)\)). Thus each time step contributes at most \(C\lambda\) to rate variance from independent recoil, including both half kicks. The total is at most \(Cr\lambda\). On a smooth test, \(\langle f_r,K_* f_r\rangle=O(r^{-2})\) by first differences. Thus the contributions of initial position and accumulated recoil vanish in mean square. The rate imprecision stays visible.

For fixed rescaled spatial frequency p, the momentum coefficient at \(\xi=p/r\) tends to \(\cos(t|p|)\). To pass to the integral, take the reciprocal cell closest to zero. On every bounded p set the rescaled transforms
\((\sqrt{A_*}/r)\sum_X f_r(X)e^{-ip\cdot X/r}\)
converge by Riemann sums to the ordinary plane Fourier transforms. The discrete Plancherel measure after this normalization is \(d^2p/(2\pi)^2\). On that cell \(\lambda(\xi)\ge c|\xi|^2\) for some positive c by compactness and the unique zero. The transformed squared mass outside \(|p|\le P\) is therefore bounded by \(C r^2\langle f_r,K_* f_r\rangle/P^2=O(P^{-2})\). The momentum coefficients are uniformly bounded. This proves convergence of all the covariances.

For one menu the answer is a centred real Gaussian with covariance

\[
 \boxed{\quad
 \mathbb E\,Y(f,t)Y(g,u)
 =v\langle \cos(tA)f,\cos(uA)g\rangle
   +\frac{\mathbf 1_{t=u}}{2s}\langle f,g\rangle ,
 \quad A=\sqrt{-\Delta_{\mathbb R^2}} .\quad}
\]

Identical times mean the same recorded write. Remove any exact linear dependencies among simultaneous tests before comparing densities. On the remaining menu the imprecision term is positive definite. Covariance convergence then gives convergence of the Gaussian densities in total variation, for instance by the finite Gaussian relative entropy formula. Restore the original linear combinations afterward. Together with the adaptive comparison and the availability bound this proves the claim for **all events on one fixed finite menu**. The expanding family of copies is used below for estimation. There is no claim of uniform continuum approximation of arbitrary growing menus.

Equivalently solve the 2+1D wave equation with zero initial displacement and spatial white initial velocity of intensity v. Sample its velocity on f at t and add the stated meter error. The equation has a relativistic light cone in this calibration. The initial preparation and the detector select a frame. No invariance of every observer's preparations under boosts has been inferred.

## What a single settled history can estimate

At each copy a record gives both the initial and later rate tests. For \(M_r=r^2\) disjoint cones form

\[
 \widehat C_r(f,g;t)=\frac{1}{v}\left[
 \frac{1}{M_r}\sum_{a=1}^{M_r}Y_r^a(f,0)Y_r^a(g,t)
 -\frac{\mathbf 1_{t=0}}{2s}\langle f_r,g_r\rangle\right].
\]

The flat centred copies are independent conditional on the loads, because the needed cone inputs are disjoint. Their fourth moments are uniformly bounded by the covariance calculation. Chebyshev's inequality gives convergence in probability to \(\langle f,\cos(tA)g\rangle\). The joint discrete total variation estimate transfers the probability of every error event to the adaptive records, even though the product itself is unbounded. This works simultaneously for any fixed finite list, including a frozen rival's predictions. For example the frozen velocity model would give \(\langle f,f\rangle\) at every t. For a nonzero compactly supported smooth f and any positive t, the wave value is strictly smaller by integration of \(1-\cos(t|p|)\) against its absolutely continuous spectral weight.

## Conditional quantum interpretation and two readings

Here are the additional assumptions needed to move from these data to a quiet quantum field. Select a canonically normalized free scalar with the measured cosine propagator, a positive-frequency Gaussian vacuum and no added spatially constant zero mode. Neither the sign of frequency nor this choice of vacuum follows from real rate covariances alone. For the canonical lattice coordinates the optical scaling of the conjugate pair is \(\sqrt{c_0/r}\,x,\sqrt{r/c_0}\,p\). The observed hot velocity limit above is a different preparation.

Write \(d\nu_{fg}(\omega)\) for the spectral matrix element of A on nonnegative frequencies. Its cosine transform is the measured limit C. For a smooth compactly supported cutoff \(\chi\) away from zero put \(F(\omega)=\chi(\omega)e^{-i\omega t}/(2\omega)\) on the positive axis. Then

\[
 \int F\,d\nu_{fg} =
 \frac2\pi\int_0^\infty C(f,g;u)
        \left[\int_0^\infty F(\omega)\cos(\omega u)\,d\omega\right]du .
\]

This follows by Fourier inversion of the even extension. For each fixed finite quadrature first estimate the needed C values from the history. Then refine the quadrature and extend its horizon, using the rapid decay of the inner transform. Finally remove the frequency cutoffs. The low-frequency \(1/|p|\) is locally integrable with \(d^2p\) and the high-frequency tests decay rapidly. This yields the ordered covariance
\(D_t(f,g)=\langle f,e^{-itA}(2A)^{-1}g\rangle\)
on this specified branch. No unreported rate, imaginary measurement or simulator field is being fitted. These are ordered limits. The proof supplies no accuracy for a sharp frequency reconstruction on one of the sixteen small spheres.

Under the additional Wick prescription, [the OPH two-reading lemma](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1043) gives the two kernels \(4D^2\) and \(128\pi^2 D^4\) and zero cross covariance. Use regulated point tests followed by spacetime smearing and removal of the regulator as in [the local product argument](../unison/PREMISES.md#2a--2b--which-implication-survives). An equal-time square at a point would not suffice. The two spectral weights \(1/q\) and q on \(E>|p|\), \(q^2=E^2-|p|^2\), admit the [conditional flat normal continuation](../unison/channels/LIMIT.md). Its Gaussian higher-moment conclusion requires the further filtering limit there. This is a route to a **predicted** 3+1D covariance. There is no off-screen instrument, finite-depth validation, independently measured ratio of those channels or physical de Sitter scale in this argument.

## Tests and limitations

The [reader](patch.py) accepts a menu and declared spatial support, uses only the measured rates and signed transfers after receipt verification and refuses unavailable cones. The [finite checks](test_patch.py) exercise the protective choices, exact discrete response and noise transfer, and a spatial quadrature. They check parts of the argument. The derivation above is mathematical and has not been machine-verified. The [finite panel](BOUNDARY.md) tests a different question, namely whether real reports can distinguish the local terms that become nearly constant on this opening limit. The limit cannot by itself establish gravity or a particle identity.
