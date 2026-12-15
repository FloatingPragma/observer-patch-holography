# Checking the marker density without clocks on the probes

**One family of radial tracks fixes the scale left open by light and order.** The extra physical input is that repeatable unforced timelike probes follow the same metric. A second launch speed tests this premise. Extra light spheres alone cannot do it.

[Independent trajectory check](test_order_tracks.py) · [Clock labels and area test](order_area.md) · [Same pulse](interval_memory.md)

## What C measures

Use C's radar labels T,a on the pulse and blank, with radial metric \(N^2(-dT^2+da^2)\), \(N(T,0)=1\). Launch outwards from C at many different times with the same observed initial slope b. Each repeatable path gives velocity \(v(T,a)=da/dT\) from successive radar locations. Use a smooth noncrossing family with \(0<v<1\). The tracks must cover each integration path back to C, including the interior and the shifted times on that path. Coverage of the exterior collar alone would leave its inner normalization open. C needs prompt, identified marks on each trajectory or a verified reconstruction on copies. Separate position histograms do not in general identify these trajectories.

Set \(\gamma=(1-v^2)^{-1/2}\). The unit velocity covector \(N\gamma(-dT+v\,da)\) has zero exterior derivative on the radial plane. Indeed contraction of this derivative with unit velocity gives the acceleration, zero for a geodesic. A two-form in two dimensions with nonzero kernel vanishes. Hence
\[
 \partial_a(N\gamma)+\partial_T(N\gamma v)=0.
\]
Solve \(dT/da=v(T,a)\) from \(T(0)=s\) and let \(J=\partial T(a)/\partial s\). These are **spacelike** lines computed from the tracks. The probes themselves have \(dT/da=1/v\). Since \(d\log J/da=\partial_T v\), the equation fixes
\[
             N(T,a)={\gamma(s,0)\over\gamma(T,a)J}.
\]
This determines N uniquely, given C's proper clock. No action cost, source energy or force normalization enters the calculation.

Write \(B=\delta\log N\). With p the measured change in log pair-order fraction and c₀ the **raw** log population slope of the [survey](order_area.md),
\[
 \delta\log R=B-p/2,\qquad \delta\log\rho=c_0+p-4B .
\]
Thus the area and fixed-volume comparison can be made even for radially varying density. The survey still needs the pair sampling and signal calibration. This tests an independent source prediction for geometry using measured motion. It cannot double as a prediction of that same motion from the source alone.

## A comparison using velocities only

On the unit de Sitter blank write \(r=\tanh a,\ q=\operatorname{sech}a\). The initial speed b gives \(v_b=\sqrt{1-(1-b^2)q^2}\) by \(q\gamma_b=\gamma_b(0)\). With \(V=\delta v\) at fixed radar labels and \(I(s,a)=\int_s^a v_b\,da\), the reconstruction gives
\[
 B(T,a)=-{v_b(a)V(T,a)\over1-v_b(a)^2}
         -\int_0^a\partial_T V(T-I(s,a),s)\,ds
\]
when b is held fixed. A launch change adds the corresponding initial log γ change. Average B against a smooth time weight w vanishing at the ends. In the integral replace \(-w\partial_T V\) by \(w'V\). With normalized \(w\propto[1-(T/.1)^2]^2\) on [−.1,.1], a uniform error ε on V costs at most \(13.5\epsilon\) up to \(a=\operatorname{atanh}(1/2)\) for b=.6 or .8. The bound is \(v_b/(1-v_b^2)+15a/(8\cdot.1)\).

The blank flight time is \(L(a)=\operatorname{asinh}(\sinh(a)/b)\). For the shifted velocity at s the launch occurs at \(T-I(s,a)-L(s)\ge T-L(a)\), since \(1/v_b\ge v_b\). The earliest launch is after −.955, the last return by .650. Both central null coordinates \(\exp(T\pm a)/2\) and the intervening paths fit (.01,.99) with margin. This uses the larger prepared diamond. The probe can cross matter before reaching the empty shell.

## What fails in the control?

Set \(g=r^2,\ f=(1+T)g\). Compare a conformal metric multiplier \(\exp(2t f)\) with the unchanged metric and density multiplier \(\exp(4t f)\). C's clock, all signal paths and all count measures agree exactly. The inferred mean B at the outer rim is .25 in the first case and zero in the second if the probes are geodesic. The two alternatives predict the same p=0 and mean c₀=1.

Now allow a spurious radial force on the unchanged metric. Write \(\xi=\operatorname{atanh}v\). For the conformal test the exact track equation is
\[
 (\partial_T+v\partial_a)\xi=r-t[(1+T)g'+k v g],\qquad k=1.
\]
Use k=0 to mimic the spatial gradient alone. Linearization gives
\[
 {v_b V\over1-v_b^2}=-(1+T)g+\int_0^a (1/v_b-kv_b)g\,ds.
\]
The inferred mean B is now \(g-(1-k)\int_0^a v_b g\,ds\). At k=0 the two speeds give **.21662416 and .20887790** at the same outer rim. Errors of .00028 per velocity slope still separate these means with exact remaining calibrations. The test independently integrates the finite launches and varies the start to end at fixed radar labels.

An uncalibrated force reproducing the **entire** k=1 equation passes both speeds. So would any universal effective account returning the same records. A free probe or another physical scale comparison remains essential. No such tracked delivery on the compact pulse is established on v4.
