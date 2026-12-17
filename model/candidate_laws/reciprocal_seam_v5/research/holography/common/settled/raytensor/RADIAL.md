# How much radial response is necessary?

[Four-dimensional solution](COMPLETION.md) · [Integrals](radial.py) · [Tests](test_radial.py) · [Local sign test](RANGE.md)

**2b · One spatial cut.** Use the [same v5 fork and registered angular signal](SCREEN.md#2a--one-event-for-every-shared-reading). The calculations are conditional predictions. In a fixed endpoint registration, the mean change of distance to a shell distinguishes the source identifications even when the measured angular field is identical. One spatial normal constraint does not determine the individual metric components. This page exhibits a second solution on a single slice, with no mixed radial and angular term.

## First variation of a small ball

Work on the unit round spatial hemisphere with $g=d\chi^2+\sin^2\chi\,d\Omega^2$. Write $r=\sin\chi$, $s=\cos\chi$, $\omega\in S^2$, and use $\dot g=2k$. On a totally geodesic background slice the first variation of the normal constraint in radius-one units is
$$
 J=\tfrac12\delta{\cal R}=\operatorname{div}\operatorname{div}k
       -\Delta\operatorname{tr}k-2\operatorname{tr}k .
$$
Indeed the extrinsic curvature enters quadratically and $\operatorname{Ric}=2g$ on this slice. For a ball about **any** centre with aperture $\theta<\pi/2$ put $W=(\cos d-\cos\theta)_+/\sin\theta$. Its interior Hessian is $-(W+\cot\theta)g$, and the outward derivative is $-1$. Integrating both divergence terms by parts gives
$$
 \int_B WJ\,dV=2\cot\theta\int_B\operatorname{tr}k\,dV
   -\int_{\partial B}\operatorname{tr}_{\partial B} k\,dA=-\delta A_B|_V .
$$
The last equality uses the constant mean curvature $2\cot\theta$ to compensate the volume change. For physical length unit $a$, multiply the right hand geometric variation computed on the unit sphere by $a^2$. A Lie derivative tangent to the spatial slice gives zero in this identity because the background scalar curvature is constant.

## Solution without a cross term

Set $A=|b|^2/42$, $D(\omega)=2A-(b\cdot\omega)^2/7$. Then $\Delta_{S^2}D=-6D$ and $h=s[A(1-2r^2)+r^2D]$ is the angular variation. Consider
$$
 k=h g+(\alpha-1)d\,d\chi\otimes d\chi .
$$
The first term gives $J=24h$. Contracting the two divergences on the second uses $\operatorname{div}(d\,d\chi\otimes d\chi)=(\partial_\chi d+2\cot\chi\,d)d\chi$. Its scalar contribution per unit multiplier is
$$
 Ld=2\cot\chi\,\partial_\chi d+(2\cot^2\chi-4)d-\csc^2\chi\,\Delta_{S^2}d.
$$
An interior solution of $Ld=24h$ is
$$
 d=4Asr^2+6s r^{-4}\left[-\log(1-r^2)-r^2-\frac{r^4}{2}-\frac{r^6}{3}\right]D .
$$
Substitute the monopole directly. For the quadrupole $L(sr^{-4}f(r)D)=2s^3 r^{-5} f'(r)D$. The bracket derivative is $2r^7/(1-r^2)$. This proves the identity, including its factor six. The quadrupole coefficient starts at $3sr^4/2$. Since $r^2D$ is a polynomial in $r\omega$, the whole tensor is smooth at the pole. The logarithmic derivative prevents smooth extension across the equator. Use compact subsets of the open chart.

Thus $\delta A|_V$ scales by $\alpha$ for every interior ball. Direct integration of the volume and tangent traces on the [five displaced and nested balls](SCREEN.md) reproduces both the conformal and added terms to within $10^{-15}$ in $-\delta A|_V/(8\pi a^2)$. These are geometry checks. A time evolution consistent across tilted cuts is extra information. The [spacetime construction](COMPLETION.md) supplies a different solution whose mixed components generally do not vanish.

## What the observer would record

Match the central event and six endpoints $\pm R e_i$ across the two interventions. Let $\overline{\delta L}$ denote the mean of the changes in the six proper distances in this slice. With these fixed endpoints the geodesic first variation integrates $k_{\chi\chi}$ on the unperturbed radial paths. The six directions integrate the quadrupole to zero. For either of the two explicit solutions,
$$
 \frac{\overline{\delta L}}{aRA}
 =1-2R^2+\frac43\alpha R^2,\qquad A\ne0 .
$$
In fact the full-sky mean is necessary for any first-order realization with the same angular traces and the same scaled changes of all centred balls. The extra radial trace $e=k_{\chi\chi}-h$ must satisfy
$$
 \cot\theta\int_0^\theta \overline e(\chi)\sin^2\chi\,d\chi
  =(\alpha-1)\tfrac45\cos\theta\sin^4\theta\,A .
$$
This follows from the first identity since the extra boundary tangent trace vanishes. Differentiate after multiplying by $\tan\theta$ to get $\overline e=4(\alpha-1)Asr^2$. Integrate the resulting radial strain. Six axes suffice for these quadratic angular profiles. Arbitrary higher modes require a separate angular integration rule.

At $R=3/4$ the normalized means are **+.62500** for the conformal choice, **−.04542** for the accepted action and **+2.10317** for the original action. Pure coordinate variation gives −.12500 when endpoints are held at the specified chart labels. Carrying the endpoints with a diffeomorphism cancels its coordinate contribution. Independent event matching is essential. The [statistical sign test](RANGE.md) checks a local coefficient at the shell. It is a separate comparison from these integrated distances.

From the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor
.venv/bin/python -B -W error -m "$m.radial"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_radial"
~~~
