# A finite-error lower bound on the mass ratio from three angular readings

**Three cuts on one calibrated charged-pair sample could establish a mass span above 194 to one, even with ±1% simultaneous errors in the three yields.** This is a forecast for electron and muon production at 250 MeV under the [equal-helicity two-photon Born assumptions](README.md). It gives an observable target independent of a rest-mass unit or a known source intensity. The Level 202 guide has yet to produce this angular sample.

Use cuts $u=(0.6,0.99995,0.99999)$. In one common flux unit the electron and muon masses give the rounded weighted yields $(0.59232542,1.18790828,1.93816000)$. The last two apertures reach to approximately 0.405° and 0.181° from the beam. Correct their relative efficiency and include the forward angular resolution, beam-energy width, helicity leakage, channel impurities and radiative effects before applying these tolerances. The same angular events enter multiple cuts, so the intervals must cover all three yields together. The illustration uses the published masses to choose the cuts. The lower bound uses only the cuts and yield intervals. [Empirical inputs](https://pdg.lbl.gov/2025/tables/rpp2025-sum-leptons.pdf)

| Simultaneous interval about each displayed yield | Guaranteed largest-to-smallest contributing mass ratio, conditional on the instrument |
| ---: | ---: |
| ±1% | greater than 194 |
| ±5% | greater than 151 |
| ±9% | greater than 117 |

### Why three numbers give a quantitative bound

Write $s=1-x=4m^2/W^2$ and $D(x)=\prod_j(1-u_j x)$. Let $M_k$ be the sum of $a_i s_i^k/D(x_i)$ over contributing masses. Each $M_k$ for $k=0,1,2$ is readable. The coefficient of $F(u_j)$ in $M_k$ is $(1-1/u_j)^k/\prod_{i\ne j}(1-u_i/u_j)$ by partial fractions. Bound each signed sum using the supplied yield intervals and positivity. Put $K=M_0 M_2/M_1^2$. A lower bound follows by taking lower bounds on $M_0,M_2$ and the upper bound on $M_1$.

If every contributing squared mass lies in a scaled interval $[l,h]$ for $s$, integrating $(s-l)(h-s)\ge0$ gives $M_2+lhM_0\le(l+h)M_1$. Completing the square gives $4lhM_0M_2\le(l+h)^2M_1^2$. Write $R=\sqrt{h/l}$ for the actual mass span. Then
$$
K\le\tfrac14(R+1/R)^2,\qquad R\ge\sqrt{K}+\sqrt{K-1}.
$$
Two masses with tilted weights proportional to $h,l$ at $l,h$ attain equality. A single mass gives $K=1$. An unknown common flux cancels. The same inequality holds if there are more contributing masses. It cannot assign either extreme to a named particle, exclude arbitrarily weak extra species, or compensate for an unmeasured spread of collision energies.

Run `python3 -IBS hierarchy.py` for the rational interval certificate and the single-mass, sharpness and flux controls. [Reader](hierarchy.py) · [Checked moment inequality](MassSpan.lean)
