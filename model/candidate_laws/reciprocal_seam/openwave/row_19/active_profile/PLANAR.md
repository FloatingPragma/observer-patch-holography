# Does the same unresolved record predict a radial pull?

On matched preparations, observer 250 fixes a neutral probe's orientation from the electric work measured at home. Observer 231 tests that orientation against a local alternative one chart unit away. They compare the initial curvature of their position readings after release. With a shared sign pattern, the first comparison gives an inward component of 0.000792 and a transverse component of 0.002112 in the units below. Of 200 parallel comparisons on the registered chart, 123 have inward mean curvature. The two shortest distance bands have **outward** averages.

[Work](star-response.json) · [Released positions](release-response.json) · [Changing the active signs](sign-density.json) · [Lean identities](PlanarSigns.lean)

The reason to try this comparison is a specific planar calculation. Each doubling of range crosses signs in an annulus. In the ideal uniform limit the number crossed grows as area, while a single shared sign's contribution to the work falls as inverse area. Together these give a constant work change per doubling. A detector that clears its own footprint keeps half the ideal gradient. A common field pattern, an orientation set at home, a physical supply of signs and a universal conversion to motion all matter. The following tests distinguish those conditions.

## Which work is measured

We use the [four-stock line](../../row_26/free_attraction/dipole/release.py) and the [star field](../../experiments/star_source/compare.py). One chart unit is the separation of parallel neighbouring centres, so the three arms have length $1/\sqrt3$. Work is in exchange-generator energy units. Let $q=1/18$ multiply the squared flux in thirds and $t=8q$. On a probe clear of source stocks the incoming potential differences $f_i=\phi_h-\phi_i$ sum to zero. In the colour-antisymmetric basis the unforced Hamiltonian has central entry $A=3/2+3q$, arm entries $B=5/2+11q$, couplings $(-1,1,-1)/2$ and no arm-to-arm entries. Turning on the field adds

$$
V(f)=t\,{\rm diag}(0,f_1,f_2,f_3),\qquad J=t f/\sqrt6 .
$$

The sum-zero plane of $f$ is Euclidean. Projection of $V$ onto the two angular lines orthogonal to the coupling vector gives a traceless matrix. Half the trace of a product of two projected matrices is $J_h\cdot J_x$. The splitting is $2|J|$. We use the negative energy response as the work $W$.

* **Local lower line.** Realign at each test point. The reading is $|J_x|$. A translation-invariant source ensemble makes its expectation constant by reindexing, so it cannot distinguish a home. Even for a single compact charged cluster the far magnitude goes as $1/r$, whose gradient goes as $1/r^2$.
* **Home lower line.** Keep the lower angular projector chosen at home and use parallel arms. At the test point the reading is $\widehat J_h\cdot J_x$, with a mixed line when $J_h=0$. Reversing the test pattern alone changes its sign. Independent symmetric test signs give zero mean.
* **Home ground line.** Diagonalize the four-stock Hamiltonian at home and read $-\langle V(f_x)\rangle$ on the same preparation at the test point. For the derivative under $s f_h$ at $s=0$, write $D=\sqrt{(B-A)^2+3}$, $E_g=(A+B-D)/2$, $p=(1-(B-A)/D)/2$. The ground line has total arm probability $p$. Applying $V(f_h)$ sends it entirely into the angular doublet. First-order perturbation therefore gives work $\chi J_h\cdot J_x$, with $\chi=4p/(B-E_g)=0.388713412$. The experiment checks the derivative and records finite exposure separately.

These comparisons use selected copies. They do not assume the orientation propagates between sites under free evolution.

## Why an annulus gives a logarithm

In the full regular plane limit use a three-third star at $y$ with vector response $\kappa K(x-y)$, where $K(z)=z/|z|^2$ and $\kappa=6q/\pi=1/(3\pi)$. A common rotation or reversal of both frames drops out. Suppose the signed coefficients have zero mean and unit covariance matrix. Write $J_x=\kappa\sum_y \sigma_y K(x-y)$ and place home at 0. For a source at distance $d$ the angular mean of $K(x-y)$ over $|x|=r$ equals $K(-y)$ for $r<d$ and zero for $r>d$. In complex coordinates encoding a vector by its first component minus $i$ times its second, the kernel is $1/(z-y)$. The two means follow by the complex mean value theorem, using $1/(z-y)=(z/(z-y)-1)/y$ on the interior-source branch.

Consequently for radii avoiding the source distances,

$$
C(r)=\mathbb E[J_0\cdot\overline{J_x}]
=\kappa^2\sum_{d>r}d^{-2}.
$$

Here the bar denotes a bearing average. No smooth force follows for individual discrete crossings. Replacing the count in $a<d<L$ by $2\pi\rho d\,{\rm d}d$ gives $C(r)=2\pi\rho\kappa^2\log(L/r)$ inside that interval. It saturates below $a$ and vanishes beyond $L$. The weak ground work is $\chi C$. The ideal drop over a doubling inside the interval is $2\pi\chi\rho\kappa^2\ln2$. In a finite control with 4,096 equally weighted radial quantiles at unit density the drop in units of $\chi\kappa^2$ approaches $2\pi\ln2$ near radii 8 and 16, falls to 0.759 at 32 and reaches zero at 64.

The [Lean proof](PlanarSigns.lean) checks the finite covariance contraction, the two angular means excluding equality, the annular integral and the logarithmic derivative. The uniform density, regular plane limit and common linear response are hypotheses. A complete chart with balanced signs has an extra off-diagonal covariance and a finite Green function.

### What changes with a nonlinear detector

If home and test vectors have a centred joint Gaussian law with isotropic home and $S=\mathbb E|J_0|^2$, linear conditional expectation and $\mathbb E|J_0|=\sqrt{\pi S}/2$ give

$$
\mathbb E[\widehat J_0\cdot\overline{J_x}]
=\frac{\sqrt\pi}{2\sqrt S}C(r).
$$

For the annular source $S=2\pi\rho\kappa^2\log(L/a)$, so the full-support angular work has $-rW'(r)=\sqrt{\rho/(18\log(L/a))}$. This is a conditional square-root scaling. A Gaussian approximation would need sufficiently many independent contributors with controlled short-distance variance at each detector. Neither orthogonality alone nor planar area establishes this distribution or fixes the cutoffs. The finite experiment uses the exact projected line.

### The local exclusion halves the gradient

Take $x=r n$ and hold fixed a circular exclusion of radius $e<\min(r-a,L-r)$ about $x$ while testing displacements either side of $x$. For $u=x-y$ the classical derivative of $K$ is $(I-2\hat u\hat u^\mathsf T)/|u|^2$. Its trace is zero away from a source. The full distributional derivative also has $\pi I\delta(u)$ from the flux $2\pi$ and rotational symmetry. Contracting that term with $K(-y)$ and $n$ gives $-\pi/r$, half the derivative of the unpunctured $2\pi\ln(L/r)$. For each shell $0<|u|<e$ the regular term integrates to zero. In axes with $n=(1,0)$ its angular integrand is $-\Re[e^{2i\theta}/(|u| e^{i\theta}-r)]/|u|^2$, with no constant Fourier coefficient. Thus a finite exclusion leaves exactly the other half.

[Direct integration](star_response.py) compares three quantities in units of $\rho\kappa^2$. It uses $a=r/8$, $L=8r$, $e=r/8$ or $r/2$, $r=1,4,16$. Integrating the trace-free derivative over the clipped source annulus gives $-\pi/r$ in all six cases. A centred work difference with the **same** hole and step $10^{-5}r$ agrees to $10^{-8}/r$. The work difference on the complete annulus gives $-2\pi/r$. This distinction prevents inferring a local release from the full radial contrast alone.


## Test on the complete Level 4 sphere

The [reader](star_response.py) checks both hashes of release `20261203-electric-seams-v1` through the [archive code](../../experiments/star_source/chart.py). Receipt metadata identify level 4, seed 2026120113, 5,120 owners and manifest SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The assay commissions sharp preparations on that wiring. It makes no inference about the abundance of these signs in the service journal.

Starting with the star of observer 253 reserved, rank enrolled centres in its component by SHA-256 of `Level 4 sign bank ` followed by their decimal identifier. Keep the first 256 disjoint four-owner stars. One sign puts three colour singles on the tips, the opposite sign a weak lower at the centre. Each remaining owner carries a neutral upper single. Net charge vanishes in every trial. The minimum electric response solves $L\phi=Q$ on the whole enrolled component. Moving a positive three-third load from a hub to its three tips subtracts exactly one from its hub potential up to a common gauge, so every disjoint probe sees the same differences. The replay checks this replacement with direct balanced colour preparations.

Take all nonconstant Walsh rows and their reversals. With $n=256$ the sign covariance is $\frac n{n-1}(I-\mathbf1\mathbf1^\mathsf T/n)$. A uniformly chosen opposite pair has $2/n$ times that covariance. Use all 124 eligible probe centres on the developed 16-hop patch and all 632 triples $(h,h+v,h+2v)$ with parallel arms. The work comparison is $W(h,h+v)-W(h,h+2v)$, averaged first over sign patterns and then across the indicated triples. The compact control activates only the two sources nearest observer 253, centres 197 and 212, with opposite signs in either order. The translated homes still vary. Thus this control has a fixed compact preparation and is distinct from a uniformly chosen pair.

| Work change | $1\le r<2$ | $2\le r<4$ | $4\le r<8$ |
|---|---:|---:|---:|
| Triples | 152 | 258 | 222 |
| Local angular | 0.006287 | 0.017282 | 0.013388 |
| Home angular | 0.035315 | 0.039336 | 0.033321 |
| Home ground, finite | 0.004861 | 0.004383 | 0.004162 |
| Home ground, derivative | 0.003969 | 0.003764 | 0.003459 |
| Positive derivative contrasts | 113 | 211 | 187 |
| Same derivative with every contact enrolled | 0.001351 | 0.002131 | 0.001979 |
| Compact pair, registered derivative | 0.000120 | −0.000044 | −0.000271 |

The ideal full-plane comparison at $\rho=256/(5120\sqrt3/4)$ is 0.002201 for the derivative. The compact pair loses even the sign in the outer averages. A near-constant positive work difference under some preparations does not prove a central dynamical source.

### Which count could set the amplitude?

[Changing the sign count](sign_density.py) holds every owner's single load fixed. For $k$ active stars, permute the addresses by every nonzero multiplier in the binary field with polynomial `0x11d`, take all aligned blocks of $k$ and use every nonconstant Walsh pattern and its complement inside each block. The replay verifies each pair occurs together in $k-1$ blocks. The resulting covariance is $\frac k{255}(I-\mathbf1\mathbf1^\mathsf T/256)$. All exposures are deterministic finite averages, including repetitions.

| Active stars | Mean home angular work drop divided by $\sqrt k$ | Same with all contacts | Mean weak ground work drop |
|---:|---:|---:|---:|
| 2 | 0.001511 | 0.001081 | 0.0000290 |
| 8 | 0.002143 | 0.001628 | 0.0001158 |
| 32 | 0.002318 | 0.001778 | 0.0004633 |
| 128 | 0.002278 | 0.001772 | 0.0018531 |
| 256 | 0.002266 | 0.001760 | 0.0037062 |

The weak work grows exactly linearly in $k$. The angular branch approaches a square-root comparison at high counts in this ensemble. If $U$ is the hub voltage matrix of the basis of three-third responses with a common compensator, the mean minimum electric energy is

$$
q\left[\frac{3k}{255}\left(\operatorname{tr} U-\frac{1}{256}\sum_{ij}U_{ij}\right)-\frac{3k}{2}\right].
$$

Each positive star lowers the compressed hub energy by $3q$ when its charges move to the tips. Each word has $k/2$ positive stars. The measured energy per active star is 0.830222 for registered contacts and 0.553092 at full enrollment. Thus a calibrated ensemble electric energy can index this count on this preparation. The number of occupied single stocks alone is unchanged. An inference from baryonic mass would require an independent measurement or theorem relating that mass to the spatial density of these records.

### Direct release in place of a work comparison

[The release](release_response.py) uses the [840-dimensional ten-owner instrument](../../row_26/free_attraction/dipole/measure.py). Align all arms and second neighbours in the developed chart. The home chooses the lower projector in the calibrated unforced angular doublet by diagonalizing the projected work. Launch the same projector at a disjoint test location, keeping the same source signs. The comparison also uses the complementary projector. Their half difference averages over reversal of the entire sign word because electric work reverses. The local control chooses its projector at the test point.

Let $M$ map populations onto charged-stock position and dipole in chart coordinates, $X$ denote the launch susceptibility, $D=M^\mathsf T X M$ and $B=[I,-D_{XD}D_{DD}^{-1}]$ the calibrated position combination. With $g=(0,2q(\phi_i-\phi_{\rm centre}))$ the initial change in acceleration is $-BM^\mathsf T Xg$. The code checks the convexity range of the position weights and elimination of the uniform dipole force for each projector. It verifies the first pattern of every ordered pair by evaluating the double commutator of each position operator with the generator and subtracting the blank reading. Coordinates point from each site toward the detector centre, so projection along the home-to-test vector gives the inward sign. One unit of acceleration is one chart unit per squared reciprocal-generator time, with the action unit set to one.

| Range | Parallel pairs | Home inward | Local inward | Mean $r a_{\rm in}$ | RMS $r a_\perp$ | Home inward, matched full contacts |
|---|---:|---:|---:|---:|---:|---:|
| $[1,2)$ | 16 | 8 | 6 | −0.000050 | 0.002306 | 15 |
| $[2,4)$ | 30 | 15 | 13 | −0.000225 | 0.004898 | 29 |
| $[4,8)$ | 94 | 63 | 60 | 0.001898 | 0.003662 | 79 |
| $[8,16)$ | 60 | 37 | 33 | 0.001973 | 0.004550 | 54 |

The registered 21 stations and 200 pairs are held fixed in the last column. Including every eligible station in the full-contact control yields 1,080 inward results among 1,218 pairs. Contact enrollment changes the response substantially. The intervals and sign counts describe repeated readings on common sources, with no independent-sample significance assigned.

For circular speeds a further dynamical implication would have to give a common positive $r a_{\rm in}$, small transverse acceleration and persistent evidence on calibrated clocks. Establishing an excess common to motion and lensing would also require the same source normalization and geometry for light. This experiment determines a sign correlation response of a prepared neutral probe. The count law, retention of the orientation without a selected launch and the motion-to-light implication remain open.
