# Which energy difference stays put?

The observers can change where material work appears without changing its total or the initial probabilities of any of the ten words. **One preparation keeps its work contrast in place at every contact of the reduced motion. The other moves it away from owners 512 and 768.** This distinguishes two possible sources before asking how much gravity either produces.

Use the [all-contact release](../../RELEASE.md) on the five owners 0, 256, 512, 768 and 1024 with the [same measurement of each contact](../stress/README.md). The replay checks the archive and manifest of 20261203-electric-seams-v1, Level 4, seed 2026120113, SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a for the manifest. These are commissioned predictions for ensemble means. The aperture, c5 vacuum, charge preparations and appointment schedule are supplied.

## Two matched changes

Let $a=F_1$, $b=F_4$. On each fresh preparation choose high or low work. In either comparison the ten individual alternatives have probabilities 1/10, including the location of the vacancy. The first comparison uses a fraction $b/[5(a+b)]$ of the coherent uniform superposition of all ten, with opposite signs on the two orientations for high work and like signs for low. The rest is the uniform incoherent reference. The second comparison uses the pair $L_0,R_0$ with opposite or like signs with probability 1/5, and each of the other eight words with probability 1/10. These are choices of source, matched with the simulated exchange coefficients. Preparing the exact fraction with an uncertain physical calibration would add a matching error.

The two uniform vectors are eigenvectors with energy separation $a+b$. Their mixtures therefore preserve every reduced contact mean. The local pair has opening separation $b$. Both opening contrasts are $b/5=0.19241713$ in material units. The total is conserved by the reduced release. In particular the [reference modular reading](../README.md) gives the same total for both. Since every preparation has the same diagonal at opening, any field or support reading diagonal in the ten word sectors cancels between the two signs at that time. A support that reads relative phase is outside this cancellation.

At durations 0, 1/2 and 1 on the unit-gap hand use prefixes of one program with exposure $2^{-32}$ per field appointment. At the terminal reading take the odd exchange probability plus eight times the probability of different loads. Use fresh copies for each contact. The localized contrast at 512–768 gives 0.19241713, 0.18080656 and 0.14999027. The collective contrast gives 0.03848343 three times. The second differences are **−0.01920571 and zero**. For the contrast of either pair, the change in the diagonal probabilities stays zero in the reduced calculation. Indeed $B$ couples only opposite orientations, so its propagator has real entries within orientations and imaginary entries across them. The opening difference has only real cross-orientation entries.

The [release bound](../../RELEASE.md) gives a probability error $d(t)$ on each preparation with $N=2^{32}t$ steps for $t>0$. The second difference has error at most $18[d(1)+2d(1/2)]<0.0066$ for a contact with spectrum in $[0,9]$. Thus the intervals are disjoint even allowing departures from the ten words. This bound concerns dynamical reduction. It omits rounding, detector errors and sampling. [Contrasts](contrasts.json) · [Computation](compare.py) · [Independent alternating-cycle expansion](test_virial_stationarity.py)

## What does this say about pressure?

For any fixed weights the collective contrast of contact energies is stationary in the reduction. If independently surveyed squared radii supply the weights, this holds for the material part of a second moment as well. In particular a constant second moment does not require resolving a gravitational pull.

In units with $c=1$ suppose the observers identify a conserved symmetric stress, with no energy flow across the boundary of a fixed flat survey region at leading order. Put $Q=\int |x|^2T^{00}$, $J=\int x_iT^{0i}$, $P=\int T^{ii}$ summed over spatial directions and $B_s=\oint x_i T^{ij} n_j$. All readings are high minus low. Integration by parts gives $Q'=2J$ and $J'=P-B_s$. Hence the second difference of $Q$ at spacing $t$ equals $2t^2$ times the triangular average of $P-B_s$ centred at the middle appointment. Equivalently, take the average of $J$ over each interval and subtract. If the three moments lie within $e_i$ of one value, [the finite bound](Support.lean) gives

$$
 2t^2 |\overline{P-B_s}|\le e_0+2e_1+e_2.
$$

The errors must include the second moments of all omitted fields and supports, the location assigned to each energy and clock uncertainties. A triangle average alone cannot establish pointwise stationarity. The calculation supplies a stationary material comparison in the reduced motion, with bounds for the finite program. It leaves the proper coordinates, complete stress conservation, boundary traction and unmeasured contributions open. No force strength follows here.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.virial
python -B -m "$m.compare"
python -B -m pytest -q "${m//.//}/test_virial_stationarity.py"
f="$PWD/${m//.//}/Support.lean"
(cd Lean && lake env lean -DwarningAsError=true "$f")
~~~
