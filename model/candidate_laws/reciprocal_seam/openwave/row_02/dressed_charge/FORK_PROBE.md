# Can the two leaves exchange one weak charge with a probe?

Owners **727 and 732** can transfer $-e$ to **726**, keep an odd neutral excitation on the same leaves and recover the original charged mode. Two successful uniform-selector readings have joint probability **1/16** on a charged input. Recording the probe label before an interference comparison erases the phase evidence while preserving the transfer rates. These are [calculated replica readings](fork_probe.py). They establish a coherent charged and neutral response on the same two contacts. The response leaves spin, family and an identification as an electron open.

## Loading one occupied leaf coherently

The [complete enrollment](fork.py) comes from `20261203-electric-seams-v1/level4`, seed 2026120113. Its manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The journal SHA-256 is `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. The archive has a strict comparison on 726 and 732. Its other leaf 727 carried one neutral stock. On the replica **start 727 vacant**. Retain the vacancy at 726 and double at 732. Supply one colour each at 1, 2 and 3. Other owners start vacant. The coherent controller and its readings are supplied. No claim concerns a coherent history measured in the original journal.

Write $A=727,B=732$. The three contact labels vacancy, upper $U$ and lower $L$ have charges $0,0,-3$ in thirds of $e$. Use the [registered writes](../../../electric.py). During the loader and meters, book just the stated material contacts. Each booking, including a wait, applies one c4 step with $h=1/3$. The count of these comparisons is local to the readers. The free exposures below use the activated exchange generator.

1. Repair 726 and B. Keep the collar. Each coin has probability $1/2$. Within each outcome the two placements of $U,L$ have opposite amplitudes of equal magnitude.
2. Fully exchange 726 with B, then with A. Each signed path has held the lower on a leaf for two steps and at the center for one. The odd $U,L$ pair now occupies the two leaves with empty center.
3. At 726 prepare a uniform coherent selector over A and B. Exchange the center with the chosen leaf. Read the selector in the uniform and alternating basis, denoted $+$ and $-$. Read the central weak label on copies used for loading. Keep every combination.
4. Send that label to owner 0 for protected storage, using the [29 enrolled exchanges](fork_probe.py) in `ROUTE`. Both leaves keep their labels. The center is now vacant.

Define $|X_\pm\rangle=(|X,0\rangle\pm|0,X\rangle)/\sqrt2$ with the corresponding electric transports. The central result and selector sign give the following readings, conditional on either collar.

| Selector | At 0 | Leaves | Probability |
| --- | --- | --- | ---: |
| $+$ | $U$ | $L_-$ | $1/4$ |
| $-$ | $U$ | $L_+$ | $1/4$ |
| $+$ | $L$ | $U_-$ | $1/4$ |
| $-$ | $L$ | $U_+$ | $1/4$ |

The parity meter compares schedules AABB and ABA followed by one wait, where a letter means exchange that leaf with 726. The first schedule restores both labels and the second interchanges them. Either spends three steps with the occupied stock on a leaf and one at the center. The minus flag reads odd parity. Recording the occupied address first gives probability $1/2$ on the nominal odd input. Replacing the balancing B swap in step 2 by a wait gives $\cos^2(1/12)$ in place of one. Use fresh copies for destructive readings.

## Field and free exposure

Use the stationary gradient with a lower at 726 and the three colour returns as the reference field. Initially move its negative charge to B by adding three thirds on the link from 726 to B. The [calculation](fork_probe.py) records each subsequent oriented increment and checks Gauss's law relative to this reference. All links remain active electrically. Each leaf has a single enrolled neighbor, so no face circulation touches either bridge. Thus the bridge field is exactly zero or three outward thirds at 726. A charged leaf adds $9/36=1/4$ to the electric quadratic and $-1/12$ radians to the phase per field step. Its location on A or B makes no difference to that phase.

Storing $U$ commits no exterior current. Storing $L$ supplies a common sequence of 29 exterior currents when its central label is known. Every interfering pair has the same exterior impulses at every booking. The entire exterior evolution, including any radiation, therefore factors out of those overlaps. Bringing $L$ back reverses the sharp writes. The radiative field need not return. The [independent test](test_fork_probe.py) checks the cuts on the whole graph. The detector never equates different exterior current histories.

During a free hold keep material at owners 0 through 11 parked and activate the vacancy exchanges at gain $J$ throughout the remaining enrollment. On either leaf, the occupied contact contributes $J/2$ on the input word and $-J/2$ on the corresponding centered word. Those two centered words agree on every stock and electric increment. Their amplitudes cancel for the odd input. No other mobile contact can act on its support. The exact free action on the odd mode is therefore scalar over the common exterior evolution, $J/2+1/4$ for $L_-$ and $J/2$ for $U_-$. These are contributions in the specified exchange and field protocol. The charged and neutral cases have different custody records and possibly different exterior energies. Subtracting these numbers alone cannot assign a rest mass.

## Raising and lowering

After the free hold, return the stored stock to 726 over the reversed path. Use the same selector as in step 3. The outcome with an occupied center can only arise by swapping with the occupied leaf. The two selector overlaps supply amplitude $1/2$ on each path. On a $+$ result with $L$ at the center the transfer takes $|L_i\rangle U_{726}$ to $|U_i\rangle L_{726}/2$ for either leaf $i$, including the mandatory bridge update. The reciprocal map has the same amplitude. At the empty address the selector instead moves the probe into the vacancy, leaving both leaves occupied. The meter keeps this failure.

| Selector | Center after probe | Result on odd input | Probability |
| --- | --- | --- | ---: |
| $+$ | Incoming leaf label | Opposite weak label, odd orbital | $1/4$ |
| $-$ | Incoming leaf label | Opposite weak label, even orbital | $1/4$ |
| $+$ | Vacant | Two occupied leaves | $1/4$ |
| $-$ | Vacant | Two occupied leaves | $1/4$ |

Store the transferred label at 0 again before the next hold. Conditioned on loading $L_-$, both $+$ transfers succeed with probability $1/16$ and the returned odd probability is one. The calculation checks 0, 7 and 31 free steps before each probe. The cancellation above applies at every free duration in this protocol.

## Is the transfer coherent?

On separate copies keep the first uniform selector result in step 3 and **leave the center unread**. Keep the material held for $n$ additional field steps before storage. Up to a common phase the prepared vector is

$$
\frac{e^{-i(n+1)/12}|L_-\rangle U_{726}-|U_-\rangle L_{726}}{\sqrt2}.
$$

Compare two equally weighted arms under a coherent control. One repeats the selector, accepting its uniform output and an occupied center. The other waits one comparison and uses an independent acceptance amplitude $1/2$. Erase any path tag except the control. Both accepted arms have the same attenuation, total charge and final field step. The acceptance probability including the first uniform result is $1/8$ per collar. Conditional on acceptance the minus probability is

$$
\frac{1+\cos((n+1)/12)}2.
$$

| Extra held steps | Coherent | Center recorded before comparison |
| ---: | ---: | ---: |
| 0 | 0.99826489 | 0.5 |
| 18 | 0.49373166 | 0.5 |
| 37 | 0.00015717 | 0.5 |

The [independent calculation](test_fork_probe.py) evolves all 27 local words through the selector and the electric phase. With 128 independent accepted counts at each of the three coherent settings, Hoeffding's inequality gives simultaneous error below 0.16 with probability above 99%. The first and last readings distinguish recording the center under this sampling model. This phase comparison concerns a held contact. It measures the electric cost of the different bridge occupations.

## Identification controls

Under a common calibrated weak frame the transfer is the raising or lowering matrix element of **one** weak doublet, with the factor $1/2$ from the supplied selector. The occupied leaf replaces a vacancy. The charge, weak projection and hypercharge of the lower are then $(-1,-1/2,-1/2)$ in $Q=T_3+Y$ units. The earlier unseparated odd pair instead carries the weak determinant. The probe tests the indicated components. It does not derive a dynamical weak gauge symmetry, its chiral coupling or the family. A vacancy in a filled lower background would measure a different reference. A conjugate on this background requires its own released carrier. The three fixed positive colour stocks belong to the apparatus.

At fixed charge the single odd orbital is one line, assuming the same exterior record and no further unresolved degeneracy. [Two operations preserving a single line](IDENTITY.md) commute on that line. If they lose fractions $x,y$ of the line, the order-minus probability joint with return is at most $xy$. An artificial test saturates the bound. Let $X$ exchange the leaves and apply a supplied sign $Z$ on occupation of B. The operations $Z$ and $iXZ$ both take the odd input to even. Reversing their order gives a certain minus flag and an odd final output. Testing each turn separately detects both losses.

For a matched copy comparison prepare two independent replicas. On each, use the same uniform selector with vacant center and herald a lower arriving at 726. The occupied leaf index now resides in the selector with amplitude $1/\sqrt2$. Both leaves are vacant and the field is common. Compare identity and a supplied exchange of the two selectors. Undo the two encodings and require both uniform projections. The joint success probability is $1/16$ on either arm. Conditional minus probabilities are zero for identical odd inputs, $1/2$ for an odd and an even input, zero for their symmetric combination and one for the antisymmetric combination. This operation exchanges the stored orbital information. Spatial rotation and transport of two entire charged excitations require independent calibrations. Localization here also supplies no propagation direction for a helicity test.

Could the three separate pairs together supply spin? On the complete enrollment every graph automorphism preserves the set of centers with two terminal neighbors. Counting the shortest enrolled paths between 726, 1598 and 2080 gives lengths 62, 47 and 74. These three distinct lengths force every center to stay fixed. On the three localized odd lines, such permutations can only give independent leaf signs. Even adding a fixed phase on each line leaves these actions commuting. This excludes the graph permutations as perpendicular spinor turns on these lines. A spatial frame reconstructed by another observer procedure needs its own test.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -m "$pkg.fork_probe"
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_fork_probe.py
~~~
