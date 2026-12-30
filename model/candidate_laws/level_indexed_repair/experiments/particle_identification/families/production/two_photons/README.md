# Can two photon beams reveal more than one charged mass?

**On the Level 202 ring, 71 of the 88 opposite-catcher coincidences per source orientation have two completely separate payment histories.** The separate histories reproduce every participating station's book. Removing them leaves 11 aligned coincidences and five and one at the two side diameters. This tests whether the two paid launches actually share a reaction. A different detector, measuring the angular distribution of charged pairs from two qualified photon beams, could resolve distinct rest masses at one collision energy.

## What the native observers recorded (2a, 2b)

Use the [opposed-source enrollment](../angular_scan/RING.md). On the first orientation, sources 32670721 and 33360896 each release one work unit. Six catchers record arrivals on their local credit clocks. All participating stations then compare each paid issue with its matching receipt. Join stations only when they actually exchanged a payment during this release. The source pair either belongs to one connected set or two. In the second case, the two separately restored single-source exposures have disjoint sets of participating stations. Superposing their dated local ticket sequences reproduces the complete joint books byte for byte in **every** such trial. No global ordering or spatial angle enters this comparison. [Bilateral records and detector controls](../../../photon/static_response/target_work/paired_releases/README.md) · [Independent replay](contacts.py)

| Openings per orientation | Shared paid history | Aligned | Next diameter | Previous diameter | Other outcomes |
| ---: | --- | ---: | ---: | ---: | ---: |
| 320 recurrent | No | 57 | 5 | 9 | 130 |
| 320 recurrent | Yes | 11 | 5 | 1 | 102 |
| All 729 | No | 175 | 26 | 10 | 318 |
| All 729 | Yes | 14 | 11 | 3 | 172 |

Each row repeats for all three source rotations. A connected set is necessary for a common **paid contact** in this apparatus. It also permits one release to change a door subsequently used by the other. Indeed the independently measured single-source transfers with updated doors already predict every catcher pair. These counts apply to the bounded Level 202 mounting and its enrolled openings.

For example, suppose the terminals sample narrow apertures of equal solid angle at 0° and ±60° in a regular centre-of-mass chart. A single equal-helicity two-photon Born profile can fit the *unfiltered* recurrent 68:10:10 counts with common gains. Its formal fit gives $m/W\simeq0.28$, where $W$ is the total centre-of-mass energy. After requiring a shared payment history, the two side yields violate **any** common symmetric side profile, even allowing a fixed arbitrary gain for each diameter and arbitrary source strength per rotation. Multiplying the three clockwise yields must give the same product as multiplying the three counterclockwise yields, since both use each source and each detector once. The products are 125 and 1. At least one side count must change by two of the original 320 trials for the products to agree. The contact selection itself can introduce directional acceptance. A mass inferred from 68:10:10 alone would mistake this preparation-dependent routing for a pair source.

## A mass measurement from one angular histogram

Collide two monochromatic, equal-helicity photons at fixed invariant energy $W$ in vacuum. Isolate the two-body, oppositely charged, pointlike Dirac-pair channel. Measure the outgoing direction relative to the incident axis in the pair centre-of-mass frame. At Born order, writing $z=|\cos\theta|$ and $x_i=1-4m_i^2/W^2$, the folded angular density is
$$
Y(z)=\sum_i \frac{a_i}{(1-x_i z^2)^2},\qquad a_i>0,\quad 0<x_i<1.
$$
For a given species its constant includes $\sqrt{x_i}(1-x_i^2)$, the incident flux and its electromagnetic coupling. The angular dependence for a lepton follows from the spinor Born amplitude with one colour. The contributions add for incoherently counted orthogonal final channels. Any remaining species-dependent efficiency must be constant across angles. The test requires independent helicity, common invariant energy, relative angular acceptance, angular resolution and channel calibration. Extra radiation, backgrounds, energy spread and incomplete polarization can change the shape and must enter the errors. Two real photons couple to a pair through a different amplitude from the [single timelike vector current](../angular_scan/README.md). [Polarized Born cross section, equation 2](https://arxiv.org/pdf/hep-ph/9810432#page=2)

For $0<u<1$ sum the events at $z\le\sqrt u$, weighting each by $2z/u$ after acceptance correction. The expected observable is
$$
F(u)=\int_0^{\sqrt u}\frac{2z}{u}Y(z)\,dz=\sum_i\frac{a_i}{1-u x_i}.
$$
Each cut uses the same event list. Observers need individual directions or calibrated within-bin weighted sums. Raw counts in broad bins do not supply these weights. A single mass gives a straight line in $1/F(u)$. Two distinct contributing masses give strict downward curvature: differentiating the reciprocal and applying Cauchy–Schwarz gives $(1/F)''<0$ unless all $x_i$ coincide. Thus **three cuts can establish unequal rest masses** with unknown common luminosity. A joint error interval that puts the middle reciprocal above the chord through the outer two suffices. As a detector target, at $W=250$ MeV the electron and muon masses with equal charge give a resolvable deviation at cuts $0.25,0.75,0.9999$ even with a simultaneous ±9% relative error on each central prediction. The last cut reaches within 0.573° of the beam. With cuts $0.25,0.5,0.75$, the corresponding tolerance is only 0.00135%. Both are ideal Born forecasts. [Empirical mass inputs](https://pdg.lbl.gov/2025/tables/rpp2025-sum-leptons.pdf) · [Numerical tolerances and exact controls](spectrum.py)

A [finite-error mass-span bound](HIERARCHY.md) uses three cuts and needs no assumed species count. At 250 MeV the corresponding electron–muon target would certify a mass ratio above 194 with ±1% simultaneous yield intervals.

**Five exact cuts can recover two distinct masses, and seven can recover three, without assuming a maximum species count.** For $2r+1$ distinct cuts $u_j$, put $D(x)=\prod_j(1-u_j x)>0$. Partial fractions express each $x^k/D(x)$ for $0\leq k\leq 2r$ as a known linear combination of $1/(1-u_j x)$. The observed cuts therefore give all moments $M_k=\sum_i a_i x_i^k/D(x_i)$ up to $2r$. Find the first monic polynomial $P$ of degree $n\leq r$ whose squared integral in these moments vanishes. It can be obtained by making $P$ orthogonal to $1,x,\ldots,x^{n-1}$ and checking its squared integral. Since the weights are positive, every contributing speed lies among its roots. Minimality forces every root to occur. If there are more than $r$ distinct speeds, the degree-$r$ moment matrix is positive definite and the test says so. The same argument permits a positive continuous mixture. The roots give rest-mass ratios $m_i/m_j=\sqrt{(1-x_i)/(1-x_j)}$. The overall energy unit and flux cancel.

The same collision energy across events matters even for an exact result. One mass observed at two unmeasured energies can have exactly the same two squared speeds, and hence every one of the same angular readings, as two masses at one energy if flux weights are free.

This counts distinct **visible mass values**. Equal masses share a root, an exactly massless spinor has zero weight in this helicity channel away from the forward endpoint, and species at or above threshold leave no pair signal. With finite errors an arbitrarily weak extra species can remain hidden. Exact support recovery is a theorem about calibrated readings. No such seven weighted angular readings have been recorded on this mounting. The present detector samples only two distinct nominal absolute angles and no independently identified incoming photons or charge-resolved pair from a common source.

Run `python3 -IBS contacts.py` and `python3 -IBS spectrum.py` in this directory for the native comparison and exact finite inverse.

[Live two-unit vertex](common_vertex/README.md). On 2,187 opposed releases, two units meet at one worker 210 times. Opposite whole-unit work readings occur both with and without a meeting.
