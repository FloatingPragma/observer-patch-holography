# Can three supported clocks measure the vacuum term?

**Yes, conditionally.** Three fixed stations, two independent shell area
ratios and three equally spaced changes of active mass (including the
baseline) suffice. The unknown gravity coupling, background mass, individual
clock gains and signal spacing cancel. A fourth setting tests the prediction.

**The passive receiver test gives no such calibration.** Two neutral source
contacts have sharply distinguishable stationary energies. None of the
three receivers changes its interval when the source parity changes. Even
an added stationary electric field that changes *every* directed clock by
at least 0.16 radians leaves the signed six-orientation means unchanged.
An actual 50 ppm change of one station's rate would survive this average.
These results separate a change of local energy from a change of elapsed
proper time inferred at other stations.

[Design](DESIGN.md) · [Records](readings.json) · [Calculation](measure.py) ·
[Finite algebra in Lean](Calibration.lean) · [Tests](test_lapse.py)

## Which implication would suffice?

Use the [two-frame exterior argument](../../experiments/static_exterior/README.md)
with a constant vacuum term retained. In the
[Einstein paper, Theorem 6.2](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=30),
the entropy response, modular stress and fixed-volume area response have to
refer to the same calibrated balls. The
[regional bound](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean)
retains their errors. At zero error the contraction equation with constant
vacuum term reads
\(G_{uu}+\Lambda g_{uu}=(2\pi/\eta)T_{uu}\), with entropy density
\(\eta=1/(4G)\) in units \(c=\hbar=1\). A change of energy in one contact
does not by itself establish a change of this stress integral.

Assume the same spherical vacuum branch throughout a static exterior,
\(ds^2=-w(r)dt^2+dr^2/f(r)+r^2d\Omega^2\), with positive \(f,w\).
In the rest and a nontrivially boosted radial frame the exterior balances
give, by the [two contractions](../../experiments/static_exterior/Exterior.lean),
\[
 1-f-rf'=\Lambda r^2,\qquad f-1+rfw'/w=-\Lambda r^2.
\]
Adding gives \(w\propto f\). Integrating the first gives
\(f=1-2\mu/r-\lambda r^2\), where \(\lambda=\Lambda/3\).
The normalization of the stationary parameter can change between trials.
The source at setting \(x=0,1,2\), **including supports**, must give
\(2\mu(x)=2\mu_0+kx\), \(k\ne0\). For a regular matched interior this
would follow from equal steps of the complete enclosed mass integral in
[the rest balance](../../experiments/static_exterior/Exterior.lean),
after subtracting the same vacuum term. Its conversion \(4\eta\mu=M\)
drops out below. Equal work steps on a prepared subsystem need not be such
mass steps.

Three supported receivers at distinct, fixed areal radii
\(0<r_0<r_1<r_2\) read their local intervals \(y_i(x)\) between the same
two stationary transfers. Each clock must have a positive gain \(g_i\)
relative to proper time, constant across settings. Then
\[
 z_i(x)=\left(\frac{y_i(x)}{y_0(x)}\right)^2
 = C_i\frac{T_i-x}{T_0-x},\quad
 C_i=(g_i/g_0)^2r_0/r_i,\quad
 T_i=\frac{r_i-\lambda r_i^3-2\mu_0}{k}.
\]
This uses no common clock origin. A common change of emission interval
cancels. For either nonconstant row \((A,B,D)=(z_i(0),z_i(1),z_i(2))\),
\[
 T_0=2(D-B)/(D-2B+A).
\]
Both nonconstant rows must agree. Even for a constant row,
\(C_i=T_0 A-(T_0-1)B\) and \(T_i=T_0 A/C_i\). Form
\[
 u=\frac{T_1-T_0}{r_1-r_0},\quad
 v=\frac{T_2-T_1}{r_2-r_1},\quad
 a=r_0^2+r_0r_1+r_1^2,\quad b=r_1^2+r_1r_2+r_2^2.
\]
Since \(ku=1-\lambda a\), \(kv=1-\lambda b\) and \(b>a\),
\[
 \boxed{\lambda=\frac{u-v}{bu-av}},\qquad k(bu-av)=b-a.
\]
The held prediction is \(z_i(3)=C_i(T_i-3)/(T_0-3)\) if all three
lapses remain positive. With only relative radii set \(r_0=1\) to recover
\(\lambda r_{0,\rm physical}^2\). For positive curvature compare that
number to \(A_0/A_{202}\) measured independently. Equality is the
[whole-screen test](../../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L216-L243)
for the *vacuum limit*, with \(A_H=4\pi/\lambda\). A nonzero central mass
changes the horizon position. Absolute units still require a ruler.

**Two settings already give a veto.** Put
\(U_i=r_i-\lambda r_i^3-2\mu_0\). If all clock ratios stay exactly flat
under any nonzero mass step, cross multiplication forces
\(U_0=U_1=U_2\). This implies \(1=\lambda a=\lambda b\), impossible.
Even the radius ratios are unnecessary for this veto. Two radii alone
admit \(\lambda=1/a\). The [Lean file](Calibration.lean) checks the
eliminations and this contradiction.

An unresolved change in finite counts is weaker. For example, when both
masses and \(\lambda\) are nonnegative, at least one neighbouring pair has
\[
 \left|\frac{z_{ij}(1)}{z_{ij}(0)}-1\right|
 =\frac{|k|\,|U_i-U_j|}{U_i(U_j-k)}
 \ \ge\ \frac{|k|}{r_2^2}
 \frac{b-a}{b/(r_1-r_0)+a/(r_2-r_1)}.
\]
Here \(z_{ij}\) uses receiver \(j\) as reference. The bound follows by
subtracting the adjacent divided differences of \(U\) with weights
\(b,a\) and using \(0<U_i,U_j-k\le r_2\). There is no uniform detection
threshold without bounds on the spacings and the active step. The inverse
also becomes ill conditioned near zero second difference. The exact result
below uses factorization of the specified experiment.

## A source that the owners can distinguish

On the fully enrolled Level 4 chart keep two disjoint neutral contacts
0–1024 and 768–512 at the pentagonal rim. Use the
[commissioned contact generator](../../row_26/mass_gravity/clock/README.md).
Each pair has one vacancy and one upper single. In the two orientations
\(L,R\) it has \(H=8I+(I-S)/2\) with \(S\) the registered swap.
The equal and opposite phase preparations \((L\pm R)/\sqrt2\) have
energies 8 and 9. A supplied sign flip on R interchanges them reversibly.
To read parity on fresh copies, give R phase \(-i\), then apply the
quarter exchange \((I+iS)/\sqrt2\) up to common phase. The outputs are
L and \(iR\). The code checks both outputs and all four two-contact
energies 16, 17, 17 and 18. The contact generator, selected bonds, external
phase control and preparation are supplied. The second 17 is a repeat at
the opposite placement.

All source orientations have zero charge at each site. The registered
exchange writes exactly zero electric current. Park the other source
contacts, with the optical chart, enrollment and schedules unchanged.
Every source operation during the interval acts only on its two pairs.
The clocks, radiation and their readers act on the complementary stock
and field factors. The joint operations factor, even if the isolated
source receives an arbitrary exposure. Summing over the unread source
therefore leaves every marker and every clock outcome probability exactly
unchanged. This also holds if the source is interrogated separately. It
requires the same preparation of the other factors, with no conditioning
on a correlated source or feedback. No independent redshift is inserted
in the exposure schedule.

## Which shifts do the receivers resolve?

Replay the [passive clocks at 4, 14 and 9](../../row_27/pentagon_light/proper_frequency/README.md)
on matched preparations, each receiving the two signed marks from 429.
Some receiving rings share stock, so these are separate copies. The
enrollment is the commissioned complete chart on the archived wiring.
The [receipt](readings.json) pins the release, archive and clock record
by SHA-256. We decoded all 36 raw endpoint comparisons, with the original
four-fringe product and its recorded count budget. The calibrated seam
gap selects the winding, checked against the original continuous unwrap.
The simultaneous 99% baseline allowance is below 3 microradians per
interval. These are reanalysed counts. The changed preparations below
are predictions from the exact operations.

| Receiver | Local marks | A mean rad | B mean rad | Largest individual electric shift, absolute rad |
|---|---|---:|---:|---:|
| 4 | 5, 690 | 6.339729 | 1.952161 | 12.257779 |
| 14 | 6, 691 | 6.342003 | 1.953088 | 2.873819 |
| 9 | 6, 691 | 6.342406 | 1.953262 | 1.296273 |

**Electric control.** On separate preparations replace the pole stocks
by 5, 1, 2, 3, 4 around 0, 1024, 768, 512, 256. Add the minimum static
field for these charges. Replay the same two launches 685 comparisons
apart. This holds the optical program fixed even if a new emitter
calibration would move the trigger. The static gradient has zero curl
and leaves the magnetic markers unchanged.

For either stock word the current on the clock edge is \(s=3\).
The registered phase slope is
\(-s(E_L(e)+E_R(e))/108\). An added stationary gradient \(V_a-V_b\)
therefore changes the interval by \(-685s(V_a-V_b)/54\). The same
gradient is used in all six copies, with the directed edge moved once
around the receiving ring. The six differences telescope exactly. This
identity holds for any independent stationary longitudinal addition.
Retain the signed phases, including reversals. The code checks the
per-step winding bound and resolves each change even modulo \(\pi/2\)
at the endpoint.

An independent grounded solve checks all 72 signed seam records. Round
potentials to integers in units of \(10^{-14}\) and compute the residual
of the graph Poisson equation exactly. Half its absolute sum bounds the
error of each edge in grid units. Cut between the two error potentials
of that edge. All error currents cross the cut in the same sense, and
their sum cannot exceed the total positive residual. We check that this
error cannot change the reported six-decimal control shifts. As a
sensitivity check a 50 ppm gain change applied to all six turns of one
receiver shifts its mean by 98 to 317 microradians, surviving the same
average. This last change is synthetic.

The source energy contrast is genuine on the commissioned contacts. The
absence of a ratio change excludes the **joint** identification of these
readings with three distinct stationary radii, stable proper clock gains
and a nonzero spherical active mass change. No measurement here establishes
which of those premises fails. The chart alone supplies no independent
proper shell areas. The receivers already have
[a separate clock-universality test](../../row_27/pentagon_light/proper_frequency/README.md).
The theorem leaves open another qualified clock or an effective geometry
reconstructed from a different set of comparisons. No numerical vacuum
curvature or Level 202 horizon identification follows from this test.

## Replay from the repository root

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.parity_lapse.measure --verify
python3 -B -m unittest model.candidate_laws.reciprocal_seam.openwave.row_28.parity_lapse.test_lapse
cd Lean
lake env lean -DwarningAsError=true -j1 ../model/candidate_laws/reciprocal_seam/openwave/row_28/parity_lapse/Calibration.lean
```

The exact arithmetic tests use synthetic gains and radii, positive,
negative and zero curvature, a flat pair and a held fourth setting.
They check the inverse independently of the experimental null.
