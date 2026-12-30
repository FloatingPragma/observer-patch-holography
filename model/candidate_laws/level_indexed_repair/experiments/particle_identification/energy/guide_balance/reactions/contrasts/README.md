# Four flights cancel the unknown response of every guide bond

On the short guide, compare inlets 0 and 4 with inlets 2 and 4. For each pair run the joint release and the serial release that gives observer 1841 the same two receipts on its first two credits. In each comparison only observer 1960's book changes, and it changes in precisely the same way, with the same neighbours' books. Subtract the two differences. **Every additive reaction of individual stations and adjacent pairs cancels**, even if the reaction varies by bond and depends on the whole ordered pair of compact books. The long guide gives a second comparison at observer 1896. Together they specify a measurement of relative inertia that tolerates arbitrary contributions of this kind. [Original guide records](../../books.json.gz) · [Guide and assumptions](../../README.md)

## 2a · Which preparations go into each reading?

In the table, Δ means a signed reading on a joint release minus the reading on the indicated serial release of the same two donors. For each four-flight comparison the detector must keep the same orientation, units and preparation. Each inlet has two donors. The cancellations hold for all eight ways to choose one donor per inlet.

| Comparison | First difference | Subtract | Fork whose local change cancels |
| --- | --- | --- | ---: |
| Short guide, S | Δ(0,4), serial 0 then 4 | Δ(2,4), serial 2 then 4 | 1960 |
| Long guide, L | Δ(0,2), serial 0 then 2 | Δ(2,4), serial 4 then 2 | 1896 |

An independent reader enumerates the compact payment histories and each endpoint’s own version-zero grant in these four exposures, at 78 stations and 138 incident bonds. Each four-shot comparison uses one fixed mounting. For each distinct history at each location, its signed number of occurrences is zero. All **16 comparisons** pass. Reversing the first serial control in each comparison gives a nonzero difference visible at 1841 in **16/16** cases. On the original unmarked preparation every matched post-capture work challenge also agrees. The gate-marked relay supplies a positive control for information about two forks arriving before capture. Its response depends on the installed gate marks. [Book comparisons and wrong-order controls](check.py) · [Measured two-fork relay](../README.md)

**A positive reading on the very same flights.** On the short guide, 1960 pays 2025. On the long guide, 1896 pays 1873. Each witness reads its first local credit. Score one when bit 1 is present on that payment, zero otherwise. The table gives the contrasts calculated from the four separate first-credit readings. Each underlying receipt transfers exactly one unit. These results repeat for every donor choice. [Marked transfer records](../relay-books.json.gz)

| Inlet carrying bit 1 | Long contrast at 1873 | Short contrast at 2025 |
| --- | ---: | ---: |
| None | 0 | 0 |
| Inlet 0 | −1 | −1 |
| Inlet 4, after rotating the marks | +1 | 0 |

The passive tags preserve the mechanical payments and let a witness see a remote preparation. For example, the four short-guide receipts originally carry payloads 4, 1, 4 and 2, in the order joint, serial, joint, serial. Counting bit 1 gives \((0-1)-(0-0)=-1\). This is a directly resolvable signed contrast at equal work. Its sign and magnitude depend on the tag placement, so calibrating the wire as an impulse would need independent mechanical evidence.

## What an independent impulse detector would determine

Suppose the same donor retains its inertial coefficient on passage, one projected momentum equals that coefficient times the projected terminal proper velocity, and the incoming total for each pair agrees between its joint and serial releases. Calibrate the detector for the **total signed guide impulse on the incidents**, including any force exchanged with the probe. The terminal velocities for the three entrances must be established in one observer frame and transfer across the two mounts. Let the two successive velocity differences be \(x=u_2-u_0\) and \(y=u_4-u_2\), and the corresponding mass differences be \(a=m_0-m_2\) and \(b=m_2-m_4\).

The observed exchange of the two destinations gives \(D_{ij}=(m_i-m_j)(u_j-u_i)\) for the change in outgoing momentum. Conservation with the stated impulse calibration then gives \(L=xa-yb\) and \(S=(x+y)a+xb\). For \(Q=x^2+xy+y^2\),

\[
a=(xL+yS)/Q,\qquad b=(xS-(x+y)L)/Q .
\]

These two differences determine three relative coefficients as soon as any two projected terminal velocities differ. The formula remains valid when either adjacent velocity gap vanishes. Adding the same constant to all three masses leaves both readings invariant. An independently identified electron could set the permitted single energy anchor in OW-02. A common velocity would make both mass differences inaccessible to this instrument.

For example, take the previous **supplied** masses 1, 2, 4 and projected velocities −1, 0, 1. The predicted long and short impulse contrasts are **+1 and −4**. Equal masses predict zero on both. One calibrated short-guide comparison separates these two predictions if the total worst-case error on S is below two of those impulse units. For fixed calibrated velocities, errors bounded by \(e_L,e_S\) give mass-difference errors at most \((|x|e_L+|y|e_S)/Q\) and \((|x|e_S+|x+y|e_L)/Q\). Four single-shot error bounds sum conservatively for each contrast, including for correlated errors. Uncertain velocities require propagating their joint range through the same formulas and bounding Q away from zero. [Finite inversion and error proof](MassDifferences.lean)

The measured result is the exact cancellation for the specified books and controls. The impulse numbers in the example are forecasts from one competing account. Converting a paid side task or an arrival time to a signed physical impulse remains open for OW-02 and OW-30. A new probe can change the flight. Recheck the matched histories, the destination exchange and the velocity calibration with that probe mounted.

From this directory run `python3 -IBS check.py`. From the repository's `Lean/` directory run `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/particle_identification/energy/guide_balance/reactions/contrasts/MassDifferences.lean`.

[An inertia measurement from lengths](spread/README.md) bounds the largest mass gap under calibrated total recoil and proper velocities. Five live gate labels test the proposed witness calibration.
