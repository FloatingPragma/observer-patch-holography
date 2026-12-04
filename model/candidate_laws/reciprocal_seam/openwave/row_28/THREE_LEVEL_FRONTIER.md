# Can a round-trip boundary count measure the cosmological constant?

**On Levels 8, 10 and 13, this reader cannot.** Observer 0 can count the links crossing the boundary of its commissioned round-trip reach. At every level, the first two counts by themselves could imitate proper areas from a positive de Sitter horizon. On every level, they predict the wrong third count. The same reader does correctly predict a supplied de Sitter positive control, and rejects that control after a known change to its third area. This tests a readout on the three complete native spheres. It is not a measurement or an exclusion of a physical \(\Lambda\).

## Replay the shared tag

On each sphere the launch, reflected tag, and receipt name the same observer and route. In the commissioned detector, one crossing of a reciprocally enrolled link takes one local appointment and the planned return uses the reverse route. At a round-trip budget of \(2k\), the furthest assigned leg has \(k\) crossings. Count only signed links that lead from the admitted region to the next layer, not all stations or all delivered facts. Both endpoints must agree on the ports and their enrollment. Repeating this with all geometrically present reciprocal links separately tests how much the choice of readable links affects the result. These are replayed transport appointments, not actual arrivals of a native light signal or elapsed time on a calibrated proper hand.

At a fixed pixel-area calibration, the theorem for the whole physical horizon would give \(A_L\propto4^L\), and on the common vacuum branch \(H_L\propto2^{-L}\). In that case a common proper-appointment conversion would give equal dimensionless waist ratios if the three windows stretched by factors **1, 4 and 32** on Levels **8, 10 and 13**. Choose \(k=2,8,64\) as the respective first windows, and double and triple each. The first two levels calibrate whether a common clock conversion is even available. Level 13 is held as a cross-level check. The third boundary is also held independently on each level.

| Level and receiving observer | Round-trip appointments | Enrolled cut links | Cut links with a native hand on that same link | Held \(A(3T)/A(T)\) if counts are proper areas | Observed held count ratio |
| --- | --- | --- | --- | ---: | ---: |
| 8 · observer 0 | 4, 8, 12 | 7, 10, 13 | 2, 1, 2 | 1.4795 | \(13/7\simeq1.8571\) |
| 10 · observer 0 | 16, 32, 48 | 24, 52, 70 | 4, 7, 11 | 2.6171 | \(35/12\simeq2.9167\) |
| 13 · observer 0 | 128, 256, 384 | 183, 408, 594 | 20, 58, 74 | 2.7375 | \(198/61\simeq3.2459\) |

The ratios of the second to first cuts are \(10/7,\ 13/6,\ 136/61\). Levels 8 and 10 already disagree at the prescribed scaling, so there is no jointly calibrated gain to transfer to Level 13. Its second-to-first ratio also misses either calibration taken alone. The alternative all-port read changes the fractions and **still misses the third** at every level. The three held checks also reject the equal-link-area reader *when each sphere is allowed its own* constant clock gain.

The same bounded extraction checks nearby native clocks. In this release **none** of the three observer 0 rows has a terminal hand. The first observers that do are **65539** on Level 8, **4194307** on Level 10, and **67108864** on Level 13, at respectively two, two, and one enrolled crossing from home. Each has a partner copy on its named booking. Even the native hands on cut links time their old local bookings. They do not time the commissioned tagged flight or furnish two-way frequency comparisons with observer 0. Their recorded angle/exposure words therefore do not supply the missing shared proper-clock gain.

## Why the third read is decisive for this instrument

On the static de Sitter branch the profile for a diamond whose tips are separated by a proper time \(T\) has \(A(T)=A_H\tanh^2(cT/2R)\). Set \(u=\tanh(cT/2R)\). Then for \(b=A(2T)/A(T)\), the first two areas give \(u^2=2/\sqrt{b}-1\). The held third must be
\[
 A(3T)/A(T)=\left(\frac{3+u^2}{1+3u^2}\right)^2.
\]
The ratio removes the unknown area unit. For instance a supplied geometry with \(u=1/3\) gives \(b=81/25\) and a predicted third ratio \(49/9\), exactly. Add \(1/4\) to the held third ratio and the reader correctly rejects it. The code verifies the equalities algebraically with rational arithmetic even when printed predictions are rounded. These are controls for a static, round waist and equal properly timed windows. They do not derive that readout from a count of links. [Finite double-diamond and horizon implication](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L267)

## Smallest next proper comparison

A branch-based alternative to three diamond waists is to have a central proper clock, a static rim clock comparing the frequency of the same repeated tag with the centre, and an independently surveyed transverse proper area of the rim. On the static de Sitter branch, a shell of measured area \(A_s\) with \(z=d\tau_s/d\tau_0\) gives \(A_H=A_s/(1-z^2)\). Use a shell far enough from the centre to resolve that deficit, then predict the lapse on a second independently surveyed shell. A direct alternative on the expanding branch is to read a tagged inward null front at two calibrated proper times and show it holds the same areal radius. The finite implication already exists for either choice. The new archived hands give candidate stations, not proof that they have this frequency comparison or this proper transverse ruler. [Static shell and ingoing-front implications](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L96)

Accept Level 202 as fixed. A passed physical measurement on a smaller sphere tests the instrument and the same-law scaling hypotheses. A transfer proof or a measurement establishing Level 202's proper horizon and pixel calibration is still required to credit the fixed-sphere amplitude. Do not tune a cut, a clock gain or the level to return the desired \(\Lambda\).

## Replay and provenance

Run from the RER root with Python 3.10+. The [exact results](three-level-frontier.json) include the three run manifests, both cut records and their digests, the booked-clock endpoints and the digest of the bounded extracts. Files covering all sphere owners are mapped read-only. Only the referenced material byte ranges are visited, not the whole spheres; the registered manifests and the small receiver receipts are hashed in full. Results are exact for this frozen routing proxy, with no claim about statistical scaling of all possible boundary readers.

~~~sh
python3 model/candidate_laws/reciprocal_seam/openwave/row_28/three_level_frontier.py --verify
~~~
