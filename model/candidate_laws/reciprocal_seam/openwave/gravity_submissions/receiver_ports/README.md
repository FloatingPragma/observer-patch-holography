# Does a second receiving port see a change of direction?

Observer 249 can distinguish a shift in **which of two independent ports carries more of a received tag**. The higher-energy chamber and reference preparation produce the same first reading. After the charged contact at 203 exchanges its stocks, their later port proportions differ. Two preparations matched in mean energy also change these proportions. A propagated electric current predicts the full change on this instrument. [Port vectors and predicted comparisons](result.json) · [Original source, charged contact and virtual detector counts](../../row_27/tagged_clock_survey/material_scattering/README.md)

## Enroll one extra face

Use the six source owners around 52–40, the matched source arms, ordinary 248→251 tag and 203–200 material dwell of the three-face experiment. At 249 walk each of its three incident faces by the native clockwise slot and reciprocal port. Besides the already active 249–202–203–200–248–251 hexagon, the other complete incident face is 249–254–242–197–205–202. The third lacks a complete set of live reciprocal edges on this aperture. Read both ends, port flags, original fluxes and core mask from the radius-7,904 cut of release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. [Bounded receiver snapshot](three_incident_faces.json)

For all arms, enable those four faces from before launch until the last reading. All other faces stay parked and all other material contacts follow the original booking. The four field faces wait during the 203–200 dwell. The first observation is after one face advance, before the material interaction. The other observations are after the first and second face advances following that dwell. These are successive appointments in the commissioned experiment. The appointments supply no receiver-to-source ratio of elapsed proper times.

Observer 249 reads two signed incoming electric fluxes, from 251 and from 254. Subtract the raw readings on fresh copies with the matching launch omitted. The ordinary tag gives $(1/9,0)$ at its first arrival. An independent calibration exchange on 254–242 gives $(0,1/9)$ on its first arrival. Their determinant is $1/81$ in squared charge-third units. The two ports can distinguish these two directions. The original three active faces gave only one independent direction at 249.

## One added current accounts for the later direction change

Write $D$ for the direct early tag above its blank with 203 parked, and $J$ for the pair of fluxes added by a forced 203–200 exchange above the parked copy. Both vectors are common to every sharp source word. At the first post-dwell reading they are
$$
  D=(254/729,-11/243),\qquad J=(-4/9,0).
$$
A source arm with a charged dwell reads $v=D+J\,a$, where $a$ is its mean exchange probability on the early tag minus its mean on the blank. Test the relative port strengths without dividing by a small flux. For the higher and reference source arms the signed determinant is $\det(v_h,v_l)=\det(J,D)(a_h-a_l)$. The previously measured three-face field change was $(4/9)(a_h-a_l)$. On all 30 source words the additional face preserves both incident fluxes at 203 and therefore preserves the exchange probabilities. The new detector's determinant is exactly **11/243** times the earlier scalar change. At the following appointment the independent transfer factor is **3269/19683**, from $D=(238/729,-569/6561)$ and $J=(-28/27,4/81)$.

On the 0.01440476-contact-unit energy contrast, the first post-dwell determinant is +0.000372675 at local action 120 and −0.000543512 at 540, in squared charge-thirds. The exact transfer carries the earlier simultaneous simulated 99% count intervals to [0.000317696, 0.000413976] and [−0.000588097, −0.000491816], respectively (rounded). These are propagated bounds from the original virtual counts. The present four-face test enumerates the observations without collecting new counts. For the energy-matched control the determinants are −0.000036485 and +0.000101445. Parking or forcing the same exchange on both the tag and blank gives a zero determinant between preparations. Holding back the tag by one advance gives a zero difference at the original first appointment, by causality of the update.

Both sources give the same earliest mark and pair $(1/9,0)$. All later differences follow from source-dependent weights on two fixed electrical responses, including at the independent fourth appointment. To infer a gravitational deflection would require a tagged light path or a theorem giving its bearing in the observer’s independently calibrated spatial frame. A comparison sensitive to path or proper flight duration beyond these two fixed responses could distinguish it. Observer 249's three original neighbours have charges zero, zero and −3 in charge-third units; 249 carries +1. Its own incident contacts therefore offer none of the flux-insensitive equal-charge clock pairs used in the earlier two-clock survey. A clock elsewhere would require an independent timing transfer on this experiment. These intervals and port directions supply neither a source-normalized radial free release nor a metric delay. Both OpenWave rows remain Open. [Existing material clocks and their domain](../../row_27/tagged_clock_survey/MATERIAL_HANDS.md)

From the RER root run

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.gravity_submissions.receiver_ports.experiment --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.gravity_submissions.receiver_ports.reviewer
```

The review uses the signed face-incidence recurrence to propagate three impulses independently of the field integrator. Both implementations share the pinned chart and the earlier source data. Supply the mounted `observations/level202-r7904` path with `--run-directory` to check the added receiver rows.
