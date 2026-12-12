# Do two local optical readings agree with the action on those faces?

[A tighter enclosure](patch/FILTER.md) puts the widest estimate on faces 0 and 2 above the five-path floor. [The same comparison on faces 15 and 16](patch/README.md) fails even with only three paths. The earlier bounds below retain their original inputs.

**At filter widths 32 and 64, both readings are positive but together
fall short by a factor greater than three.** The next pair of widths
passes this necessary comparison. No conversion to seconds or Planck
areas is needed. This is a test of a proposed local interpretation.
The signed filter samples returning waves beyond the launch patch.
Its interpretation as the proper area of that patch is a hypothesis.

[Matched corners and bounds](faces.json) · [Replay](faces.py) ·
[Controls](test_faces.py) · [Action](README.md) ·
[Optical filters](../light_area/PAIRED.md)

## Which domains match?

Observer 1597151106 reads face 0 and observer 0 (1597151118) reads
face 2. The two surveys on release `20261203-electric-seams-v1`
have the same two manifest digests in the [action](record.json)
and [electric](../light_area/record.json) receipts. All 378 earlier
port rows agree with the larger survey. Both signed rim columns,
the complete (owner, corner) sets and the six launch owners per rim
agree. Both weights equal one. Replaying all five path responses on
the larger survey leaves every receiving sign, value and inferred
magnetic coefficient unchanged. An equal-sized different hexagon
fails the identity check.

This establishes common launch faces. The electric phase tests use
separate preparations at three stations and the optical tests use
extended return histories. The comparison requires the same proper
layer, action calibration and local light distance T per comparison
across these preparations. Equal comparison counts alone do not
establish that correspondence.

## Eliminate the clock scale

Write Sᵢ for the proper areas and aᵢ=Sᵢ/(2T²) for their values per
owner equivalent in squared light ticks. Each face carries two owner
equivalents. Keep the [local Maxwell assumptions](README.md#from-the-same-actions-to-a-proper-area-bound)
and the five electric paths. Apply the magnetic inequality to just
one allowed test vector, +1 on face 0 and −1 on face 2. This uses
the two measured coefficients, without assigning actions to isolated
nonzero total fluxes. For H=2/(1/a₀+1/a₂),

    7/27 ≥ 3√3 T Z,      6+6 ≥ (T/Z)(1/S₀+1/S₂) = 1/(T Z H).
    H ≥ 27√3/28 ≈ 1.670192.

The harmonic mean increases in both positive arguments. Substituting
the [paired intervals](../light_area/paired.json) gives these outward
bounds for all completions of the surveyed chart at exact input.

| Filter widths | Harmonic mean | Necessary inequality |
|---|---:|---|
| 16 and 32 | Face 2 is negative | Fails positivity |
| 32 and 64 | 0.552754–0.553328 | Fails even at three times the upper bound |
| 64 and 128 | 1.675855–2.048373 | Passes throughout |

**A [second weighting of the same five paths](FIVE.md) strengthens the bound to 1.715933.** The last interval crosses that threshold. Five rounded returns on face 0 alone rule out the middle pair.

The last row permits these two readings under the equal-weight inequality. It
does not verify the Maxwell layer, the filter as a proper ruler,
a global spectral average or the horizon identity. Precision limits
on the exact filter inputs still apply. The choice to compare these
faces came after seeing both instruments' results. From the repository
root run `python3 -B -m unittest model.candidate_laws.reciprocal_seam.openwave.row_28.action_area.test_faces`.
