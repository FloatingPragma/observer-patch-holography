# Can the relay distinguish a change of scale from station losses?

**Two later stops recover the GH exchange price even with unknown reciprocal transmission on every pair.** They leave a common change of scale completely undetermined. Two different changes, one on all spokes and another between tips, can also disappear into station gains. One independent local calibration detects a common change. Two can distinguish those two changes.

[Integer checks and controls](test_relay_scale.py) · [Early four-path comparison](../row_26/colour_ruler.md) · [Earlier stationary loop test](../row_26/first_replies.md)

## 2a · Hold the launch fixed and vary the stop

Use G, D, H, I (1549354373, 1549354381, 1549354375, 1549354418) on the [nine enrolled holders](../row_26/nine_markers.md), release `20261203-electric-seams-v1`, Level 202 radius 3,000, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are calculated follow-ups. Keep the same arbitrary GH preparation with initial odd weight p and independent uniform bystanders. Replace the sender before DG. Receive after **seven or eight continuing records**, waits included, on separate copies. These stops include repeated contacts. They are later replies to the same question, without a first-arrival interpretation.

Use the unturned three-outcome contrast g from the [colour ruler](../row_26/colour_ruler.md). Alternatively use the [common frame](../row_26/frame_average.md) and the mean sign. The first contrast is invariant under a common change of colour basis by the second-moment identity. For the second, the frame lottery performs that average. Thus either reader can use just the uniform even and odd GH sectors, interpolated by p. In that average one pure input suffices. The excess frequency of its own letter over either other letter is g.

The visits affecting the four holders are DG, GH, GI, CD, DE, DG, GH, GI. C then E supply fresh uniform contacts for D. Each replaces half the joint input by its D trace paired with uniform D. The test propagates both sectors by integer swap sums with all electric phases common. The gains used below are

| Direction | Seven | Eight |
|---|---:|---:|
| DG | (5+21p)/128 | 19/128 |
| HG | 7/16 | 3/32 |
| GI | 1/8 | 7/128 |
| HI | 1/4 | 19/32 |
| GD, HD, GH | 5/32, 1/8, 3/16 | unchanged |
| DH, ID, IH | (35+15p)/128, (29+9p)/128, (27+15p)/256 | unchanged |

Suppose measured contrasts Cᵢⱼ at each stop multiply gᵢⱼ by positive sender and receiver factors, a fixed directed efficiency per link, and an arbitrary positive reciprocal factor per pair. Only the directed efficiency must repeat across the two stops. All factors at a station must apply across partners in the role specified. Form

    L = C_DH C_HG C_GD / (C_DG C_GH C_HD),
    B = L₇/L₈ = 266/[3(5+21p)],     p = (266/(3B)−5)/21.

Every nuisance factor cancels. Compare (p+1/3)/2 with the unprobed active GH odd reading, giving an exchange price of π/2 per odd answer. No early DI signal is necessary even when p=1. Early gains with unrestricted pair losses need their own correction.

If the transmissions came entirely from reciprocal focusing and the stated instrument factors, B would be one. Instead B ≥ 133/39, exceeding (11/9)⁶. An allowance of ten percent per contrast about these exact predictions still excludes B=1. For disjoint error bands around both predictions use five percent, since (21/19)¹² < 133/39. Leaving only the final GI turn idle gives B=1. A directed loss changing between stops could also change B. If it repeats across preparations, the B ratio at p=0 versus p=1 still predicts 26/5.

## 2b · Exactly what a reciprocal multiplier could tell us

After calibration define Yᵢⱼ = (C₈/C₇)ᵢⱼ (g₇/g₈)ᵢⱼ. In the stated class Yᵢⱼ = aᵢ bⱼ fᵢⱼ for unknown station drifts a,b and reciprocal change f. Two independent comparisons are

    Y_GD Y_HI / (Y_GI Y_HD),      Y_GH Y_ID / (Y_GD Y_IH).

Before correcting for the relay, the corresponding ratios of eight to seven are 38/7 and 1, **for every p** with ideal detectors and no added response. Both corrected ratios are one. Halving only the reciprocal GI factor doubles the first and leaves the second unchanged. This tests sensitivity to anisotropy.

These ratios compare the three products of disjoint pairs. In logarithms the six reciprocal readings admit additions hᵢ+hⱼ absorbed into the station gains. The additions have rank four since a triangle with zero pair sums forces all three h values to vanish. The two independent differences therefore exhaust the reciprocal information modulo station gains, even with all directions. All links used above remain visible.

Suppose all G spokes change by u and all tip pairs by v. This includes an arbitrary radial transmission on the two lengths in the calibrated survey. Multiplying each end gain by √v at a tip and u/√v at G absorbs both changes exactly. This is a local ambiguity even with losses bounded by one when the gains are interior.

**Additional experiment.** The [same-clock reference](hold_reference.md) supplies one way to measure the required drift on the actual visits. On matching copies retain the launch locally in a separately calibrated memory until each stop. Read it with the same end settings. After removing its known storage response, the ratio of local contrasts gives Jᵢ=aᵢ bᵢ. Then

    Y_GH Y_DG / (Y_DH J_G) = u²/v,     Y_GD Y_DH / (Y_GH J_D) = v.

For u=v the first alone measures the common multiplier. Otherwise both are sufficient and one such station record leaves a free factor on the other class. The test recovers 2/5 in the common case and 1/3 and 1/4 in the two-class case. These are injected controls. A freely returning colour can visit other holders, so its response needs calibration before serving as a local standard.

No optical law or clock conversion is assumed by the cancellation. Identifying even a calibrated multiplier with area, lensing or a cosmological scale would require independent light paths and timing. The experiment supplies neither an [OW-19 mass profile](../row_19/cap_profile.md) nor an [OW-28 horizon](optical_patch.md).

Run `.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_28.test_relay_scale` from RER.
