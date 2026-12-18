# Which geometry can the clocks distinguish?

**2b · Eight settled Reserve spheres.** The measured rates prefer a time-dependent exposure to fixed exposure. The detailed spatial pattern improves the predictive log score by only **0.541 nats** over a constant plus a dipole at each write. The held sign loss slightly favours the dipole. These observations leave a smooth, nearly common clock viable. They do not select an expanding physical spacetime.

[Prediction code](lift.py) · [Every comparison](lift.json) · [Original plan and later controls](PLAN.md) · [Scalar test](SPECTRUM.md)

## A test the proposed geometry can fail

Consider just one proposed optical continuation with zero shift, round three-sphere spatial metric γ of fixed radius R and positive lapse d. Time u is the monitoring parameter in this calculation. The receiver can compare proper rates only after supplying a clock calibration. The two-sphere of measured directions is a great equator. Assume a smooth extension of the measured shares, and allow any positive conformal rescaling of the optical metric

    g = −d(u,x)² du² + γ.

For this ansatz the slices have zero extrinsic curvature. Direct differentiation gives R₀ᵢ₀ⱼ = d DᵢDⱼ d, Ric₀₀ = d Δd, Ricᵢⱼ = 2γᵢⱼ/R² − DᵢDⱼ d/d and scalar curvature 6/R² − 2Δd/d. Here D and Δ are spatial. In the third expression the Hessian is divided by the lapse. Subtracting the Ricci traces, the electric part of the Weyl tensor in the unit normal frame is

    Cₙᵢₙⱼ = (DᵢDⱼ d − γᵢⱼ Δd / 3) / (2d).

A necessary condition for an exactly de Sitter conformal representative is zero Weyl tensor. Take a spatial divergence of the numerator and commute derivatives on the sphere. This gives ∇(Δd+3d/R²)=0. On the complete round three-sphere, the nonconstant part must therefore be a degree-one harmonic. Its restriction to the equator is a dipole. The remaining component normal to the equator is invisible there. At each u the observed share must thus lie in the span of 1 and the three direction coordinates, up to the finite sampling and calibration errors. This test assumes the stated embedding. A different lift, matter perturbations, a different angular metric or a change of clock model could alter its conclusion. The test supplies no curvature radius.

## Comparison with records

Before scoring the next write, take only the prior delivered rates and the supplied chart. Apply [the local recurrence](reserve.py) and then project onto the four functions above using the lumped areas. Each predicted pattern admits a positive extension with the normal dipole set to zero. The largest root mean square share removed at any write was 0.00501. The alternative reader uses the same discrete coherent generator, curvature prescription, noise and hand rule with the projected shares everywhere. The projection is a retrospective model comparison by the receiver. It was never used to operate the local repair.

With no parameter chosen from the held rate, the second-half log score summed over the eight histories gives the small difference above. The mean squared probability loss on the 2,760 held signs is 0.126612 for the projected shares and 0.126628 for the complete rule. The simpler time-varying monopole alone loses 1.139 nats on rates. Omitting the scalar curvature correction on the same shares **gains** 0.057 nats. These are realized scores on the same histories, without independent replication. Closeness does not prove the alternative.

## Why gravity requires another comparison

On the unscaled optical ansatz the normal-normal Einstein tensor is exactly 3/R² for every lapse. Thus a fixed cosmological constant and fixed spatial radius force a uniform normal energy density if that metric is used directly in the Einstein equation. A spatially varying source cannot be inferred to gravitate in this ansatz merely because it slows a hand. A varying physical spatial scale or a different slicing with independently constrained extrinsic curvature could change this conclusion. See the [3+1 equations](https://arxiv.org/abs/gr-qc/0703035).

Neither this calculation nor the [four-outcome entropy identity](MOTIF.md) measures the area response at fixed proper volume. The OPH [stationarity argument](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) needs that identification on the same observer alphabet and a calibrated source. [Entanglement equilibrium](https://arxiv.org/abs/1505.04753) explains why fixed volume matters. [Gravity from entanglement in a holographic CFT](https://arxiv.org/abs/1312.7856) assumes a gravitational dual. [AdS/CFT](https://arxiv.org/abs/hep-th/9711200) and [the dS/CFT proposal](https://arxiv.org/abs/hep-th/0106113) use different boundaries and do not supply such a dual for these journals. [Causal set theory](https://arxiv.org/abs/1903.11544) motivates comparing order and volume separately. The ledger verifies order on matched records. No constant density per unit proper four-volume was established. A discriminating next reading would compare a transverse area or a bundle of ray separations, calibrated independently of the clock algorithm, for the same measured source at fixed proper volume.
