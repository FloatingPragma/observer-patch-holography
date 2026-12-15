# An incoming pulse can be read through a finite aperture

**One smooth spatial measurement reproduces each [incoming clock question](incoming.md) on the supplied free scalar.** Only earlier events in a narrow tube are needed. The same construction applies to a larger bank of filters when the pulse shape is unknown.

[Field from the guides](../row_28/current_field.md) · [Two-sided preparation](pulse_curve.md) · [Independent checks](test_finite_aperture.py)

## 2a · Replace the line test by an ordinary spacetime test

Use increasing m, a static station at areal radius x in [1/5,1/2], q=√(1−x²), χ=atanh x, z=τ+χ and v=exp(z)/2=m(1+x). On this worldline the supplied unit de Sitter clock reads s=qτ. Undo the field gain Φ=mψ. In the flat coordinates boosted to the station's rest frame, the station is at spatial origin and its flat time there is u=qm. Since dz=du/u,

    X = −∫ f′(z) Φₓ(z) dz = ∫ F(u) ψ(u,0) du,
    F(u) = −f′(log(2u(1+x)/q))/q.

For any smooth free wave in three spatial dimensions let ψ̄(u,R) be its spherical mean at flat radius R in this frame. The radial wave equation gives

    R ψ̄(u,R) = ½ ∫[u−R,u+R] ψ(t,0) dt,
    (∂ᵤ+∂_R)(R ψ̄) = ψ(u+R,0).

Indeed R ψ̄ solves the one-dimensional wave equation with value zero and radial derivative ψ(u,0) at R=0. Choose a smooth radial density b supported between 1/128 and 1/32 with integral one. Multiply the second identity by b(R)F(u+R) and integrate both variables. Integration by parts gives the exact spacetime question

    X = ∫ du d³y ψ(u,y) · [−b′(R)F(u+R)−2b(R)F′(u+R)]/(4πR),    R=|y|.

Divide the kernel by m when measuring Φ. Its support avoids R=0. The identity holds for plane waves of either frequency sign, so both smearings have identical free-field mode coefficients and give the same bounded cosine bit. This also defines the line question through a smooth test on the open region. The checks integrate the bulk kernel on five plane waves. Omitting the second term changes the normalized comparison by more than .5 at frequency 160.

**Support.** Use v in [.4875,.5125] with up to .005 extra z on either side. The latest central event has τ below −.17. Each sampled event is displaced from that centre by a past null vector (−R,Rn) in the flat rest frame. Undoing the boost, m+r cannot increase and m−r decreases by at most 2√3 R. Thus

    m−r ≥ .4875 exp(−.005)/3 − 2√3/32 > .05,
    m+r ≤ .5125 exp(.005) < .516.

The whole test fits |m−.5|+r<.49. Coherent collection, calibration of positions and times, and any processing lag still require an apparatus. Combining already measured bits would generally change this observable.

## More pulse shapes

Take I=[log(.975),log(1.025)] of length ℓ. Let g(z)=v h(v−.5) for a smooth radial incoming pulse supported in I, with the other limb absent over the enlarged interval. Use real orthonormal Fourier modes on I through index N, including the constant. Extend their formulas beyond I with a smooth cutoff equal to one on I and zero outside the extra collar. Integration by parts still gives displacement ⟨f,g⟩/(2x) on each trial's chosen mode. Use independently calibrated blank contrast and nonzero gain for each bit. The slope inverse in the [clock test](incoming.md) recovers its squared displacement.

The 2N+1 settings recover E_N=π Σ |⟨f,g⟩|² after multiplying the squared displacements by 4πx². Parseval gives the incoming fluence E=π∫g²dz. This equals M/2 in the spatial comparison for odd h, or more generally when ∫T h(T)² dT=0. For p square-integrable derivatives with vanishing endpoint terms,

    0 ≤ E−E_N ≤ π [ℓ/(2π(N+1))]^(2p) ∫ |g⁽ᵖ⁾|² dz.

On the held width 1/240 the numerical N=32 result is 42.60608 against 42.60650 from spatial energy, with first-derivative allowance .43911. A finite bound for an unknown shape needs an independent regularity budget. This extends the source readout under the free-field, preparation and radiality assumptions. It gives no calibration of the gravitational response.
