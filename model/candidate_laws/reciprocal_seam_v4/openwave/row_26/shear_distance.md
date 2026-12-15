# Can separated windows distinguish a transverse tensor from five scalar readings?

**Yes, on the proposed delay calibration.** The coincident comparison has the same answer for both models. At a second setting the tensor predicts normalized changes **11/21 and 5/21** on two arm orientations. Five matched independent scalar copies predict **1/3 on both**. Two rotations of twelve directions suffice to recover this particular uniform-sky prediction exactly.

[Coincident instrument](shear_gain.py) · [Return signs](../row_28/guide_current.md) · [Calculation](shear_distance.py) · [Results](shear_distance.json) · [Checks](test_shear_distance.py)

## 2a · What C and D compare

Assume the strain reading on arms D is the time derivative of the [canonical scalar](../row_28/current_field.md) projected onto two independent transverse traceless polarizations per bearing, with a common multiplier. Use the same v4 colour guides and signed terminal probabilities as the coincident comparison. One lag unit is a sweep of two continuing records on each guide. Opposite orders use conjugate readings on fresh copies. These are calculated ordered correlations, with no intermediate measurement.

C sets the spatial origin. D uses either that origin or separation d=1/8 along z. Set N=32,64,128 sweeps per unit delay and tᵢ=i/N−1/2. Along a unit direction ν with μ=ν·z the same sweep i samples time tᵢ at C and tᵢ+dμ at D. Bearings, local axes, the map from records to delays and the assignment of independent channels are supplied.

C uses f(t)=exp[1−1/(1−256t²)] for |t|<1/16 and zero outside. D uses Gⱼ(t)=tʲ⁺¹/(j+1)! times a smooth cutoff equal to one for |t|≤1/4 and zero for |t|≥5/16. These windows overlap in time. Smearing both time derivatives places one derivative on each test. Before angular weighting and any common gain the signed comparison is

    Kⱼ(u) = Σᵢₖ f′(tᵢ) Gⱼ′(tₖ+u) Im Wᵢ₋ₖ /(2π),    u=dμ.

Only lag +1 with imaginary part −1/2 and lag −1 with +1/2 contribute. On those contacts |tₖ+u|<1/4. Thus K asks for a centred difference of D's polynomial. With h=1/N, symmetry of f′ gives exactly

    K₂(0) = h Σᵢ tᵢ f′(tᵢ)/(2π),
    K₄(u) − K₄(0) = (u²/2) K₂(0).

Indeed the difference of the two quartic taps divided by 24 is h[(tᵢ+u)³+h²(tᵢ+u)]/3. Terms odd in u sum to zero. No interpolation in the recorded lag is needed. The continuum comparison obeys the same identities with K₂(0)=−∫f dt/(2π). Frozen turns give no reference, so the ratio must be rejected.

## Two arms and one held rotation

Use equal-length arms with D₊=(xx−yy)/2 or Dᵢ=(xz+zx)/2 in outer-product notation. The second pair lies along (x±z)/√2. Let Aⱼ(d) denote the angular mean of Kⱼ(dμ) times the squared projection of the arm on the two polarizations, including the same overall gain. Within each arm form

    Y = 2[A₄(d)−A₄(0)] / [d² A₂(0)].

This is the weighted mean of μ². It cancels the common gain, which must stay fixed across these three readings. For a unit-norm traceless symmetric arm E the squared projection is 1−2|Eν|²+(ν·Eν)²/2. Each actual arm has squared norm 1/2. The azimuthal means for the corresponding unit arms are

    P₊=(1+6μ²+μ⁴)/8,       Pᵢ=(1−μ⁴)/2.

The same means hold on each ring of vertices around a vertex axis or face axis. Rotations of order five or three remove the nonconstant azimuthal harmonics of orders two and four. In both settings ⟨μ²⟩=1/3 and ⟨μ⁴⟩=1/5. Hence both unit-arm averages are 2/5. Five independent equal scalar channels in an orthonormal traceless basis, scaled to the same coincident answer, give constant weight 2/5 on every bearing.

| Axis on the icosahedral grid | ⟨μ⁶⟩ | Tensor Y₊ | Tensor Yᵢ | Scalar copies, either |
| --- | ---: | ---: | ---: | ---: |
| Vertex | 13/75 | 8/15 | 1/5 | 1/3 |
| Face normal | 17/135 | 14/27 | 7/27 | 1/3 |
| 5 parts vertex, 9 parts face | 1/7 | 11/21 | 5/21 | 1/3 |

For the vertex, two squared cosines equal one and ten equal 1/5. For the face normal (1,1,1)/√3, six each equal (1±2/√5)/3. The final positive average matches the uniform moments through order six needed here. One orientation with even one calibrated arm already discriminates the alternatives. The face supplies a check of the directional assignment.

**Resolution.** Allow .5% error on A₂(0), and absolute error .005 d² |A₂(0)|/2 on each quartic reading. Since |Y|≤1 the error in Y is at most .015/.995<.016. The two models remain separated. These are sufficient tolerances on processed readings under the specified timing and angles, with no sampling precision claimed.

**2b · Limit.** The guide supplies the signed contact. The transverse projector and the scalar alternative combine the same contacts differently. An independent strain or range measurement on corresponding physical events is needed to choose between them. The projection is direction dependent and can be spatially nonlocal. This comparison establishes neither a causal signal between stations nor the existence or strength of gravitational waves.
