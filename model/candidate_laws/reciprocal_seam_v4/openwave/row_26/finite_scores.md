# Can a fixed detector reproduce the field forecast?

**2a · Observer measurements.** The six [field comparisons](../row_28/field_contrast.md) can be copied exactly by scoring five independent launches per trial, or four if trials can be discarded. Add one concealed setting at +.025 and both minima rise to six.

Take the same six homes in group 4077605815 and the same fixed exterior. Only the launch varies. Write X₀=(.5,0,0,0), u=(1,0,0,.5) and X=X₀+tu. For h=.05 use t=±h, ±2h, ±4h. With common nonzero scale C and pedestal B the target is

    R(t) = B + α(1+Tt)/t²,
    α = C A(X₀)²/η(u,u),    T = A(u)/A(X₀) ∈ [1,3].

This follows from the positive affine gain and η(u,u)=−3/4. On the two difference modes and uniform slot the launch probabilities are .25+.75t, .25+.25t and .5−t. The apparatus receives no setting label. With n independent copies of this launch, even joint measurements with a fixed reference give a polynomial mean of degree ≤n. Conditioning on success gives P/Q with both degrees ≤n. Q is a success probability with Q(0)>0 for any nonempty test, since all three entries at zero are positive. Copies count the varying inputs only.

## Six settings

Let O(t) be half the difference of opposite readings. For every polynomial of degree ≤4,

    16 O(h) − 10 O(2h) + O(4h) = 0.

The target gives 45αT/(4h), so at least one absolute error must reach 5|αT|/(12h). Five copies suffice by degree-five interpolation.

With conditioning define D(t)=t²(P−BQ)−α(1+Tt)Q. For n≤3 this has degree ≤5 and D(0)≠0, so cannot vanish at all six settings.

For a four-copy control supply the binary projector onto the two difference modes, with pass probability .5+t. Independently accept each pass with probability .5−T/16 and each miss with .5+T/16. Keep all four or reject the trial. Then Q=(1−Tt/4)⁴/16. With H the product of (1−t/x) over the six settings x, use

    P = BQ + α[(1+Tt)Q − H/16]/t².

The constant and linear terms in brackets cancel. P is a polynomial of degree ≤4 and P/Q agrees exactly at the six settings.

These upper bounds allow unrestricted signed scores. Replace each factor t in a monomial by a separate binary report minus .5. Independent products have the required means. For P divide the score of an accepted word by its known acceptance probability given that word. Rejections contribute zero to the numerator. The [exact check](test_finite_scores.py) uses equivalent interpolation factors and sums over all words.

## One more concealed setting

Add x=1/40 and include it in H. For n≤5 an exact fit requires D=D(0)H since the degree is ≤7. At zero this forces Q′/Q=−40−T. But every success rate is a nonnegative sum of word probabilities whose log derivatives at zero are sums of n terms from 3, 1 and −2. Hence Q′/Q≥−10. Six copies suffice by ordinary interpolation.

## Sharp error floor for at most five copies

Let ε be the largest absolute error on the seven conditional means, with arbitrary signed scores of finite expectation. Interpolate D at zero and all seven x and differentiate at zero. Since H′(0)=−40 and D(x)=x²Q(x)[P(x)/Q(x)−R(x)],

    −α[(40+T)Q(0)+Q′(0)] = D′(0)+40D(0) = −Σ D(x)/(x² H′(x)).
    ε ≥ |α| [(40+T)Q(0)+Q′(0)] / Σ Q(x)/|H′(x)|.

The numerator in brackets is positive. For n<5 append independent launches to reach five and ignore their outcomes. Summing over each ignored letter multiplies the success probability and numerator by one. Since every launch is diagonal in the same basis, any joint acceptance effect weights each five-letter word by a fixed nonnegative probability. The *same* weights must work at every setting.

For a word with counts i,j,k of the two difference modes and uniform slot, its probability relative to zero is w(t)=(1+3t)ⁱ(1+t)ʲ(1−2t)ᵏ. Define cᵢⱼₖ=Σ w(x)/|H′(x)|. The ratio in the bound is a weighted mean of

    (40+T+3i+j−2k)/cᵢⱼₖ,      i+j+k=5,

with weights equal to the accepted word probabilities at zero times cᵢⱼₖ. The [exact check](test_finite_scores.py) compares all 21 triples at T=1 and 3. Each ratio is affine in T. The unique minimum throughout is the all-first-mode word, with c₅₀₀=45419531/283500000. Therefore

    ε ≥ |α| (55+T)/c₅₀₀ ≥ |α| 15876000000/45419531 > 349.54 |α|.

**This is an infimum.** Equality at fixed T would require accepting only that single word. Then the conditional mean is constant. Its error is at least half the target difference between .025 and .2, at least 805|α|, while the bound is below 363|α|.

To approach the bound, supply a binary projector onto the first mode, with pass probability r=(1+3t)/4. Accept all five passes with certainty and any other word with probability 0<δ≤1, so Q=δ+(1−δ)r⁵. Let M be the right-hand side of the first error inequality for this Q. Assign

    P(x)=Q(x)[R(x)+sign(α H′(x)) M].

Interpolate P on the seven points, initially allowing degree six. To see the top coefficient vanishes, interpolate D separately at zero and the seven points with D(0)=−αQ(0) and D(x)=x²[P(x)−BQ(x)]−α(1+Tx)Q(x). The chosen signs and M give exactly the derivative identity above. Hence D+α(1+Tt)Q has zero constant and linear terms. Dividing by t² and adding BQ gives a degree-at-most-five polynomial taking all seven P values.

A binary pass bit d gives an unbiased score (4d−1)/3 for t. Products on independent copies realize every power through five. Divide the resulting numerator score on each accepted word by that word's positive acceptance probability. This realizes P/Q with error M. As δ tends to zero the ratio tends to the single-word bound. The scores need not stay bounded in this limit. No finite-sample precision is implied.

These are finite detector controls with supplied settings and scores. They do not constrain [nonlinear inference from ensemble frequencies](cut_mixture.md), or measure delivery of a field, elapsed time or curvature.
