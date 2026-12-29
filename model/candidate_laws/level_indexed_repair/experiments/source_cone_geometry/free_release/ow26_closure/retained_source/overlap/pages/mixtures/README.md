# A finite entropy prediction for an extended observer record

The distant observer ending in 364125 can read both source preparations from its first pair of [witnessed pages](../README.md). The source settings are individually fair. Their matching fraction is $q$. Append a later observation to those pages: how many of the observer's next 24 releases returned at least once? The answer was 11 on collar 3 and 12 on collar 5. Across the two collars, both the pages alone and this extended reading give the following midpoint excess at $q=1/4,1/2,3/4$:

$$S(1/2)-\tfrac12[S(1/4)+S(3/4)]=\ln 2-h(1/4)=0.130812036\ \text{nats},$$

where $h(q)=-q\ln q-(1-q)\ln(1-q)$. The ensemble weights and choices of collar are supplied. The pages and subsequent return counts come from paid records.

**Why additional records can preserve this number.** For source setting $z$, denote its weight by $p_q(z)$ and the conditional distribution of the entire chosen record by $P_z$. Exact decoding makes the four supports disjoint. If the same $P_z$ is used at all three fractions, the chain rule gives

$$S(P_q)=\ln 2+h(q)+\sum_z p_q(z) S(P_z),\qquad
D(P_q\Vert P_r)=D_{\rm Bernoulli}(q\Vert r).$$

The conditional entropy term is affine in $q$ and cancels in the midpoint comparison. The midpoint excess also equals the average of $D(P_{1/4}\Vert P_{1/2})$ and $D(P_{3/4}\Vert P_{1/2})$. Reversing the arguments gives a different quantity, $D(P_{1/2}\Vert P_{3/4})=0.143841036$ nats. A quantum extension uses the same direct-sum identity when the region's states are mixtures of fixed, mutually orthogonal conditional states and its observer can read the setting exactly.

**Controls.** Selecting different fixed collar proportions for matching and mismatching settings changes the *one-sided* entropy increase from 0.130812036 to 0.098109027 nats; the midpoint result persists. Switching the collar proportions between endpoint ensembles gives a midpoint excess of 0.230040129 nats in their equal mixture. With the guarded pages and an equal collar mix the recorded setting disappears and the excess is zero. [Receipt checks and exact mixture weights](read.py)

**A gravity test.** Suppose an area instrument assigns one fixed reading to each individual journal on the same proper ball at matched volume. The mean of that area is affine in the ensemble weights, so its midpoint excess is zero. The same argument applies to a fixed ordinary-stress instrument. These instruments alone could not cancel the measured finite entropy excess in a proposed finite balance with nonzero entropy coefficient. To use the contrast for OW-19 requires a physical regional entropy assignment with the stated decoder, an independently justified finite balance and its area response, followed by a prediction for motion and lensing. The first-order entropy law at a reference constrains a derivative. This comparison measures a finite difference; even the derivative of $h$ vanishes at the midpoint.

Run `python3 -ISB read.py`. It checks both collars, the four page settings, the witnessed source jobs, the native returns and the held controls before comparing distributions.

[Two observers’ local clocks](source/README.md) now set the source and reference frequencies through paid encounters. A remote receiver reads the selected pair on each of 146 fresh specimens.
