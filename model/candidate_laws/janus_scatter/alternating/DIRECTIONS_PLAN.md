# Can readers recover the path without the pulse signs?

**2a and 2b · Janus Scatter, alternating control and Routed.** The [product reader](README.md) can access one bit per home per receipt. Take even that away. Can the two groups still predict where later negatives arrive? The final law remains open.

## Prediction before release

Withhold all opening words and the first comparisons. A local reading at active entry $r=2,\ldots,11$ consists of the incoming signed directions and the three new first signed answers in contact order. The extractor may use address tags to locate pages. The reader gets just the six directions. No individual pulse sign, product, route, opening, preparation choice or subsequent comparison may enter the reading. Earlier signed requests which do not give rise to these six directions are also excluded.

The calculation suggests two opposing predictions.

1. For a single release, even pooling every home and giving the reader the routes of entries 2 through 11, success on a uniformly unknown one of the 480 alternating launches is at most 0.661 under independent ideal draws. Each date has only one biased home relative to a background of negative route means. Count successes in ten trials at that home with probabilities $1/4$ under the background and $3/4$ on the path. Allow only $1/480$ average acceptance under the background. Use the best likelihood tail. This is a calculation. The registered opening and entry 1 could give more information.
2. With repeated launches, let $X$ be the [three-direction-pair score](../repair/README.md#2b--a-forecast-with-the-date-hidden) from one home and entry. Sum $\ln(1+X/2)-\ln(1-X/2)$ over 256 independent bookings at the same preparation. A positive sum predicts one negative sign at that home on receipt $r-1$. A negative sum predicts none. Count a tie or absolute score below $10^{-10}$ as unresolved. The predicted error bound per site is $(29/32)^{128}$ including exact ties. The bound follows from a second moment of the difference of the two assignments and Cauchy–Schwarz. Across all 2,400 sites, count any mistake or tie as a failure of exact recovery in this test.

## Releases and controls

Use the 80-home chart and one negative opening on outgoing address 14, entering home 0 on slot 0. Choose each first tag separately under the alternating control. Use the negative tag also under Routed, at distinct bookings. In batch $i=0,1,2$ and booking $j=0,\ldots,255$ take the first seed with that tag in the 100 seeds beginning at $44390000+100(256i+j)$. The batch order is alternating negative, alternating positive, Routed negative. Only the opening verdict enters this selection. The two alternating turns begin at the same contact. The opposite tag changes the path. The control circles a face.

Check every complete Collider book against independent Python settlement with the ready order cycling by seed. The two groups separately use their recovered products on receipts 1 through 6 to infer a turn and forecast the six remaining addresses among all 720 possibilities. Freeze before comparing with the held-out addresses. Score receipts 7 through 10 again from the remaining directional readings. Check all 12 against actual sign receipts. Report all disagreements between the two descriptions. Measure the lead at the weakest comparison in each batch. Run the same reader after reversing the two hypothesized route biases.

Even a positive result would concern the relative positions of home reports on repeated preparations. It gives no calibration of duration or independence from the supplied heading rule.
