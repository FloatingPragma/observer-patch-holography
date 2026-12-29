# How much volume matching does the contraction test need?

**One comparison of average proper volumes suffices on the held 1503 panel if area is read from 47's six return measurements.** It replaces eight separate volume matches in this particular test. It gives an exact way for a proposed pair of rulers to fail, without assigning a duration to a single receipt.

Observer 47 measures the first responses to three requests, each with two settings of the responder's wait. Seven paired source switches give identical six-response records. The remaining pair is placement 10 (even) and placement 11 (odd). The two candidate apex observers, 9 and 11, independently conduct reciprocal calls using reference receipts from 18 and 22. Within each of the eight pairs their complete enrolled call books coincide. Their earlier preparation books distinguish the two sources. The six-response and call protocols are separate repeats of each registered placement. [47’s records](../../../ranging/source_pair/README.md) · [9 and 11’s enrollment, clocks and controls](../README.md)

## What the two rulers predict together

Let A be the area of one nondegenerate planar face and H the sum of the apex heights perpendicular to it, with the apices on opposite sides. In a Euclidean spatial reconstruction the two tetrahedra together have volume V = AH/3. With independently established mirror ranges, H is also the physical separation of 9 and 11. For slanted apex separations only the normal component enters this calculation.

1. Suppose the six responses determine the whole proper face area across these preparations. Area ties in seven pairs, whatever conversion is used. Suppose also that the physical entropy and common-face first laws give the existing area budget, the sum of the eight odd-minus-even areas equal to 4 ln(3)/η, with η positive. All of that increase must occur on 11/10.
2. Suppose H depends only on the two enrolled call books with a common calibration. Heights then tie within **all eight** pairs. Heights can differ across pairs. Taking the ordinary mean of the eight odd placements and the mean of the eight even placements gives

   **η (mean odd V − mean even V) = H₁₀ ln(3)/6 > 0.**

Here H₁₀ is the even height of the exceptional pair. Thus even a requirement of equal mean proper volume rules out using those two instruments as the entire area and height rulers. The comparison needs positive height. Its sign is independent of the value of η, the choice of time unit, and the rate of any relay clock.

## What an independent height reading would have to show

Keep the six-response area hypothesis and the entropy budget, but let observers use an independently calibrated height measurement. Subtract the two area-height products in each pair and sum. In the same area units the exact balance is

**Σ η Aₒ(Hₑ − Hₒ) = 4 H₁₀ ln(3) − 24η (mean odd V − mean even V).**

At equal mean volume this positive weighted sum requires at least one shorter normal height. With an independently bounded mean-volume mismatch, the conclusion still holds when its upper bound is below H₁₀ ln(3)/(6η). The right-hand side supplies the resolution target if area and height measurements also carry errors. [Finite identity and sign proof](MeanVolume.lean)

The [exact controls](check.py) illustrate the limits. The shortening can occur in two of the other pairs while the exceptional height stays fixed. An independent area reader that distinguishes one of the seven timing ties can instead allow a positive area change on one pair and a negative change on another. The same positive total area budget then coexists with **equal mean volumes and unchanged heights in every pair**.

The deposited journals establish the ties for these two readers. The physical entropy budget, correspondence between mounts, volume comparison and proper ruler remain premises. Equal ensemble means here weaken the geometric inference only. Establishing the fixed-proper-volume variation required by the entropy theorem is a separate task. Run `python3 -ISB check.py` for the finite record comparison and `lake env lean <path-to-MeanVolume.lean>` from the repository Lean environment.
