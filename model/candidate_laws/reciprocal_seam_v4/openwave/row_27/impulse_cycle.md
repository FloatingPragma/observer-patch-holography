# Can timing profiles separate two sources that give H the same answer?

**Yes. Four consecutive readings per direction on C,D,I separate the earlier exchange price from the signed response to the next exchange.** They predict which way H’s answer changes if I is reset. A separate check using E works even when no tag touches G,H or I at launch. None of the first arrival marks move.

[Exact readings](impulse_cycle.json) · [Calculation](impulse_cycle.py) · [Checks](test_impulse_cycle.py) · [First arrivals](tag_triangle.md)

## 2a · Blind prediction of H’s two comparisons

Use the [same nine holders](live_tags.md), Level 202 `level202-r3000`, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The release supplies contacts. These readings are simulated follow-ups. C,D,E,I are 1549354378, 1549354381, 1549354383, 1549354418. Start before DG at each holder’s own mark 0. Count continuing writes including waits.

On the [ordinary and hidden launches](../row_26/temporal_edge.md) or any classical mixture, let

* x = 12(s−1/3) for the active GH odd probability s at 1,
* y = 24χ for the [signed response](../row_26/signed_reply.md) of GH odd per radian of GI odd phase at 2.

Use the uniform preparation x=y=0 as reference. On independent source copies, H would see match fractions r=1/3−x/192 with fresh I and m=1/3−(x+y)/192 with live I. The HI odd rate at 2 is 1/3 throughout this family.

Send a private tag or a uniform blank from one station at 0. On separate copies ask the receiver for that tag at its first opportunity and at the next three marks. Use three halves the difference in match rates, all trials retained. The signals continue through ordinary v4 contacts. The measurements are terminal, never four inspections of the same launch. The two marks on E links suffice for the held comparison. A sender replacement at I intentionally breaks I’s original correlations in the hidden trials. The held C,D,E triangle does not have this intervention. The calibration of x and y refers to the source **before** any replacements.

| Link | CD | DI | IC | DC | ID | CI | DE | EC | ED | CE |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| First receiver mark | 4 | 3 | 9 | 4 | 6 | 8 | 5 | 9 | 5 | 5 |

Divide each response series by its own first value. Write the later ratios as a,b,c and use the coefficients of log(1+a z+b z²+c z³) through order three,

    a,    b−a²/2,    c−ab+a³/3.

Add CD, DI, IC, subtract DC, ID, CI and subtract the same result on the reference. Call the changes A₁,A₂,A₃. Put B=A₃−A₂/2. The exact inversion is

    A₁ = 0,     x = 256B/(9−12B),     y = −64A₂−3x/2.

For a held check, use only the first coefficient on CD, DE, EC minus the reverse directions, again relative to reference. The prediction is **−A₂**. Only CD and DC are reused. The four directions with E and both of H’s readings are withheld.

| Preparation | A₂ | B | Held E cycle | Predicted r | Predicted m |
|---|---:|---:|---:|---:|---:|
| Ordinary p=1/6 | 3/128 | −9/244 | −3/128 | 65/192 | 65/192 |
| Hidden p*=5/24 | 1/64 | 0 | −1/64 | 1/3 | 65/192 |
| Ordinary p=1/2 | −3/128 | 9/268 | 3/128 | 63/192 | 63/192 |
| Hidden p*=11/24 | −1/64 | 0 | 1/64 | 1/3 | 63/192 |

**Derivation.** Let d=(3x+2y)/128. The only varying shapes among these samples are

    CD   1/4, 1/8, (1/4−d)/4, (1/4−d)/4
    ED   1/2, (1/2−d)/2
    ID   (64+3x)/256 three times, then (128−3x)/1024.

Every other profile stays constant over its window, even when its first value depends on the preparation. The exact exchange calculation checks these unnormalized entries at all four corners. Linearity in the incoming lottery extends them to the convex hull. Substitution gives A₂=−d and B=9x/(256+12x). At three marks or fewer the single CDI cycle of normalized shapes sees only d. For example x=2/3,y=0 and x=0,y=1 agree. The held E result alone has the same ambiguity.

A direct qutrit calculation checks the CD and ED signals. Just after GI at 3, D and G have a common-rotation invariant pair with odd rate 1/3+(3x+2y)/48. C brings half its original tag through BC, while E brings its full tag at DE. When D meets G again at 6, the two histories change D's reading by different fractions. Replacing all coherent turns by fair identity-or-swap lotteries keeps the fronts but removes every source dependence in these responses.

## 2b · What can a delay or gain explain?

Assume a common calibrated sampling interval for comparing profiles, with no need to agree on clock origins. Suppose a station changes a series by a scalar causal convolution, shared across its outgoing links or across its incoming links. Allow a different filter for each role, station and preparation. Removing each first nonzero power and coefficient makes the formal logarithms additive. Each station factor occurs once on either side, so every reported cycle difference cancels it. The same is true of any reciprocal filter on a link, even source dependent, and any directed filter fixed across the preparations. Pure delays and overall gains can differ on **every** reading path.

Consequently a static reciprocal propagation model modified only by these filters cannot explain the profiles. This is stronger than rejecting a link gain. It still assumes the common grid and the stated convolution model. Unknown clock dilation, changing directed filters, nonlinear detectors or path changes need separate controls. The calculation explicitly tests a changing one-way tail.

The measured shapes have a material explanation. On this closed colour release each five-write sweep acts by the same unitary at every source setting. At fixed residue within a sweep, a tagged contrast is a sum of oscillations at differences of those sweep phases. Varying the initial colour lottery changes their weights. It can hide or expose a line without changing the sweep spectrum. No independent clock gradient, proper range or physical boundary area follows from the shift of a tail.

**Resolution.** With known fronts and absolute errors ≤10⁻⁵ per normalized lag ratio around the listed native signals, each unperturbed ratio is at most one. The polynomial differences over twelve terms cost less than .000241 on A₂ and .000481 on A₃. Thus B costs less than .000602. Throughout this error interval the derivative 2304/(9−12B)² stays below 32. The errors on x,y are below .020 and .046, so either predicted H rate costs below .00035. This is a precision requirement. Filters that enlarge the ratios require recalculating the bound.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.impulse_cycle` from the repository root.
