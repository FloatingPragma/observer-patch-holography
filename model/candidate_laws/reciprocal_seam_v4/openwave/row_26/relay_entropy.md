# One transmission identifies the stationary colour entropy

**A pair of observers can locate the entropy maximum without reading the interaction price or fitting a gravitational strength.** At that preparation a two-contact colour relay reaches precisely the best mean match obtainable by measuring one unknown input and preparing an output from the result. The same receivers distinguish both sides of this point. The colour lengths remain fixed.

[Same launches and recorded frequencies](colour_ruler.json) · [Four stations and proof](colour_ruler.md) · [Product inputs and explicit relay](test_relay_entropy.py) · [Checked derivatives](ColourRuler.lean) · [OPH entropy convention](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean)

## 2a · Compare one local reading and one remote reading

Use D, G, H and I on the [nine-holder guide](colour_ruler.md). At the cut before DG, choose one of the four common three-colour bases uniformly. With probability w give G and H two distinct, uniformly ordered names in that basis. Otherwise give them the same uniformly chosen name. Withhold the setting from the transmission trial. D chooses its own input independently. These are classical mixtures of product inputs. The four bases are the coordinate basis and the three bases with entries exp[2πi(jx+kx²)/3]/√3 for k=0,1,2, where j labels the name and x the component.

Averaging the identical names gives the uniform even preparation. Distinct names give half uniform even and half uniform odd. This follows by summing the twelve same-name projectors, which give I+Swap. Thus the initial odd fraction p=w/2. On separate copies after DG, G and H read s=(p+1/3)/2. At two, H can read the mean match F of D's input. From the [full three-outcome contrast](colour_ruler.md), **F=1/3+s/2**.

| w | Local s | Remote F | DI contrast at three |
|---:|---:|---:|---:|
| 1/3 | 1/4 | 11/24 | 5/32 |
| 2/3 | 1/3 | 12/24 | 1/8 |
| 1 | 5/12 | 13/24 | 3/32 |

These are predicted probabilities on the specified v4 follow-up, corresponding to p=1/6, 1/3 and 1/2 in the receipt. Absolute errors smaller than 1/48 separate the three F readings. To use the absolute relay bound, calibrate the terminal effects or apply the matched endpoint controls and verify their noise model. The measurement uses fresh trials. A single unknown input cannot be copied for comparison.

## Why 1/2 is special

Give the relay only the colour, with no side information or shared entanglement. Withhold the port and basis labels until the output is committed. Use the same channel on every trial. For a strategy that measures effects Mⱼ and prepares outputs σⱼ, the [second moment](colour_ruler.md) gives

    F = Σⱼ [tr Mⱼ + tr(Mⱼ σⱼ)] / 12 ≤ 2 tr I / 12 = 1/2.

This is the [one-copy estimation bound](https://arxiv.org/abs/quant-ph/0410207) on this finite lottery. The bound concerns [measure-and-prepare channels](https://arxiv.org/abs/quant-ph/0302031). It is exact. Draw the same 24 ray labels R as in the second moment, use effects R/8 and return the selected ray. The resulting channel is (X+tr(X)I)/4. It equals the entire DH channel at s=1/3, including coherent inputs. At smaller s mix that relay with a uniform answer. At larger s the bound excludes every such relay. Ordinary v4 turns cross the bound with separable GH preparation. This does not certify entanglement in the input pair.

**Use the full F=(3A+2B−1)/2.** A relay using the twelve positive-port effects P/4 and returning P gives A=3/5, better than the highest match in the table if one counts only positive inputs. Its B=1/10 brings the inferred F back to exactly 1/2. The inference from A and B uses linearity of the one channel across all settings.

For an unknown pure input drawn from a lottery matching the uniform second moment in dimension d and two balanced swaps with fresh uniform bystanders, the blank has gain 1/4 and fidelity 1/4+3/(4d). Equality with the one-copy bound 2/(d+1) gives (d−1)(d−3)=0. Three is the only nontrivial dimension under these conditions. Changing the number or angle of the turns changes the threshold. This comparison does not derive the matter code.

## Which stationary quantity has been established?

Use the regional algebra that distinguishes exchange parity and leaves the six even and three odd names unresolved. At GH the two sectors are uniform. Write h(s)=−s ln s−(1−s)ln(1−s).

    Logical entropy  H = h(s)
    Edge term        Z = (1−s) ln 6 + s ln 3
    Total          H+Z = ln 9 − D_Bernoulli(s ‖ 1/3).

Consequently F=1/2 selects the unique maximum in this invariant family. Outside it a coherent combination of |11⟩ and the odd 23 ray with probabilities 2/3 and 1/3 gives the same F. Just before GH it retains an eigenvalue at least 1/2. Its full colour entropy is below ln 9. The unresolved-sector interpretation requires the stated register and preparation. At that point **H′=ln 2 and Z′=−ln 2** per unit s. Equivalently the edge change per radian of the GH exchange action is −2 ln(2)/π. The upper bound uses precisely the available sector dimensions. The [choice of reports](centre_test.md) matters if the experiment is extended to other cuts.

There is a second entropy check available from the receiver alone. In a shared basis the correct-name probability is F and the two wrong names have probability (1−F)/2 each. The conditional entropy is U=h(F)+(1−F)ln 2. At the reference, dU/ds=−ln(2)/2. Two independent uses give the same first variation as Z, so H+2U is also stationary. The factor two counts two fresh preparations. The [continuing relay](continuing_entropy.md) fails this balance for every length in the stated class. Keeping the [full pair of answers](joint_answers.md) also gives a positive residual under its separate calibration. **A second derivative separates the proposals.** Z″ is zero and (2U)″ is −2 at the reference. The linear agreement alone cannot select an area measure.

## 2b · What a physical boundary would have to do

If this logical register belongs to an admitted proper ball, the reference is its vacuum, and the s variation holds its proper volume fixed while saturating the generalized entropy ceiling at the reference, the [OPH stationary-path theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40-L53) requires

    η dArea/ds = −ln 2,     or     η dArea/dF = −2 ln 2.

That is a falsifiable target for an independently calibrated boundary. The [six colour distances](frame_average.md) give zero change, including when all six remain well resolved. A [tagged field return](../row_27/relay_return.md) distinguishes a skipped mirror operation on these preparations. With matter held, the same readings can come from a local mirror. Declaring Z/η to be physical area would put the answer into the premise. The established maximum is for the two colour sectors. [Fixed-volume entanglement equilibrium](https://arxiv.org/abs/1505.04753) requires the physical region and its metric response. A further identification of the same source with stress and an independent determination of η are needed before applying the [spherical release comparison](one_ricci.md). Neither excess galaxy gravity nor an excitation mass follows from the relay threshold.
