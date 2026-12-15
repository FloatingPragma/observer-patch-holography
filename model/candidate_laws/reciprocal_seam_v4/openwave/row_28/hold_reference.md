# Can a local reference run on the very same eight records?

**Yes, on matched calibration copies.** Give seven holders the same colour ray before release. At seven or eight, G and D each see that ray with certainty. Every scheduled visit still runs. A second reference keeps the original blank's pair statistics and gives a smaller, nonzero local signal. Neither needs a pulse during the run.

[Tests](test_hold_reference.py) · [Why calibrate G and D?](relay_scale.md) · [Terminal filters](../row_26/colour_ruler.md)

## 2a · A reference the holders can read

Use the same [nine enrolled holders](../row_26/nine_markers.md), Level 202 radius 3,000, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Keep the fixed exterior and equal-charge colour inputs. Start before DG and count continuing records, including waits. Choose to stop after seven or eight independently of the launch. Use a fresh copy with just one terminal measurement. G is 1549354373 and D is 1549354381.

The possible influences on either record trace back to B,C,D,E,G,H,I. The other holders A,F cannot affect these reads. Prepare the seven on the common positive port ray P. Each relevant swap has even sign and the electric phase is common. Thus the ideal local P, P̄, Z frequencies are 1,0,0. This keeps the local report fixed without copying a later quantum answer into a protected journal.

**Failure control.** Change H alone to P̄. The actual partial swaps deliver that colour to G with probabilities 5/16 and 1/32 at seven and eight. Its signed means change from 3/8 to 15/16 with no detector drift. D's distribution stays fixed because D waits on the last visit. The integer propagation checks that changing any one of the seven changes G's probability between the stops. Seven is therefore minimal when fixing individual equal rays and leaving all other inputs arbitrary.

## A matched exchange price without an individual stationary carrier

On the seven holders choose k disjoint triples uniformly, each with alternating colours in the determinant. Prepare all remaining places on P. Hide the grouping. Any swap permutes the groupings, changing at most a determinant phase. Their uniform mixture commutes with every swap, hence with each partial swap. The argument applies on the causal ancestors of the readings. Exchanges involving A or F lie outside those histories.

For k=0,1,2 the local polarized fractions are 1, 4/7, 1/7. The pair odd frequencies are 0, 1/3, 11/21 respectively. Of 21 pairs, 3k are in the same determinant with odd weight one. Pairs of aligned singles have odd weight zero. Every other pair has weight 1/3 since at least one independent colour is uniform. Mixing these preparations matches an initial GH odd fraction through 11/21. For k=1 the active GH price also matches the mixed reference at one third odd. This construction does not match the general change from initial to active odd rate.

For k=1 optionally replace the aligned P by Z on half the trials, using the [same random port](../row_26/colour_ruler.md) and the original P,P̄,Z filter throughout. Averaging over the unmarked settings, every pair among the seven now has marginal I/9. Indeed 3 of the 21 pairs give the uniform odd sector, 6 the uniform even sector by the port second moment, and 12 the uniform pair. The terminal sign mean is 2/7. The original three-outcome contrast g is −1/14. The filter setting is matched to the preparation, which is why this comparison survives the average. Higher correlations can still differ.

## 2b · What the calibration buys

A common launch with the terminal choice withheld fixes the emitter distribution across the two stops. Under the [factored loss model](relay_scale.md) its drift ratio is one. Measure the same nonzero local contrast at eight divided by seven to recover each detector drift. G alone tests a common multiplier. Add D to separate the spoke and tip changes. For an ideal reference with true absolute contrast c and errors at most ε<c on each mean, the ratio differs from one by at most 2ε/(c−ε).

The preparations, aligned filters and transfer of detector gain between the calibration and transmitting copies are supplied. The first reference changes the pattern of exchanges. The second preserves a local comparison statistically and need not keep an individual colour in place. A drift depending on the preparation, a coupling affecting the storage itself, or a terminal-time-dependent launch choice would need independent controls. This calibrates contrast on the registered record clock. Optical area, travel time and cosmological expansion require further evidence.

Run `.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_28.test_hold_reference` from RER.
