# Can late reports be compared with one byte per lane?

[Previous comparison](LATE.md) · [Hinge Pairs](README.md) · [Control](../hinge_corners/README.md)

**2a and 2b · OPH-09 to OPH-11.** Packet magnitudes can reveal age and the earlier comparison uses common integer units. Pass only the residue of each received lane total modulo 251, multiplied by one independent nonzero factor per home in that field. Keep the factor fixed across a home's lanes and arrivals. The reader receives unsigned bytes without the factors. No integer packet sizes, contacts, signs, labels, gains, rates or matching origins. This tests a specific coarse reader on the existing laws. The final law remains open.

Use the same shuffling, local offsets, training and withheld interval as in the late comparison. Keep the same roots and tree priority and use fresh openings 14130282 through 14130285 on Levels 0 through 3. Draw the factors from 1 through 250 with the trial seed plus 2000. Run the entire integer law before reducing the received words. Repeat on Hinge Corners.

Fit the five coefficients over the field for every possible other lane at all nine lags. Require a unique match and full rank. Allow a different transmission factor at each directed contact. Infer the square of the common gain, the local response in the field and the ratios of squared readout factors. Require the product of opposite transmissions to equal minus the measured squared gain. Require consistent delays and squared scale ratios on every loop. No unwrapping from residues is claimed.

Predict eight subsequent reports per lane with no new inputs. Compare all contacts and relative origins against the controller after fitting. With the fit fixed, test whether an arbitrary lost interval can be recovered in either direction from any three consecutive complete groups. For 15 consecutive groups this would imply correction of two arbitrarily damaged groups. Test this decoder on two changes, including damage to both endpoints of the window. Document which losses the bound covers and whether a symmetric or silent input leaves ties.

## Stronger check after the byte comparison

The two outside groups of a triple should determine the middle group once the directed coefficients have been learnt. Across each contact, the common sent value at one end and the common value one step later at the other end are related by an affine map. Go twice around an odd ring, alternating between the two kinds of values. Opposite transmissions multiply to minus the common squared gain, so the resulting multiplier should be minus one. This fixes the unknown and allows propagation. Check all thirteen ways to recover the middle group in each fifteen-group window. Reject an incompatible cycle and show that a bipartite graph can leave a tie.

The backward and forward terms in the recurrence are invertible. Check whether any three out of four successive groups determine the fourth. This would give distance at least seven across fifteen groups and correct three entire groups. Keep the two-error test. Add a check of all 455 sets of three changed groups on Level 0 and three changes on every larger screen. These tests reuse the byte releases after fitting. A group is a vector of aligned readings across all homes. The promise concerns damage after inference.
