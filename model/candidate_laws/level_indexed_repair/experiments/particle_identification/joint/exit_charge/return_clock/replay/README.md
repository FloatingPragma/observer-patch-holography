# Can two opposite launch signs be distinguished at the receiver?

On a bounded Level 202 ring, station 33358336 receives a payment on credit 1, forwards it, then receives the return on credit 2. Changing the sign at the source leaves those readings and the station’s signed job prices identical. The nine-frame replay follows the checks needed to interpret those records as measurements.

| Comparison | Observer reading |
| --- | --- |
| [Change the launch sign](../sign_preparation/README.md) | Both sources deliver +⅓ of signed work at 33358336. Both deliver −⅓ at the middle station of the reflected guide. |
| [Calibrate on a continuing ring](../continuing_calibration/README.md) | Retaining the doors from earlier payments predicts all 24 held first catchers before launch. Resetting the doors predicts eight. Given the inward tickets and door changes, all 24 weighted outward counts are recovered. |
| [Bracket the first forwarding wait](../delay_bracket/README.md) | The middle sees the first science receipt and onward issue on one credit. The neighbouring pilot encloses both events between its opening mark on credit 1 and the acknowledgment on credit 2. A physical upper bound needs a calibrated pilot interval and a common stationary rate. |
| [Reverse a current after launch](../field_reversal/README.md) | Changing the current at the turnaround changes both signed preparations’ returns equally. With a fixed guide, changing a remote current leaves both returns unchanged even though the monitored face readings match the local drive. |
| [Pass both releases through the same receiver](../field_reversal/common_receiver/README.md) | The two-station totals stay at +⅓ and −⅓ relative to their own openings. At the shared 33363969→33360896 crossing the receiver gains −⅓ in both histories. Reversing the exterior current changes its next payee identically. |
| [Read the branch from a delivered page](../field_reversal/common_receiver/packet/README.md) | Three prepared marks and its own earlier receipt let 33360896 identify the branch that supplied the common payment in 36 of 36 releases. Removing the reference mark makes both orders indistinguishable. |
| [Exchange clock roles](../delay_bracket/reciprocal/README.md) | One pilot interval encloses two middle intervals; one middle interval encloses three pilot intervals. Moving the same three driver receipts later restores a constant-period dating. |
| [Date both turnaround waits on one watch](../delay_bracket/reciprocal/turnaround/README.md) | The outside watch distinguishes four settings with identical endpoint door sequences. Moving the final issue within its receipt interval changes the inferred transit time. |
| [Identify the first exchange (OW-03)](../../cyclic/impulses/pilots/README.md) | On a separate two-clock preparation, the catcher's own payment order distinguishes all 1,276 direct flights, 1,276 returns and 1,276 blanks. The pump-fed clock alone can power a return with the launch off. Proper time per mark remains open. |

These comparisons address charge, its sign and force (OW-01/12/20), and the timing premises for recoil and range (OW-02/26). Electric coupling, an inertial mass and a gravitational range change remain open on these releases. The continuing calibration is a separate run on the six-station apparatus.

Run `python3 -IBS cards.py` here to check all nine comparisons against the archived records and compare the replay byte for byte. Add `--write` to rebuild the [player data](replay.json). Each evidence page links the acquisition, records and independent reader for its run.
