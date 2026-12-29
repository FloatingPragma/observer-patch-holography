# Can one grant carry an even tour through the other lane and return?

**Yes on 21 of the 27 enrolled even contours of the complete Level 1 sphere.** Start one register at home 0 with one science grant. It traverses a five-contact odd connector into the other lane, follows the chosen even contour there, then returns to its original launcher on a different nine-contact connector. Both launch lanes work. A matched reference traverses just the two connectors. On Level 2 none of the tested five- or nine-contact exit connectors completes this comparison. The observers have measured paid paths. Comparing their phases requires a further calibrated experiment. [Two-lane phase protocol](../phase_scan/)

## Why the obvious return fails

Write **H** for the five-contact boundary of the first based cap and **T** for any nonempty even contour in the [full-sphere survey](../README.md). A grant switches lane at each payment. If it could traverse H, T, H in order, it would execute T in the opposite lane and return to its launcher. Both H traversals in this proposed measurement have the same orientation, also used in the H–H reference.

A register’s first payment fixes its initial door. On its next payment it must use the cyclic successor of that door. Apply this test at every repeated register of the requested path. It is necessary for one free grant. It is also sufficient for the specified prefix: place a resident at each required sender, set each one's first door to the first requested payment there, put the single surplus at the launcher and leave the exterior vacant. Induction on the bilateral payments then gives the entire prefix. It need not end at clearance.

| Complete sphere | Even contours | H–T–H trials, both orientations and launch lanes | Complete H and T before the final H fails | Complete all three |
| --- | ---: | ---: | ---: | ---: |
| Level 1 | 27 | 216 | 104 | 0 |
| Level 2 | 109 | 872 | 436 | 0 |

All remaining cases first diverge during T. Each trial runs the reference repair to clearance. Both ends of each paid contact are retained. On Level 2 contour 81, register 1 receives the returning grant after 273 contacts. The proposed third leg calls for register 32. On its own second credit register 1 pays register **6** instead. The same local conflict occurs after 59 contacts on Level 1 contour 24, where the desired register is 8. The five-contact H–H standard and each direct single T complete from both launchers on their own preparations.

## A different exit gives a positive comparison

Keep H fixed and replace its second occurrence by **K**. Require *both* H–T–K and H–K to be possible with the same directed connectors. Enumerate every simple odd circuit through home 0 up to nine contacts without passing through the collector. Level 1 has 16 directed choices and Level 2 has 12. These include the forward and reverse five-contact reference, and all tied shortest independent odd circuits, which have nine contacts.

One exit succeeds. On Level 1 its successive homes are **0, 8, 11, 9, 32, 36, 22, 2, 3, 0**. With forward H and a reverse T, 21 different even contours admit H–T–K and the H–K reference, yielding 42 measured triples across the two launch lanes. Running K backwards, returning by the reversed H, or using the other exits in the menu supplies no full triple. The bounded result leaves longer connectors untested.

For example, on contour 2 the grant from register 0 reaches register 1 on that register’s first credit after five payments. It completes T and reaches register 1 again on its second credit after 17 payments. K returns it to register 0 on its first credit after **26** payments. The H–K reference takes **14** payments and the direct T takes **12**. Turn the initial door one place and the very first contact changes. Leave the first previously unused relay on K vacant and H and T still complete, but the grant stops on payment **19**, before returning to 0.

The successful triples, their connector references and their direct same-launcher tours require *different initial doors on shared registers*, even if all are admitted on fresh copies. The reader checks this incompatibility for every successful comparison. A common coherent action for H and K across these preparations would let the phase protocol compare the two lanes on one receiving apparatus. The native records here establish the transport and its endpoint. They do not establish coherent scalar phases for these preparations or an electric charge reading for OW-01.

A [later pilot query](which_path/README.md) distinguishes every completed tour from its bypass even after removing the source marks.

Run `python3 -IBS read.py` for the local-door certificates, exhaustive short-exit comparison, [receipt archive](books.json.gz) and [replay](replay.json). Run `python3 -IB acquire.py` with the candidate’s NumPy environment to repeat the native releases.
