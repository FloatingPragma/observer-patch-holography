# Can late reports recover the rings and predict unseen transmissions?

[One byte per lane](BYTE.md) · [Hinge Pairs](README.md) · [Hinge Corners](../hinge_corners/README.md)

**1, 2a and 2b · OPH-09 to OPH-11.** Ask what shape and comparison rule observers can recover from the contact graph they inferred, without the original corner labels. The final law remains open. A triangulation of reports alone establishes neither physical distances nor an additional spatial dimension.

Use two releases per law and level. Take seeds 14130286 through 14130289 in Level 0 to 3 order for the first, and add four for the second. Use roots 0, 12, 7 and 5, reversing tree priority on odd levels. Apply the same 22-group blinded one-byte procedure as before. Keep the same anonymous lanes and offsets across the two releases by using the first seed for these shuffles. Use each release's own seed plus 2000 for its independent scales. Execute both integer repairs and packet evolutions through 40 arrivals.

* Infer the graph from the first release. From its unlabelled connections list all simple cycles of lengths five and six. Require each edge on two rings, each pair of lanes at one home on exactly one ring, consistent opposite orders along shared edges, connectivity and Euler characteristic two. Predict the controller's corner incidences before seeing them. Keep the orientation convention arbitrary.
* With that graph and alignment fixed, take a spanning tree of the homes in anonymous order and add one contact closing an odd cycle. On the second release fit coefficients only on these contacts. Require an independent estimate of each home's response from an incident direction. Choose the root of the squared gain using the extra edge. The products around oriented rings should then determine all unseen transmissions. Use the other root as a control.
* Predict eight later deliveries per lane on the second release. Score each omitted directed coefficient by comparing with the independent local fit afterwards. Test a changed sign on a single omitted contact preserving both directions' product. Verify all corner sets against the preparation afterwards. Keep the graph and its chronology conditional on the original reader's assumptions. A new opening on the same contacts tests transfer between repairs. It does not test the discovery of a new graph in the second release.

## A test of correction using only the measured rings

Treat one undirected contact as one symbol consisting of the two measured transmissions. Hold the inferred surface and squared gain fixed. Without supplying a signed root, try correcting one bad contact or two known erasures. Each side belongs to two rings. Require a strict majority of the twelve five-sided products to identify the root. Two distinct rings must share at most one contact.

Use the same second releases after the forecast above and count these as replays. In turn, change each transmission pair by multiplying one direction by a nonzero factor different from one and the other by its inverse, keeping reciprocity. Use each possible nonzero factor other than one on the first contact at Level 0. Check a one-direction change, erasure of two contacts and the sharp three-contact ambiguity around a single home. Distinguish an error in the reported coefficient from a failed comparison during repair.
