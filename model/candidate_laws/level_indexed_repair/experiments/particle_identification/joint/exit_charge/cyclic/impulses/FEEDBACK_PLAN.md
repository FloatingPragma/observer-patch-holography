# Follow-up after the isolation control

**2a and 2b.** The outward opening failed the isolated twelve-exit
forecast on 44 AB and 44 BA trials. With the rim facing inward even
the blank sometimes failed. A first pass through the archived words
found no payment from outside the rim back to it. This motivates
a new prediction on the same records. The test is retrospective.

Freeze the first-exit table. Starting from the outward blank, predict
the six output counts of each preparation and probe, now including
every return. For an empty rim whose next door pays the ring third,
the number of returns after x arrivals is the positive part of
floor((x−1)/3). For a rim that pays inward first it is floor((x+1)/3).
Use the least solution of the coupled payment equations. Require the
prediction to hold for every arm on both rim settings without using
the current arm's measured return counts. Check the absence of
outside payments independently from the recorded contacts.

Test separately how far the inference works in reverse. Give a reader
only the matched blank and the post-preparation probe exits. Hide
all donor and ring records. Keep all arms that agree, distinguishing
the net change from the sequence that produced it. Test disjoint
groups of three catchers, each predicting the other group's reports.
Explicitly retain every tie. Then test whether the reader can dispense
with the list of arms by using actual returned payments. A surviving
tie is evidence against identification for those data.

For independent verification use further orientations and the same
two detectors. Change the initialization in an additional control
to put the inward door second. The transfer equations must predict
these exposures before inspecting the answers. No physical time or
kinetic energy is inferred from a paid count.

The [frozen forecast](challenge.py) uses the outward blank on each
of the same 320 openings. Rotate A, B and C by 1 through 5 in order,
repeating every five openings. Use the same twelve preparations.
Set the inward door second. The SHA-256 of the ordered array of
rotations, six preparation exit totals and all twelve sets of
probe counts per preparation, before acquiring the new books, is
`64311e57ec11b57196e7f2d2485a76d55ab5118c3f3fb00522f327396e65d83a`.
Check every entry and both collars. Do not select trials using
observed returns. The inverse check will use the two-probe response
table inferred from the first enrollment. The transfer model assumes
that no outside payment reaches the rim. Verify this separately.
