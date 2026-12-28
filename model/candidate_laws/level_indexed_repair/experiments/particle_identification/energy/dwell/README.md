# An absolute reference distinguishes three mounted energy preparations

In the bounded Level 202 chamber, Ada and Bea recorded identical values for all 28 short-delay converter words under each of three preparations. The original has one populated bound p-mode. The two-branch control populates offsets −1/2 and +1/2 equally. The three-branch control populates offsets −1, 0 and +1 with weights 1/4, 1/2 and 1/4. Every branch has the same spatial preparation and participates in the detector response. Constant sector offsets cancel from internal optical transitions. [Original impulse measurements](../../../../openwave/chamber/books.json) · [Earlier words and forecasts](branches.json)

An external phase reference reads sin(Et) for the original eigenmode. The two mixtures multiply this reading by cos(t/2) and cos²(t/2), respectively. The earlier un-kicked words bound the original energy between −0.123428 and −0.118759 in chamber units. Extending the dwell to four of those units gives disjoint forecasts and four independently decoded readings.

| Exposure | Forecast as a fraction of full scale | Signed 24-bit reading |
| --- | ---: | ---: |
| Original | −0.4740 to −0.4573 | −3,906,502 |
| Two populated offsets | +0.1903 to +0.1973 | +1,625,678 |
| Three populated offsets | −0.0821 to −0.0792 | −676,521 |
| Blank | Within half a code of zero | 0 |

Ada at station 0 and Bea at 5 each read the result from a funded v0.1 notebook. Their final receipt clocks are 5,077 and 11,154. The dwell is a separate calibration of the installed phase reference. [Registered exposure](DELAY_PLAN.md) · [Four native books](dwell-books.json)

For a symmetric population of offsets δ, the long reading is sin(4E) times the mean of cos(4δ). The original reading requires that mean to exceed 0.98268 after rounding and energy uncertainty. Since 1 − cos(4δ) ≥ 1 at least a quarter-turn from the nearest integer turn, at most 1.732% of the detected population can lie that far from phase alignment. Small or periodically aliased offsets can still agree. The energy belongs to this mounted bound state. [Record-only reader](read.py) · [Short- and long-delay propagation and native replay](acquire.py)
