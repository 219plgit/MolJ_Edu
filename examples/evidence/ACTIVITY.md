# Advanced activity — when experimental techniques disagree

**Setting:** undergraduate to postgraduate; simulated evidence. The two
assays below are fabricated for teaching, not measured SNARE kinetics.

1. Assemble the eight VAMP2 pieces and enumerate the admissible first additions.
2. Open `vamp2_measurements.csv`. What is directly classified by each assay?
   Which experimental conditions must be comparable before one can pool counts?
3. Predict whether the two datasets favour the same order of SNAP25 and
   synaptophysin. Explain why 100 and 40 classified events provide different
   sampling precision, and why an 85% accurate classification matters.
4. Calculate source-only and pooled predictions using the command in README.
   What do the credible intervals mean? Does a pooled estimate resolve the
   discrepancy, or simply express a shared-mechanism assumption?
5. Interpret the positive and negative Shapley values. Change the hypothetical
   accuracy of assay B or switch the unmeasured-state policy; explain the
   resulting differences. How could a real experiment discriminate competing
   mechanisms?
6. Never use a structural confidence score as a next-event count. Explain what
   calibration or observation model would be needed to use time-resolved cryo-EM
   populations or binding rate measurements.

Teacher's generated results are in `vamp2_report/`.
