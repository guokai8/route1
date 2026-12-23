Dear Editors,

We submit our manuscript, "Reliable prediction intervals for perturbation-response models via measurement reliability and conformal calibration", for consideration as an Article in Nature Methods.

Models that predict transcriptional responses to genetic and chemical perturbations are increasingly used to prioritize experiments, but they provide no reliable indication of which individual predictions can be trusted. Current benchmarks report average performance, and model confidence scores carry no statistical guarantee. Our manuscript addresses this problem with a method that requires no change to the prediction model.

The central observation is that the split-half reliability of each measured response limits the accuracy that any model can be shown to reach for that perturbation. We confirmed this ceiling with two independently conducted CRISPRi experiments on 1,845 shared targets (slope of observed on expected correlation, 0.94). Across nine CRISPRi screens, the ceiling shows that in genome-wide screens 71–92% of targets cannot be shown to be predicted with r > 0.5 by any model. Most of these targets were effective knockdowns without a detectable transcriptional response, rather than responses that were undersampled. This changes how genome-wide benchmark results should be read, and it gives experimentalists a per-gene indication of which perturbations are evaluable at a planned depth and how many cells the responding ones would need.

Because reliability largely transfers across cell lines and laboratories, it can be predicted before screening. Used as the error scale of split-conformal calibration, stratified by prior availability, predicted reliability raised coverage of the least reliable third of perturbations from 0.76–0.85 to 0.83–0.91 and enabled false-discovery-rate-controlled selection of accurate predictions. Generic adaptive conformal methods used in recent benchmarks did not achieve this improvement. We tested the method on a genome-wide screen held out during development, with the analysis and five endpoints fixed before the data were downloaded; all five endpoints were met. The same test revealed under-coverage of perturbations with complete priors, which calibration stratified by prior availability corrected; we report this stratification as a post hoc analysis that needs confirmation on a further held-out screen. The approach also applied to GEARS and a fine-tuned scGPT and to combinatorial CRISPRa and chemical screens.

We believe the work suits Nature Methods because it provides a general, model-agnostic method for reporting each prediction of a perturbation model with a calibrated error bound, together with practical guidance for new screens: a test for inflated reliability using non-targeting guides, a per-gene ceiling atlas, an estimate of the pilot size needed (about 250 perturbations) and an open-source Python package (relconf). It should interest developers of virtual-cell and foundation models, groups designing Perturb-seq screens and statisticians working on uncertainty quantification. All analysis code is available at https://github.com/guokai8/route1, and all data analysed are public.

[AUTHOR TO CONFIRM: This manuscript has not been published and is not under consideration elsewhere. All authors have approved the submission. The authors declare no competing interests. Any related manuscripts or preprints should be listed here.]

[Optional: suggested and excluded referees.]

Sincerely,

Kai Guo
[Affiliation]
guokai8@gmail.com
