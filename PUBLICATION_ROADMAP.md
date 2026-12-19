# Research roadmap — corneal segmentation

This repository is a preliminary experimental workspace. Existing baseline rerun is not clinical validation. The spatial CTMC sensitivity study is a separate mathematical-biology investigation; do not treat it as a validated clinical model.

## Research goals
- Establish reproducible segmentation baselines and characterize errors (glare, merged cells, boundary errors, illumination artifacts) with pre-specified metrics and uncertainty.
- Separate development, fixed public holdout, partially labeled cohorts and any future independent external dataset; never tune on the holdout. Report small samples, image-level variability, and missingness. Compare conventional and appropriately qualified ML baselines only under an approved protocol.
- Seek appropriate domain-expert evaluation of biological and clinical relevance; only propose clinical claims supported by authorized data and rigorous validation. No clinical use or diagnostic performance claim from a preliminary study.
- Keep the graph-based CTMC study and imaging pipeline linked only by justified mathematical/biological assumptions and independently verified evidence; document sensitivity and limitations.
- Before considering a manuscript, verify data permissions, provenance, attribution, human-subjects requirements, independently reviewed scientific results and venue policies. No patient data, identifiable images, unpublished annotations or credentials in Git. Preserve failed experiments. No unauthorized external communications, new paid resources, data use, or publication.

At session start, read README.md and this roadmap; report evidence status and the smallest next defensible research milestone. Publication strategy is maintained privately by the project owner.
