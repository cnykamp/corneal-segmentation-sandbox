# MATH 463 report package

## Files
- Math463_Final_Report.pdf: six-page compiled course report.
- Math463_Final_Report.tex: editable LaTeX source.
- pnas-new.cls, pnasresearcharticle.sty, and companion files: class dependencies required to compile the source.

## Rebuild
From this directory, run: tectonic -X compile Math463_Final_Report.tex

The source uses the PNAS two-column research-article class (pnas-new v1.45; pnasresearcharticle v1.3). The additionalelement override intentionally suppresses the Significance Statement float, as required by the course instructions. The abstract is 211 words and the report has five keywords.

The source data and simulation outputs remain in the parent project repository under results/uncertainty_nested_bootstrap/.