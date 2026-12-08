# Figure 3 reproduction comparison

## Biomarker and tissue overlap

- Significant CEDAR biomarkers: **29** (target: 29; FDR <= 0.05 after variance filtering).
- Figure 3a published gene-label overlap: **24/24**; all 29 DE genes are checked against the HPA atlas, with 5 absent.
- HPA-absent DE genes: AC104109.4, SOX9-AS1, AC103740.1, LINC00926, AC139099.4.
- Figure 3a top-29 HPA tissues, in order: liver, bone marrow, tonsil, lymph node, spleen, ovary, pancreas, breast, urinary bladder, thymus, appendix, tongue, epididymis, skeletal muscle, fallopian tube, adipose tissue, esophagus, skin, rectum, thyroid gland, salivary gland, endometrium, kidney, parathyroid gland, smooth muscle, gallbladder, stomach, occipital cortex (white matter), prostate.

## Figure 3b PDAC relative proportions

Published proportions are approximate values digitized from the authors' Figure 3 SVG (`Figures/biomarker_source.svg`). Shares are averaged within diagnosis, then normalized to PDAC + other diagnoses for each tissue.

| Run | Tissue | Paper PDAC | Ours PDAC | Ours - paper |
| --- | --- | ---: | ---: | ---: |
| All PDAC | liver | 0.8063 | 0.9734 | +0.1671 |
| All PDAC | small intestine | 0.6597 | 0.4770 | -0.1827 |
| All PDAC | lung | 0.6298 | 0.5383 | -0.0915 |
| All PDAC | gallbladder | 0.6054 | 0.8470 | +0.2416 |
| All PDAC | kidney | 0.5917 | 0.6195 | +0.0278 |
| No liver metastasis | liver | 0.7956 | 0.9625 | +0.1669 |
| No liver metastasis | small intestine | 0.6521 | 0.4772 | -0.1749 |
| No liver metastasis | lung | 0.6254 | 0.5377 | -0.0877 |
| No liver metastasis | gallbladder | 0.6052 | 0.8097 | +0.2045 |
| No liver metastasis | kidney | 0.5901 | 0.5962 | +0.0061 |
| Stage 1-2 PDAC | liver | 0.6896 | 0.9190 | +0.2294 |
| Stage 1-2 PDAC | small intestine | 0.5806 | 0.5032 | -0.0774 |
| Stage 1-2 PDAC | lung | 0.5687 | 0.5417 | -0.0270 |
| Stage 1-2 PDAC | gallbladder | 0.5540 | 0.6025 | +0.0485 |
| Stage 1-2 PDAC | kidney | 0.5513 | 0.5605 | +0.0092 |

## Reasons for differences

- The authors' `deconvolve_cfRNA.R` passes `kernal="linear"`; `e1071::svm()` expects `kernel`, so the published script silently uses its default radial kernel. This reproduction follows the requested linear kernel.
- The requested analysis uses `log1p()` cf-normalized + TMM counts for the DE input and per-sample deconvolution. The authors' `main_script.R` sends the unlogged normalized matrix to `svm_decon()`, which changes the fitted coefficients.
- DE selection is CEDAR-only as in the paper. Figure 3b deconvolution uses all 248 public samples (CEDAR and BCC), matching the authors' `dc_list`; non-PDAC diagnoses are retained in all three comparisons.
- For direct comparison, Figure 3b uses the five tissues labeled in the published panel rather than dynamically reselecting tissues after changing the kernel and log transform.
- The atlas is read from the repository's compressed `Analysis_Scripts/Tissue_RNA_Atlas.csv.gz`; no file is copied into or written over the authors' checkout.
