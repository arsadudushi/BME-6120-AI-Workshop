**Figure 3: Tissue deconvolution of PDAC cfRNA biomarkers**

**Fig. 3a.** Heatmap of z-score-normalized Human Protein Atlas v22.0 expression for the 29 CEDAR DE biomarkers across the top 29 tissues, ordered by summed z-score in our script. Five biomarkers absent from HPA were omitted, leaving 24 genes.

**Fig. 3b.** Relative tissue proportions from nu-SVR deconvolution, averaged within PDAC and other-diagnosis groups and normalized to sum to 1. The all-PDAC run used 248 public CEDAR and BCC samples; restricted runs omitted PDAC samples with liver metastasis or stage 3-4 disease. The PDAC liver proportions were 0.9734, 0.9625, and 0.9190, respectively, compared with approximate paper values of 0.8063, 0.7956, and 0.6896; the dashed 0.50 line marks higher PDAC contribution.

**Figure 4: PDAC classifier cross-validated in the CEDAR cohort**

**Fig. 4a.** Seed-5 out-of-fold PDAC scores by diagnosis from three 10-fold experiments. Group sample sizes, ordered Benign/PDAC; Benign/Pancreatitis/IPMN/PDAC; and Benign/Pancreatitis/IPMN/PDAC/Other Cancer, were 48/20, 48/59/16/20, and 48/59/16/20/10. Seed-5 medians in the same orders were 0.124/0.666, 0.098/0.152/0.110/0.592, and 0.072/0.144/0.108/0.616/0.080. Boxes show the 25th, 50th, and 75th percentiles; whiskers extend to 1.5x the interquartile range.

**Fig. 4b.** Overall ROC curves from seed-5 out-of-fold PDAC scores; sex-stratified curves were unavailable because sex was removed from public metadata. AUCs (95% CI: TODO), followed by paper AUCs (95% CI: TODO), were 0.944/0.945 for PDAC vs Benign, 0.958/0.965 for PDAC vs Non-Cancer, and 0.962/0.956 for PDAC vs All. Across seeds 1-5, our AUC ranges were 0.944-0.961, 0.953-0.960, and 0.951-0.967.

**Fig. 4c.** ROC curves using the public age bins (35 or younger, 36-45, 46-55, 56-65, 66-75, and 76 or older), not exact ages. Seed-5 AUCs (95% CI: TODO) for ages 56-65/66-75/76 or older were 0.821/0.894/1.000, 0.930/0.929/1.000, and 0.917/0.938/1.000 across the three experiments; ages 35 or younger and 36-45 were not estimable, while the 46-55 bin had one PDAC case and an AUC of 1.000 in each experiment. The paper's age-split AUCs were 0.918/0.955, 0.956/0.962, and 0.943/0.946.
