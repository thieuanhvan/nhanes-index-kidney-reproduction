# Independent second builders for the 25 non-reproduced papers (post hoc, 10/12/2026)

Design: five fresh agents, blind to the first builders and to all results, rewrote the 25 builders from the brief, the locked spec table and the full texts (extraction/m1_builder_brief_b2.md); fitted with the unchanged runner (tools/m1_run_b2_i139.py, output extraction/m1_results_b2_i139.tsv); comparison tools/m1_b2_compare_i139.py, extraction/m1_b2_compare_i139.tsv.

Results
- Agreement between builders: reconstructed OR within log 1.10 in 22/25 papers (median |dlog OR| small; largest edaf91172c 0.313, ea130293e0 0.175, 79f1e21c4c 0.112).
- Second builder passes 2/25 (strict): 9cd1df095e and cf0849f17f. In both, the paper states median/mode imputation of covariates; the first builder used complete case (N 2758 and 2908), the second applied the stated imputation (N 7775 vs 7772; 3755 vs 3937). These are errors of the first reconstruction, not of the papers.
- 3865be04bf: both builders give OR about 85 per unit because the paper writes FIB-4 in µkat/L, while its quartile cuts (0.63/0.92/1.35) are on the usual U/L scale. On the U/L scale the reconstructed OR is 1.78 (first builder) and 1.77 (second) against 1.85 published, N +10.2 %: near pass. Classified as a reporting inconsistency in the paper (units), reproduced under the U/L reading.
- Remaining 22 papers fail under both builders. The second builder's N is within 15 % of the published N in 5/25 papers only, so N differences persist under an independent implementation.

Effect on reproduction counts (42 testable): strict 10 -> 12, near 7 -> 7 (8 with the FIB-4 U/L reading), fail 25 -> 23 (22). Reproduced 17/42 -> 19/42 [0.3122; 0.6005], or 20/42 [0.3336; 0.6228] with the U/L reading.
