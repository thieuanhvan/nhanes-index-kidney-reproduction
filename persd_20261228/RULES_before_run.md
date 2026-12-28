# Added analyses: rules fixed before running (28/12/2026)
A. Registered per-SD comparison (protocol section 6, M1, Rounding), so far not implemented (deviation 15).
 - Applies to testable papers whose published OR has fewer than 3 significant digits after subtracting 1, and whose target is a continuous exposure. Categorical contrasts have no per-SD scale and keep the original comparison.
 - SD: survey-weighted SD of the target variable in the analysed complete-case sample of the FIRST reconstruction, with the weight that reconstruction used. Unweighted SD as sensitivity.
 - d_SD = |log OR_rebuilt - log OR_published| x SD. Same tolerances (log 1.25, log 1.10); the registered rounding-equality clause stays as the alternative pass; N criterion unchanged.
 - Report the new reproduction count whatever its direction, and the number of papers where OR = 1 would pass.
B. Imputation, both sides: a paper is "imputing" when its full text states imputation of covariates for the main analysis (not only a sensitivity analysis). Remove ALL imputing papers, reproduced or not.
