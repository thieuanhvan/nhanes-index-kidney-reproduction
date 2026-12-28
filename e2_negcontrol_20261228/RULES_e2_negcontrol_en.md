# Registered negative control for E2 (protocol sections 6 and 7): rules written before the run, 28 December 2026

English translation of `RULES_e2_negcontrol_vi.md`, the file written before the run. The translation was made after the run.

The protocol: the distribution of the width ratio across interpretation combinations plus rounding error; the 0.80 threshold is kept when fewer than 5% of values fall below 0.80, otherwise it is lowered to the 5th percentile and recorded as a deviation. The protocol gives no further detail, so the following was fixed:

1. Papers: the 16 papers used for E2 (reproduced in M1, published CI with non-zero width).
2. Readings: the combinations of `tools/m1_anycomb_i139.py` that do NOT change the target estimate (types target, cont, quant, reported excluded) and do NOT change the weight (a paper with a correct design uses the correct weight). Every run uses the correct weight and design, as in regime (i).
3. Ratio R = W_c / [W_1 x sqrt(N_1/N_c)]; W_1 is the first combination, W_c is reading c with uniform noise of half a unit of the last published digit added to both limits (1,000 draws, seed 20261228). The first combination is included (rounding noise only).
4. Each paper has weight 1, shared equally among its readings. Sensitivity: every combination weighted equally.
5. The result is reported whatever its direction. If the threshold is lowered, E2 is recomputed with it; E2 stays inconclusive for the other reasons already stated.
