# M1 second-builder brief (I139, post hoc, 10/12/2026): independent re-implementation of non-reproduced papers

Purpose: an independent second implementation of the reconstruction for papers whose first builder did not reproduce, to separate errors in our own builders from problems in the papers. You must work BLIND to the first implementation.

Folder: <workdir>/. Python always `python -I`. No web access, no downloads.

FORBIDDEN to open or search (any tool, including grep/find over these paths): tools/m1_specs/ (except the worked example tools/m1_specs/f1ad3fb0ff.py), extraction/m1_results*, extraction/m1_fail_causes*, extraction/m1_anycomb*, extraction/m2_*, extraction/m3*, extraction/m4*, extraction/m234*, extraction/*log*, extraction/sens_*, extraction/r3_*, extraction/r5_*, extraction/e2_*, review/, reviews/, any *.md notes in the folder root, and anything in the author's private folders outside <workdir>. Do not run tools/m1_run_i139.py or tools/m1_run_b2_i139.py.

Allowed inputs: extraction/m1_builder_brief.md (the original brief: follow ALL its rules 1 to 10, with the two changes below), extraction/spec_table_i139.json (your papers' rows only), fulltext_txt/<rec_id>.txt and fulltext/ sources for your papers, tools/m1_lib_i139.py, tools/nhanes_core.py, tools/nhanes_extra_i139.py, tools/nhanes_indices.py, tools/recon_i139.py, tools/diet_indices_i139.py, extraction/diet_recon_notes_i139.md, tools/m1_specs/f1ad3fb0ff.py (worked example), data-external codebooks.

Changes to the original brief:
A. Write your builder to tools/m1_specs_b2/<rec_id>.py (not tools/m1_specs/).
B. The only command you may run is `python -I tools/m1_check_b2_i139.py <rec_id>` (builds without fitting).

Write readings in `readings` BEFORE the first execution. Do not fit models or compute ORs or prevalences yourself.

Report back per paper: builder written yes/no or not_testable with reason; readings decided beyond the spec; post-run technical fixes; analysed n from m1_check_b2 (n only).
