# Journal requirements (cell resources)

- 7 display items allowed (We will have 1 table and 6 main figures)
- Word Count: The main text should be under 7,000 words. This count includes the figure legends but excludes the STAR Methods, supplemental legends, and references.
- Supplemental Items: You may include additional display items as supplemental information at the editor's discretion. For Cell Research Articles, this is often up to 7 supplemental figures.
- Mandatory Items: You must also include a Graphical Abstract (exactly 1,200 x 1,200 pixels) and 3–4 Highlights (each 85 characters or fewer). [1, 2, 3, 4]
http://8.138.15.71/


# To do (updated 2026-12-01)

## Open: Steve

### I. Age and sex analyses

- Age and sex analyses (Tables S14 and S15, Figure S6). Steve takes point
  (decided 2026-11-05). Done (2026-11-23):
  - Sex (Table S14, Figure S6A): Firth logistic regression of presence on
    sex in each cancer type, adjusted for age, cohort and MSI-H
    (`firth_sex()` in `build_fig_s6/build_fig_s6_stats.R`). Fisher's exact
    tests are kept as extra columns.
  - Age (Table S15): the exposure GLM with cancer type intercepts, and the
    age x cancer type interaction test, with per-type age effects
    (`age.glm.by.cancer.type.txt`, third sheet of Table S15).
  - CNS, lymphoid and bone/soft tissue: analyzed by subtype
    (`Cancer_Subtype`, `--subtypes 45`), not as mixed groups.
  - Methods subsection "Associations with sex and age" in `ms.qmd`, sex
    and age results, Figure S6 legends, and the medulloblastoma caveat.
  Still open:
  - Steve reviews the yellow text of "Demographic Associations with Sex
    and Age" and of the methods subsection.
  - ID_N and InsDel_N_beta: decided (2026-11-30) to leave them out of the
    text. With the current Table S15 (5% presence rule, reviewed cancer
    types), their presence no longer falls with age (odds ratio per decade
    1.01 and 1.02, FDR 0.79 and 0.74). Exposure rises modestly (1.07 and
    1.06 fold per decade, FDR 6e-4 and 1e-3). The numbers in
    `age-and-sex-model.md` (1% presence threshold) are superseded.
  - Done (2026-12-01): ID_N exposure in endometrial carcinoma rose
    3.81-fold per decade because of two MSI-H tumors (ages 69 and 80,
    about 200,000 ID_N indels each). In the 89-type assignment they have
    InsDel_N_alpha, not InsDel_N_beta, which is why InsDel_N_beta gave
    1.05. MSI-H tumors are now left out of the age models (1.04 for ID_N).
    Methods and results in `ms.qmd` updated (yellow, blue note). C_ID1 no
    longer decreases with age in glioblastoma or colorectal cancer.
    Table S15 and Figure S6B rebuilt, with MSI-H tumors also left out of
    the Spearman correlations (lost one uncited dot, C_ID2 in stomach).
  - Done (2026-12-01): legends of Tables S14 and S15 (see the freeze panes
    item under Other).

### II. Clean up the topography code and documentation

- Correct the topography part of the data flow graph in `data_flow/`, or
  remove it (added 2026-11-19). Done (2026-11-23): the TSVs have the
  streamed route, and the cancer types are in their own TSVs. The viewer
  was dropped, because no layout made the graph readable.
- Get the original simulated VCFs from Mo and rerun the topography
  analysis (added 2026-12-01). Ask Mo for the SigProfilerSimulator output
  VCFs (all 6,975 tumors, default seed), then annotate them and rerun the
  topography analysis in the code repo, from the simulated VCFs through
  the streamed route, r.05, r.06 and r.09, and the figure and table
  scripts (Figures 5, S3 and S4, Tables S12 to S14). This replaces the
  ICAMS annotation step that Mo asked Mini for. Steve emailed Mo asking
  for the simulated VCFs (2026-12-01). Mo's VCFs were simulated from an
  older catalog and cannot be used (see "Open: Mo (and Mini)").
  Regenerating locally (started 2026-12-02), in
  `~/indel_simulations_2026_12/`: SigProfilerSimulator 1.2.2 (pixi
  environment), GRCh37, ID83, 10 runs per tumor, from the current
  `liu_et_al_83_spectra.tsv`. Each class is oversampled by 1.3x, or by
  1.5x to 4.5x in the long-repeat classes (`class_factors.tsv`), so that
  after dropping R > 9 each class can be downsampled to the real count.
  Seeds are deterministic (SHA-256 of the tumor ID, with patches in
  `run_sim.py` that make the simulator reproducible). Runs at nice 19 and
  ionice idle. From 2026-12-05 the remaining MSI-H tumors were run on a
  second machine (steve-zenbook), with the same code and seeds (the VCFs
  of tumors run on both machines were identical). Done (2026-12-07): all
  6,975 tumors x 10 runs, no failures, in `vcfs/` on both machines (15 GB).
  Annotated, clipped (R <= 9) and downsampled to the real counts with
  `annotate_simulated_vcf.R` on steve-zenbook. Done (2026-12-08 11:28),
  all 6,975 tumors, no errors, output in
  `steve-zenbook:~/indel_simulations_2026_12/annotated/` (2.9 GB, per
  tumor `<HMF ID>.annotated.txt.gz` and `.summary.tsv`). The script now
  drops 79 artifact indels of SigProfilerSimulator: 73 within 1,000 bases
  of the start of chromosome 17 (some at POS 0, which is not a valid VCF
  position, and chromosome 17 is the only one in hs37d5 that does not
  start with Ns) and 6 at the edge of an N gap, with N in REF or ALT.
  Shortfall after downsampling (simulated indels kept vs 10 x real):
  non-MSI-H 0.25% (62.02 million kept of 62.17 million), MSI-H 0.05%
  (122.55 million of 122.61 million). 677 tumors are short by more than
  1%, mostly small PCAWG tumors (SP79243 4 of 10, SP112985 83 of 320).
  Topography rerun started (2026-12-08 13:58) on steve-zenbook, in
  `~/topography_2026_12/` (`run.sh`, log `run.log`): the streamed counts
  from the concatenated annotated files (187 million rows). Before
  starting, `sim_router.awk` was changed to drop duplicate rows of one
  indel (sample.simu, chr, position, REF, ALT) instead of every indel at
  the same tumor, chr and position, which across the 10 runs dropped 5.9%
  of the left-aligned indels of the largest MSI-H tumor. Done
  (2026-12-08 15:00): streamed counts (24 min), `counts_to_matrices.R`,
  r.05, r.06, r.09 and the Figure 5, S3, S4 and Table S12, S13 scripts,
  all without errors, not yet committed. The real-indel tables are
  unchanged. Table S12 (FDR < 0.05), new vs old: genic/intergenic 283 vs
  275 (25 gained, 17 lost), replication strand 87 vs 79 (10 gained, 2
  lost), transcription strand 59 vs 50 (17 gained, 8 lost), 2 direction
  flips among those significant in both (Colorectal C_ID2 genic/intergenic,
  OR 1.016 to 0.995, and Breast C_ID7 transcription strand, 0.979 to
  1.032; both ORs within about 3% of 1, so neither is a meaningful effect).
  All 52 newly significant results have ORs further from 1 than before, so
  the gains come from a changed null, not from more power.
  Decomposition (2026-12-08, on steve-zenbook,
  `~/topography_2026_12/variants/`, `run_variants.sh` and `downstream.sh`,
  Table S12 of each in `s12_noG.xlsx` and `s12_oldkey.xlsx`): the new
  simulations with (1) the 1-bp G deletions in G runs removed again (noG,
  6.0 million rows) and (2) the old dedup key (oldkey, drops 5.4 million
  more simulated indels). Of the changes in significance between old and
  new, noG reverts 4 of 42 genic/intergenic, 0 of 12 replication strand
  and 8 of 25 transcription strand. oldkey reverts 0, 0 and 1, and leaves
  the ORs unchanged (median change 0). noG moves Breast C_ID7
  transcription strand from 1.032 to 1.003, about half way back. Neither
  explains Colorectal C_ID2 (0.995 in all new versions). The rest is left
  to the clipping of R > 9 in the simulated indels and the older catalog
  of the old simulations (with undersampled MSI-H tumors). A test of the
  clipping (annotating the new simulations without it, about a day) was
  skipped (2026-12-09): it would only explain the difference from the old
  results, and the clipped analysis is the correct one. Consider a minimum effect size (for example
  |log2 OR| > 0.1) for calling asymmetries, since in large groups ORs
  within a few percent of 1 reach significance. The zenbook copy of the
  code repo (`~/github/Liu2026_code_and_data`, no `.git`) is scratch, and
  its topography tables are those of oldkey. Still to do: review the figures,
  copy them to the paper, and update the numbers and text in `ms.qmd`.
  Still to do: commit `annotate_simulated_vcf.R`, and move `run_sim.py`,
  `write_catalogs.R` and the driver scripts to the code
  repo.
  Why the rerun is needed (traced 2026-12-01): about 4.6 million simulated
  G deletions are missing from the simulated topography data.
  SigProfilerSimulator writes 1-bp deletions in repeats at the right end
  of the run (right-justified). `indel_classifier89()` in
  indelsig.tools.lib classifies only left-justified indels correctly, so
  when the simulated indels were classified without left-aligning them
  first, G deletions in G runs got no class and silently dropped out of
  its output. For the rerun, left-align the simulated indels before
  classifying them, using mSigSpectra
  (`R/justify_indels_in_id_vcf_with_contexts.R`), not ICAMS, which is
  being retired.
- Review the STAR Methods for the topography analysis. Partly done
  (2026-11-24): the methods match the code, and the strand methods and
  blue notes were updated. Still to do, after the topography rerun (see
  the item above): check the topography results text and the remaining
  blue history notes.
- Strand of microhomology deletions (added 2026-11-27). Mini's
  `single.indel.aggregate.strand.added.matrix.txt` made every real
  microhomology deletion Q (left out of the transcription-strand and
  replication-strand tests), but the simulated file gave most of those
  with only C/T or only G/A deleted a strand. Since 2026-11-24 the code
  repo uses one rule for both, with microhomology deletions included
  (9a2ddb2). No class in Figure 5 changed. Done (2026-11-30): Steve
  emailed Mini, and she is fine with including them.
- Per-indel signature probabilities (added 2026-11-06). The ID83 topography
  analysis starts from Mo's `all.indel.ID83.partial.credit.1026.txt.gz`,
  but no script in the code repo makes it, and the methods only say that
  signature probabilities were assigned "to each individual indel
  mutation" (`ms.qmd`, "Detecting strand asymmetries across cancer
  types"). Ask Mo for (1) the script that made the 1026 file and its
  inputs (annotated VCFs, which exposures, which signature profiles),
  (2) one or two methods sentences on how a probability is computed (for
  example, exposure(t, s) × profile(s, c) divided by the sum over all
  signatures, for an indel of class c in tumor t), and (3) whether the
  83-type probabilities are the 89-type ones summed over the 89-to-83
  mapping. Add the script to the code repo, and the sentences to the
  methods. In the same email, ask Mo about the other topography inputs
  that are not in the code repo. He gave the SigProfilerSimulator command
  on 2026-10-07 (see Done, topography item 2), but not (4) the input
  folder he passed to it (which VCFs), (5) the seed (SigProfilerSimulator
  uses its default seed file unless one is given), (6) the script that
  turned its output into `all_simulated_with_annotation.txt`, annotated
  with ICAMS, or (7) the script that made the strand reference for the
  real indels, `single.indel.aggregate.strand.added.matrix.txt`.
  The 3 TCGA whole exomes (`WES::TCGA-...`), which have spectra and are
  in Table S16 since 2026-11-06 but have no assignments, are no longer a
  question for Mo. Steve (2026-11-07): they were not used in signature
  extraction, the vignette will show which signature
  `WES::TCGA-EW-A2FV-01A-11D-A17D-09` has, and the source of their data
  is cited in Alexandrov et al. 2020
  (`alexandrovRepertoireMutationalSignatures2020`). Done (2026-11-07): a
  sentence in "Data sources" of `ms.qmd`, citing the TCGA MC3 calls
  (Ellrott et al. 2018, https://doi.org/10.1016/j.cels.2018.03.002), which
  the Reporting Summary of Alexandrov et al. 2020 names as its exome
  source.
  Draft email with questions 1 to 7:
  `message_to_mo_topography_methods_2026-11-06.md` (deleted 2026-11-07,
  in the git history). Sent 2026-11-07,
  edited by Steve and renumbered: 1 to 3 as in the draft, 4.1 (input
  VCFs of the simulation), 4.2 (seed, default or not), 4.3 (simulated
  VCFs annotated with ICAMS or mSigSpectra?), 4.4 (the script that made
  `all_simulated_with_annotation.txt`), and 5 (the script that made the
  strand reference, and whether Mo or Mini made it). Mo answered on
  2026-11-08 ("Re: organizing topography code"):
  1. Script: `partial.credit.ID83.R` (attached). Inputs:
     `all.indel.with.annotation.txt.gz` (Google Drive link) and the
     signatures and exposures in `unified_indels_data`. As sent it does not
     run (`temp` is defined only in a commented-out line) and does not write
     the 1026 file. To do: add it to the code repo with those fixed. Done
     (2026-11-23): `ID83_topography_analysis_code/partial.credit.ID83.R`,
     fixed, and adding `trans.strand` (gene strand from ICAMS
     `trans.ranges.GRCh37`). It reproduces the 1026 file: same rows and
     order, text columns identical, numbers within 0.4% (rounding in
     `liu_et_al_83_signatures.tsv`), 2 of 591 million calls differ. Done
     (2026-11-08): `all.indel.with.annotation.txt.gz` downloaded to
     `~/MEGA/important_mut_sig_data/more-indel-paper-info/` (223 MB,
     18,477,937 indels, gzip header date 2026-10-16). Its per-tumor indel
     counts equal the column sums of `liu_et_al_83_spectra.tsv` for all
     6,975 tumors (T0604 and T2166 matched through `hartwig_hmf_ids.tsv`).
     It uses Hartwig internal IDs. It is also the indel input of Mini's
     `run_MSIseq_overlap_6975.R`. No record says how it was made.
  2. Mo computed partial exposures, exposure(t, s) × profile(s, c), not
     normalized across signatures, and Mini's `normalize.sh` normalized
     them. Done (2026-11-23): methods sentence with the formula (yellow) in
     "Detecting strand asymmetries across cancer types".
  3. From the 83-type class, exposures and profiles (not summed from 89).
  4.1 All 6,975 VCFs. 4.2 Default seed. 4.3 ICAMS. The columns of
     `all_simulated_with_annotation.txt` confirm it: `matGenClass` and
     `type_4` come from the SigProfiler matrix generator, and `ID.class`
     and `trans.*` from ICAMS. But the attached
     `simulated_vcf_ICAMS_code.R` is not that step. It reads
     `all.simulated.vcfs/*.annotated.txt.gz`, which are already annotated,
     reruns ICAMS only to get the `bothstrand` flag (the job of
     `append_bothstrand.R`), and writes nothing. 4.4 Not answered. To do:
     ask Mo for the script that annotated the simulated VCFs with ICAMS
     into `*.annotated.txt.gz`, and for the step that concatenated them
     into `all_simulated_with_annotation.txt`. On 2026-11-30 Steve emailed
     Mo asking for both, including how the `sample.simu` column was added.
     Answered (2026-12-01): Mini made the file. Done: her concatenation
     script is `ID83_topography_analysis_code/01_cat_all_simulated_files.sh`
     (it adds `sample.simu`, the file name: tumor and simulation run). Mo
     sent an example simulated VCF (SigProfilerSimulator adds the columns
     `Simulations`, `Genome`, `matGenClass` and `Strand`). Its `Strand`
     already disagrees with the inserted-base rule for 37 of its 357
     insertions, so that disagreement comes from SigProfilerSimulator.
     No longer needed (2026-12-01): Mo had asked Mini for the ICAMS
     annotation step, but the topography analysis will be rerun from the
     original simulated VCFs (see "Get the original simulated VCFs from Mo
     and rerun the topography analysis" below), so the old annotated files
     are not needed. If the concatenation script is still in the code repo
     at release, remove the Hartwig internal ID on its line 30.
  5. Mini made it. Mini sent `add_strand_bias.R` on 2026-11-07. No longer
     needed (2026-11-24): the code repo computes the strand of real and
     simulated indels itself (`streaming/real_bed.awk` and
     `streaming/sim_router.awk`), so the strand reference is no longer
     read in the streamed route.
  Both new scripts and their inputs are in `data_flow/` as `ext:` nodes
  (2026-11-08).

- Topography inputs keyed by HMF IDs, and a record of them (added
  2026-11-06). The ID83 topography inputs name Hartwig tumors by Hartwig
  internal IDs (`CPCT...`, `DRUP...`, `WIDE...`), which cannot be
  published, and the two `r.03` scripts get cancer types from
  `all.meta.0528.rds` (Mo's sample table of about 2026-05-28, with
  Hartwig internal IDs and outdated MSI calls and indel counts). Found
  2026-11-06: all 6,975 samples of the 1026 partial-credit file map to
  Table S16 through `hartwig_hmf_ids.tsv`, and the cancer types of
  `all.meta.0528.rds` agree with Table S16 for all 6,975 tumors.
  1. Ask Mini for copies of the topography inputs that are only on her
     side, to keep in `~/MEGA/important_mut_sig_data/` as a record:
     `all_simulated_with_annotation.txt` (and its `.with_bothstrand`
     version), `single.indel.aggregate.strand.added.matrix.txt`, and
     `all.meta.0528.rds` (draft: `message_to_mini_topography_inputs_2026-11-06.md`, deleted
     2026-11-07, in the git history).
     Sent 2026-11-06: Steve asked Mini for `all_simulated_with_annotation.txt`
     and `all_simulated_with_annotation.with_bothstrand.txt` with the
     summary and log files that `append_bothstrand.R` wrote next to it,
     `single.indel.aggregate.strand.added.matrix.txt`, and
     `all.meta.0528.rds`, as password-protected .zip files. Done
     (2026-11-08): Mini sent `simulation_and_reference_data.zip` (Google
     Drive, 2026-11-07, 7.4 GB), extracted to
     `~/MEGA/important_mut_sig_data/simulation_and_reference_data/` (7
     files, 56 GB, sizes match the zip). The SHA-256 of both simulated
     files match `source_sha256` and `output_sha256` in the summary JSON,
     so the local copies are exactly the server files that
     `append_bothstrand.R` read and wrote. The summary JSON reports 215,858,283
     simulated indels, 3,059,565 with `bothstrand` TRUE. The strand
     reference dates from 2025-06-07 and carries per-indel probabilities
     of older signature names (C_ID*, H_ID*). All these files use Hartwig
     internal IDs. `simulation_and_reference_data-for-indel-paper-2026-11/`
     next to it was an earlier, partial extraction (3 files, identical to
     copies in the full folder). Deleted 2026-11-19.
  2. Write a script that rewrites the `Sample` column of an input from
     Hartwig internal IDs to HMF IDs (T0604 and T2166 keep their
     pseudonyms) and writes a new copy. Run it on the two partial-credit
     files and on Mini's files once they arrive. Done (2026-11-08): the
     code repo's `not_for_release/rewrite_to_hmf_ids.R` (awk, streaming;
     keeps prefixes such as `Uterus::` and suffixes such as `_12`; stops
     on an unmapped ID). Copies are written to
     `~/MEGA/important_mut_sig_data/topography_inputs_hmf_ids/`: the two
     partial-credit files, `all.indel.with.annotation.txt.gz`,
     `single.indel.aggregate.strand.added.matrix.txt`, and
     `all_simulated_with_annotation.with_bothstrand.txt` (columns
     `sample.simu` and `Sample`). Not rewritten:
     `all_simulated_with_annotation.txt`, which only `append_bothstrand.R`
     reads, and `all.meta.0528.rds`, which is no longer read. Checked:
     row counts equal the inputs, no ID was unmapped, no Hartwig internal
     ID is left anywhere in the five copies, and all 6,975 sample IDs of
     the ID83 partial-credit copy are in Table S16.
  3. Done (2026-11-08): both `r.03` scripts read cancer type from Table
     S16 ("Major Cancer Type") instead of `all.meta.0528.rds`, which agree
     for all 6,975 tumors. The README's "Data needed to run" and
     `data_flow/` were updated.
  4. With all inputs local, rerun `normalize.sh` to r.04 on the HMF-ID
     inputs and check that the r.04 matrices match those of the rerun of
     2026-10-30. Done (2026-11-19): `normalize.sh` (now parallel) and the
     streamed replacement for r.01 to r.04 (`streaming/` in
     `ID83_topography_analysis_code/`) reproduce all 8 50cutoff r.04 tables
     of 2026-10-30 exactly, every cell. Documented in that folder's
     README (2026-11-23), where the streamed route is now the one to run.

### III. 476 to 83 correspondence: claims to correct and decisions to document

From a check run on 2026-12-26 from the grant repo. Evidence and the scripts are
in `~/github/indelgrant2027/notes/derisk-findings-item13.md`.

**Scope (Steve, 2026-12-26): the paper is too far along to re-think the
correspondence design.** Mo made deliberate decisions about suppressing T indels
in long poly-T tracts in order to make the 476-to-83 correspondences work, and
those decisions stand. Everything here is documentation and correcting specific
statements, not redoing the mapping.

**The finding.** `collapse_476_to_83` and the plain mapping through
`ID476_ID89_mapping.txt` do not agree. Across the 44 signatures, normalized to
proportion of signature: only 1 of 44 agrees to 1e-8; 19 of 44 differ by more than
1 percentage point in at least one 83 class; `InsDel_J` differs by 22.5 pp with
cosine 0.49 between routes, and `InsDel12` by 15.8 pp with cosine 0.38. Both
cosines are far below our own 0.85 matching threshold. The cause is that the
`indel83.class` column of the mapping file is lossy: against Supplementary Table
S1, 43 of the 471 fine classes span 2 to 8 different 83 classes, carrying 7.51%
of all indels, and five 83 classes cannot be produced by the plain mapping at all
(`DEL:repeats:2:5+`, `DEL:repeats:3:5+`, `DEL:repeats:4:4`, `INS:repeats:5+:2`,
`INS:repeats:5+:5+`).

1. DONE 2026-12-26: corrected the parenthesis in the per-signature review item
   under "Other" below, which said the two routes give the same numbers.
2. State in the Methods which route produced the collapsed numbers, since the two
   are not interchangeable. The paper's route is `vignette/collapse_476_to_83.R`,
   bipartite matching against `unique_pairs.tsv`. The plain mapping is not used.
3. Document Mo's poly-T suppression decision in the Methods. Zeroing the long
   poly-T channels is what makes several correspondences work, for example
   `InsDel_K` against `ID_K`, where it raises the cosine from 0.50 to 0.87 (item
   10 of the per-signature review under "Other" below). A reader cannot reproduce
   the
   correspondences without it. Record which channels are zeroed, for which
   comparisons, and why.
4. Before anything else here: are `InsDel_J` and `InsDel12` covered by the poly-T
   decision? Their worst-difference class is `DEL:repeats:2:5+`, deletions of a
   2 bp repeat unit, not poly-T, so the suppression may not explain them and they
   may be a separate issue.
5. Recheck the quoted percentages in the per-signature notes for the 19
   signatures differing by more than 1 pp, `InsDel_J` and `InsDel12` first. The
   notes were reviewed one by one on 2026-12-01 on the understanding corrected
   in item 1. Only the numbers need checking, not the conclusions.
6. Check `ms.qmd` around line 422, where `InsDel_J` is described ("InsDel_J
   consists almost entirely of ..."), for any statement resting on collapsed
   numbers.
7. Caveat on the check itself: it applied no poly-T suppression to either route.
   If the notes quote suppressed numbers, the sizes above will shift, though the
   conclusion that the two routes are not equivalent does not depend on that.
   Confirm which numbers the notes quote before item 5.

**Code hygiene in `Liu2026_code_and_data`:**

8. Delete `do_not_use_t476_to_83()` from `vignette/collapse_476_to_89.R`. Nothing
   calls it, and its name is the only thing stopping someone using it. It
   hard-codes the five unreachable 83 classes as zero rows.
9. Keep `t476_to_89()`. It is live, called from `vignette/vignette.qmd:328` and
   from `review_per_sig_txt/1_collapse_signatures.R`, and only the two fine
   classes that span two 89 classes affect it, 0.13% of indels. Add a comment
   that its `match()` silently assigns each of those wholly to one 89 class.
10. Annotate `unified_indels_data/README.md`: the `indel83.class` column of
    `ID476_ID89_mapping.txt` is lossy and must not be used for collapsing 476 to
    83. Supplementary Table S1 holds the real mapping, in semicolon-separated
    lists that have to be split before counting.

### Other

- Update the one-page vignette HTML on Zenodo
  (`vignette/repertoire_of_indel_mutational_signatures.html` in the code
  repo), because it shows the per-signature notes, which were rewritten on
  2026-12-01 (findings 1 to 14). The vignette was re-rendered on 2026-12-01.
  Steve does this himself.

- Freeze panes in all the supplementary tables, so that the column
  headers, and the row headers where needed, stay visible (added
  2026-11-19). Do it in the build scripts in the code repo (for example
  `openxlsx::freezePane()`), so the frozen panes survive rebuilds.
  Done (2026-12-01): every .xlsx table has frozen headers (S1, S9 and S10
  already did), and every one has a legend, in a Legend sheet with column
  descriptions (S2 to S8, S12 to S16) or in its first row (S1, S10). The
  helpers are in `sup_table_helpers.R` in the code repo. `ms.qmd` has a
  new section "Supplementary table legends" (yellow) that reads each
  legend from the table file. Still to do: Steve reviews the legends.
  S3, S5 and S7 lack C_ID15, C_ID16, InsDel15 and InsDel16, and the reason
  is not recorded. The "Example n" column of Table S1 (number of the
  example within its 476-type and 89-type pair) is not described.
- (Items 1 to 14 done 2026-12-01. Next: re-render the vignette pages and send them to Xueming.)
  Review, one by one, the findings on the per-signature notes in the data
  repo (`unified_indels_data/per_sig_txt/*.md`, shown on the vignette
  pages), checked on 2026-11-06 against the current signatures. Percentages
  are proportions of the signature. "Collapsed" means the 476-type signature
  converted to 83 types by `collapse_476_to_83`. (CORRECTED 2026-12-26: this
  used to say the plain mapping through `ID476_ID89_mapping.txt` gives the
  same numbers. It does not. See section III below.) Scripts:
  `review_per_sig_txt/` (see its README). Clear errors:
  1. `C_ID1.md`: InsDel1d does not exist (only 1a to 1c). It says InsDel1b
     has "~8% T insertions in long poly-T, a feature C_ID1 lacks", but C_ID1
     is 56% INS:T:1:5+. InsDel1b differs by T deletions: DEL:T:1:5+ 13% vs
     9%, and 89-type Del(T):R(5,7) 10% vs 1.5% in InsDel1a. DONE
     2026-11-07: rewritten in the data repo.
  2. `C_ID2.md`: both "absent from C_ID2" are wrong. C_ID2 has 12%
     INS:T:1:5+ (collapsed InsDel2b 15.5%) and DEL:T:1:3 and 1:4 at 1.5% and
     3.3% (InsDel2b 4.1% and 11.8%). DONE 2026-11-07: rewritten in the
     data repo.
  3. `C_ID5.md`: InsDel5b has fewer long poly-T T deletions than InsDel5a
     (89-type R(5,7) plus R(8,): 5.1% vs 7.3%). Its extra is T insertions
     (14.7% vs 2.2% in 89-type, INS:T:1:5+ collapsed 13.8% vs 1.2%). The note
     leaves out InsDel5c, which also maps to C_ID5. DONE 2026-11-07:
     rewritten in the data repo, and "WARNING:" dropped. Drop it from
     C_ID3, ID_C, ID_D, ID_K, and ID_M too (the callout box sets the note
     apart, and the code ignores it).
  4. `C_ID19.md`: InsDel19a has 7.3% long poly-T T insertions, not 15%, and
     C_ID19 has 3.2%, so they are not absent. The other "absent" features are
     only less common (single-C deletions 6.3% in C_ID19 vs 13.2%). InsDel19b's
     "small proportion of T deletions" is 1.4% vs 1.0%, essentially none.
     DONE 2026-12-01: rewritten in the data repo with cosine similarities
     (InsDel19b 0.998, InsDel19a 0.726). "Collapses to" is now "can be
     mapped to" in all per-signature notes and in ms.qmd, as Steve asked.
  5. `InsDel1a.md` and `InsDel_D.md`: the cosine similarities are now 0.852
     (89-type) and 0.918 (476-type), not 0.91 and 0.95. The two files give
     different reasons. InsDel_D.md's reasons hold up (117 of 325 tumors with
     InsDel_D are MSI-H vs 47 of 3,795 for InsDel1a; insertions of 2 or more
     bases 16% vs 5.7%). InsDel1a.md's microhomology reason does not (0.5% vs
     0.3%).
     DONE 2026-12-01: both rewritten in the data repo with the same text.
     The 16% vs 5.7% above counted single-C insertions. Insertions of 2 or
     more bases are 9.6% vs 3.1% (89-type). Also cites single-T deletions
     from tracts of 8 or more Ts (8.4% vs 1.2%).
  6. `ID_D.md`: "75%" is wrong. INS:T:1:5+ is 62% of collapsed InsDel_D. It
     reaches 78% only with the 15% T deletions added.
     DONE 2026-12-01: rewritten in the data repo. ID_D is InsDel_D without
     its single-T indels (83% of mapped InsDel_D, 10% of ID_D; cosine 0.16,
     0.99 with single-T indels set to zero). The 67 tumors with >= 80% of
     indels assigned to InsDel_D have a median 66% single-T indels and
     resemble mapped InsDel_D (median cosine 0.98), not ID_D (0.12). Likely
     the 83-type extraction gave these single-T indels to C_ID1. The 83-
     and 89-type assignments are tied (ID_D = InsDel_D in every tumor), so
     they cannot test this. Script: review_per_sig_txt/6_id_d_checks.R.
  7. `InsDel_N_alpha.md` and `InsDel_N_beta.md`: alpha's deletion mode is 7
     T's (13.1%, then 6 T's 12.1%), not 5 (10.3%). Beta's insertion mode is
     8 (9.1%), not "~7" (7.8%).
     DONE 2026-12-01: both rewritten in the data repo. The two differ
     mainly in deletions (alpha spread over 5 to 7 Ts, beta rising to 9 Ts),
     less in insertions. Tract lengths are capped at R <= 9, so the notes say
     "9 Ts", not "9 or more". The same fix ("8 or 9 Ts", "5 to 9 Ts") was
     made in InsDel1a.md, InsDel_D.md, and C_ID19.md.
  8. `InsDel13.md` and `InsDel_C.md`: "insertion of isolated Ts in InsDel13
     but not InsDel_C" is not supported (476-type R0 3.6% vs 3.9%, R1 1.5%
     vs 0.4%. 89-type Ins(T):R(0,4) 7.6% vs 10.6%, more in InsDel_C).
     DONE 2026-12-01: both rewritten in the data repo with the same text.
     The 89-type differences are indels of 2 or more bases (30% vs 17%),
     single-C deletions (10% vs 3%), and single-T deletions from tracts of 5
     to 9 Ts (5% vs 15%). "or more" wording for tracts also fixed in
     C_ID1.md, C_ID2.md, and C_ID5.md (R <= 9 cap).

  Overstated or incomplete:
  9. `InsDel_A_beta.md`: "high correlation" with SBS2 and SBS13 is Spearman
     0.139 and 0.154 (`build_fig4/fig4b_sbs_id_correlations.tsv`). SBS2
     correlates more with C_ID1 (0.191) and InsDel1a (0.174). TCA→TA and
     TCT→TT together are 30% of the signature, which is a stretch for
     "primarily".
     DONE 2026-12-01: rewritten in the data repo (single-C deletions 44%,
     TCA and TCT 30%; correlations called weak but significant, with the
     stronger SBS2 and SBS13 correlates named).
  10. `ID_K.md`: mentions only T insertions. ID_K also dropped long poly-T
      deletions, the larger share (collapsed InsDel_K DEL:T:1:5+ 27.5% vs
      1.6% in ID_K. INS:T:1:4 plus 1:5+ 22.8% vs 5.2%).
      DONE 2026-12-01: rewritten in the data repo. Setting the long poly-T
      channels to zero in mapped InsDel_K raises the cosine with ID_K from
      0.50 to 0.87 (not 0.99 as for ID_D). Only 3 tumors have >= 50% of
      indels assigned to InsDel_K, so the exemplar check is not informative.
  11. `C_ID9.md`: the "large proportion" of long poly-T T deletions is 9.7%.
      Our 476-type extraction collapsed to 89 types has 3.5% long poly-T T
      insertions (Koh InD9b 9.0%). ID9 does not lack indels longer than 1
      base: 6.1% of ID9 vs 21.5% of C_ID9.
      DONE 2026-12-01: rewritten in the data repo. "Over splitting" now names
      DEL:T:1:5+ and COSMIC ID2 (82% DEL:T:1:5+).
  12. `ID_M.md`: ">30%" is correct (39% in 89-type, 34% collapsed), but ID_M
      keeps 12.6%, so they were not fully excluded. "Isolated as C_ID2" not
      checked.
      DONE 2026-12-01: rewritten in the data repo. "Allocated to C_ID2" is
      supported: mapped InsDel_M = 59% ID_M + 41% C_ID2 (NNLS, cosine 0.997).
  13. `InsDel_F.md`: "ID4/C_ID4" treats them as equivalent, but Table 1 has no
      COSMIC match for C_ID4 (cosine to ID4 0.874). The 476-type classes
      cannot tell CTCT from TTTT, and InsDel4's 2-base deletions are mostly at
      two-base repeat units, not T runs, which argues against "TTTT". The
      Reijns et al. 2022 citation needs a URL and DOI and was not checked.
      DONE 2026-12-01: rewritten in the data repo. Checked against the full
      Reijns paper (literature/reijns_2022_top1_tam.pdf): yeast, human cells
      and mouse are right, but Reijns attribute the process to ID4, and the
      deleted dinucleotides are mostly CT or GT (TNT motif). "TTTT for C_ID4"
      dropped. Also filled the XXX cosines in the ms.qmd RNase H2 section
      from new ms_num$insdel_F in ms_numbers.R (0.67, 0.73, 0.68).
  14. `InsDel15.md`: the InsDel15 signature is not exactly that tumor's
      current spectrum (largest per-type difference 1.1%, cosine 0.99998).
      InsDel16 is exact. Minor.
      DONE 2026-12-01: InsDel15 is the sum of the spectra of two TCGA whole
      exomes (WES::TCGA-EW-A2FV... and WES::TCGA-D8-A27V...), converted to
      proportions (exact in 89-type, cosine 0.99994 in 476-type). The finding
      above compared it with only one of them. Note rewritten in the data repo.

  Hold up: C_ID3 (right direction, small differences), ID_C, ID_J (94 of the
  98 MSI-H tumors with ID_J also have C_ID7), ID_N (0.53 × C_ID1 + 0.59 ×
  C_ID2, cosine 0.999, found in both SigProfiler and mSigHdp runs), InsDel11,
  InsDel16, InsDel_A_alpha. After fixing, re-render the vignette pages and
  send them to Xueming.

- Data repo (`indelsig/unified_indels_data`, private, no forks, no
  releases, not on Zenodo, checked 2026-11-05): replace the Hartwig internal
  IDs with HMF IDs, then make a new version of the repo from a
  `git archive` of `HEAD` with no history (see "Do just before
  submission"), because the old history keeps the Hartwig internal IDs.
  - Files with Hartwig internal IDs (2026-11-05): `sample_info.tsv` (4,233),
    `new-mini-msi-calls/mutationNum_overlap_6975.tsv` (4,197),
    `assignments_2026-10-19/assignment.high.similarity.samples.for.figureS1.txt`
    (4,161), `assignments_2026-10-19/mSigAct.reanalyzed.samples.txt` (396),
    the column names of `liu_et_al_{83,89,476}_spectra.tsv` and
    `liu_et_al_{83,89}_assignment.tsv`, `connection_table.tsv` (34),
    `external_data/Degasperi_2022/high_quality_samples.txt` (4,168),
    `external_data/Degasperi_2022/degasperi_to_liu_sample_id.tsv` (3,365),
    `README.md`, and `linking_tumors/README.md`.
  - `external_data/Degasperi_2022/`: Degasperi et al.'s published
    `RefSig_SBS_Exposures_v2.03.tsv` already uses HMF IDs.
    `degasperi_to_liu_sample_id.tsv` (Mo, 2026-07-21) is our crosswalk from
    their HMF IDs to our IDs. It agrees with our mapping for all 3,365
    Hartwig tumors, and it becomes redundant and should not be released.
    `high_quality_samples.txt` is ours and gets converted. Both are read
    only by `build_fig4/fig4_indel_sbs_clustering.R`.
  - Done 2026-11-06: the mapping now covers all 4,233 Hartwig tumors in
    `sample_info.tsv`, and the two tumors without HMF IDs use T0604 and
    T2166.
  - Done 2026-11-06: the data repo uses HMF IDs (data repo commit
    cf38630, made by
    `~/MEGA/important_mut_sig_data/hartwig_hmf_ids/switch_data_repo_to_hmf_ids.R`).
    Only the IDs changed, and `connection_table.tsv` rebuilt by
    `vignette/make_connection_table.R` is identical. The code repo
    (commit 7ebce6d) has `hmf_ids.R` with `to_hmf_ids()` and
    `from_hmf_ids()` for scripts that read files named by Hartwig internal
    IDs (`build_sup_table_s9/summarize_mmr_variants.R`,
    `build_fig6/make_fig6_logo_counts.R`). Tables S9, S10, S11, and S16,
    `msiseq/msi_h_calls.tsv`, and the Figure S1 sample list were rebuilt
    (only the IDs changed, some rows reordered), copied to `sup_tables/`,
    and `ms.qmd` was re-rendered. The topography scripts run on the server
    with inputs named by Hartwig internal IDs and need no change unless
    they are joined with data repo tables. Superseded files with Hartwig
    internal IDs were deleted from all three repos (they remain in the git
    history). The history-free version of the data repo is under "Do just
    before submission".
  - Decide whether we need
    `new-mini-msi-calls/msiseq_classify_msi_h_rule_non_msi_h_ID89.pdf` and
    `..._SBS96.pdf` (Mo's spectra of the 70 tumors that `MSIseq.classify()`
    calls MSI-H but the rule does not). They are the only files at the data
    repo's HEAD with Hartwig internal IDs (in 62 page titles). If we need
    them, ask Mo to regenerate them with HMF IDs (the SBS96 spectra are not
    in our repos). If not, delete them.

- `sample_info.tsv` in the data repo has HMF004200A (Hartwig, Bladder),
  which has no spectrum in `liu_et_al_83_spectra.tsv` or
  `liu_et_al_89_spectra.tsv` (found 2026-10-26). Decide whether to drop it
  from `sample_info.tsv` or find out why it has no spectrum. Found 2026-10-31: its
  Hartwig VCFs are in `~/MEGA/important_mut_sig_data/fmh-unfiltered_vcfs/`
  (199 PASS indels in its annotated indel VCF), like those of the tumors
  with neighboring Hartwig internal IDs, which are all in the
  spectra. In the data repo it is only in `sample_info.tsv` (since the first
  commit), and it is not in the partial-credit files. In the code repo it
  was in Mo's earlier `build_fig_s1/all.meta.txt` (as
  `Other::HMF004200A`). It is also missing from the 476-type spectra and
  from `all.indel.with.annotation.txt.gz`, but is in Degasperi et al.'s SBS
  exposures (checked 2026-11-30). No earlier email to Mo about it was
  found. On 2026-11-30 Steve emailed Mo asking whether it was left out on
  purpose, and suggested dropping it from `sample_info.tsv`. Answered
  (2026-12-01): it was dropped by a bug in the old processing code, which
  dropped tumors with no tandem base substitutions (TBS). Done
  (2026-12-01): dropped from `unified_indels_data/sample_info.tsv` and
  noted in the data repo README. `build_cancer_types.R` reproduces the
  file, and Table S16 is unchanged. The tumor counts in `ms.qmd` are
  not affected, since they come from the tumors with spectra and
  assignments.
- Review Mini's methods.
- MSI status stated consistently (from `QUESTIONS_FOR_MO.md`, 2026-10-15).
  Following the decision to use only MSIseq: done (2026-10-30), `MSI_status`
  dropped from Table S16 (as was done for Table S9). The exploratory scripts
  `explore-attributions/reproduce_fig5_panelC_{original,Mo}.R` read
  `MSI_status` from Table S16 and no longer run. Still to do: cut the methods section "MSI/MSS status and
  high/low TMB status" in `ms.qmd`, which still describes the PCAWG and
  Hartwig cohort MSI calls (it is already marked "NEEDS DRASTIC CUTTING").
- Check the Figure S1 legend, then review all supplementary figure legends.
- Confirm that C_ID10 and ID_B, now enriched in genic regions after the
  topography rerun, are of unknown etiology (blue note in `ms.qmd`).
  Obsolete (2026-11-30): with the reviewed cancer types and the computed
  strand, neither is Genic in Figure 5C. The genic signatures are C_ID8,
  ID_E, ID_F and ID_L.
- Add the STAR Methods "Resource availability" section (lead contact,
  materials availability, data and code availability), listing the code
  repo, the data repo, and the browser DOI.

- Problems found while building `data_flow/` (2026-10-23):
  - Fixed (2026-10-24): the example SigProfiler scripts in
    `Extraction_and_assignment_code/` could not run. Named
    `SigProfilerExtractor.py` and `SigProfilerAssignment.py`, they imported
    themselves instead of the packages. Renamed `run_SigProfilerExtractor.py`
    and `run_SigProfilerAssignment.py`. In the extractor, only the import was
    inside the cancer-type loop, so only `All` would have run. Fixed and
    checked with stub packages, then with the real packages (2026-10-24).
    On 2026-10-25 Mo confirmed v1.2.1 and 20 to 40 signatures for all
    genomes, all PCAWG, and all Hartwig genomes (2 to 20 per cancer type and
    high-TMB), and the methods were corrected (they said v1.1.24 and 10 to
    40). The extractor example now uses only the 198 bladder tumors (the
    6,975-tumor `All` catalog was removed), has a `--quick` option, and
    `Extraction_and_assignment_code/pixi.toml` pins Mo's versions. Mo's
    numpy 1.26.4 and pandas 2.0.3 cannot be installed with these
    SigProfiler versions, which require numpy 2, so they are not pinned.
    Email to Mo about this sent 2026-10-25. Decided 2026-10-26: numpy 2.2.6
    and pandas 2.3.3 reproduce Mo's SPA exposures exactly, so the methods
    give them for assignment. For extraction they are unknown (numpy 2 or
    later), and the methods give no numpy or pandas versions for it. Still open (blue notes in the
    methods): the extraction script and code repo READMEs define high-TMB
    as at least 5,000 indels, but the methods say more than 4,000. Resolved
    2026-10-26: Mo confirmed 4,000, and the code repo comments were
    corrected. Fixed
    (2026-10-25): the example assignment scripts and READMEs gave the old
    mSigAct criteria (at least 5,000 indels, or poly-T at least 90%, with SPA
    skipping those genomes). They now give the adopted ones (SPA on all
    genomes, then mSigAct for more than 4,000 indels, or poly-T more than 50%
    and cosine less than 0.9).
    Fixed (2026-10-25): `Example_data/assignment.example.data/` held copies
    of the full 172-type catalog (all 6,975 tumors) and signatures. The
    catalog copy had no row names, so SigProfilerAssignment silently dropped
    HMF002684A. Removed. The new
    `Extraction_and_assignment_code/make_172_type_inputs.R` builds both from
    the data repo, and both assignment scripts read its output. Rerun:
    6,243 of the 6,244 tumors not refit with mSigAct match Mo's
    assignments (`liu_et_al_89_assignment.tsv`) exactly. HMF002684A (144 indels,
    cosine 0.47) is InsDel5a in the rerun and InsDel19a in Mo's assignments.
    On Mo's advice the rerun's values were adopted on 2026-10-26. The
    selection rule reproduces the 731 tumors exactly. Fixed (2026-10-30):
    `mSigAct.R` was replaced by `run_mSigAct_refit.R`, which selects,
    refits, and merges.
  - Fixed (2026-10-24): the data repo had a copy of
    `make_connection_table.R` that sourced a `code/` folder that no longer
    exists. Deleted. The data repo README now points to the code repo's
    `vignette/make_connection_table.R`, which reproduces
    `connection_table.tsv` exactly.
  - Fixed (2026-10-24): `msiseq/run-MSIseq.R` was Mini's earlier
    220-tumor script, which cannot run (undefined objects, a `source()` path
    from `/`, inputs not in the repo) and which nothing reads. Moved to
    `msiseq/likely_dead_msiseq_code/prev-run-MSIseq.R` with a header, and
    `msiseq/README.md` added. Fixed (2026-10-30): the script behind the
    adopted calls is `msiseq/call_msi_h.R`.
  - Fixed (2026-10-24): three topography scripts stopped with errors or
    pointed at the wrong data. `r.03_mergeInf_simulation.R` (ID83) ended in a
    shell command, now commented out. The ID89 `r.09_barplot.R` now ends
    after writing `trend.xlsx` and `plot_data.xlsx` (identical contents) and
    exits cleanly. Its unused plots are in
    `ID89_topography_analysis_code/likely_dead_ID89_topography_code/`. The
    ID89 `r.02.intersect_no_loop.sh` was a copy of the ID83 one with ID83
    paths. Fixed (2026-10-25): replaced with the corrected version from
    Mini, which uses the `results0322/ID89/` folders that
    `r.03_mergeInf.R` reads. Only `01.rtGroup.bed` comes from the ID83
    results.
  - Fixed (2026-11-06): the ID83 topography steps `normalize.sh` to r.04
    disagreed on input paths, `results/` vs `results0322/`, and columns
    (`ID.class` vs `COSMIC_83`, `ID_O`/`ID_P`), and did not exclude indels
    in regions with genes on both strands, which the rerun of 2026-10-30
    did. On 2026-11-05 Steve asked Mini for the exact scripts of that
    rerun. Mini sent them on 2026-11-06 (`ID83-scripts.zip` in the code
    repo's `not_for_release/`): `normalize.sh`, r.01 to r.04,
    `generate_partialcredit.R`, `add_partial_credit.R`, and the new
    `append_bothstrand.R`, which adds the ICAMS `bothstrand` flag to the
    simulated indels. They replaced the repo copies, with only the header
    comment changed (and the annotation-bed paths in r.02). The README of
    `ID83_topography_analysis_code/` now has a "Data needed to run" section
    in place of "Known inconsistencies", and `data_flow/` was updated. They
    still cannot be rerun locally, because their four external inputs are
    not in any repo. The open questions about those inputs are under
    "Open: Mo (and Mini)".
  - Fixed (2026-10-24): Figures 5, S3, and S4 and Tables S12 to S14 read
    hand copies of topography outputs (`build_fig5/09_*.xlsx`,
    `build_fig_s4/09_*.xlsx`, `build_sup_table_s14/trend_89.xlsx`,
    `build_fig_s3/05_FisherTest/`, `build_fig_s3/06_computeOddsRatio/`).
    They now read the pipeline outputs in `ID83_topography_analysis_code/`
    and `ID89_topography_analysis_code/` directly, and the copies are
    deleted. Both `r.09_barplot.R` scripts were rerun in the repo, and their
    `09_barplot/*.xlsx` tables are now tracked. The figures are
    pixel-identical. Tables S12 and S13 differ only in the 13th to 15th
    significant digit (the copies came from an earlier run), and the paper's
    copies were updated. After the topography rerun, rerun r.05, r.06, and
    r.09, then the figure and table scripts.
  - Fixed (2026-10-23): `build_fig6/Plot signatures and motifs.qmd` read
    `liu_et_al_{83,89,476}_signatures.tsv` from
    `external_data/reijns_et_al_2022/` in the data repo, where they are not,
    so it failed. It now reads them from the top level and renders. The
    sequence logos are identical, and the signature plots differ only by
    font, so the committed PDFs were kept.
  - Fixed (2026-10-24): `build_fig6/ID4_IDF_linking_tumor_indel_annotated_vcf.txt`
    held per-variant indels (with coordinates and sequence context) of
    controlled-access tumors, labeled by signature, so it may be
    re-identifiable. Figure 6 now draws its logos from
    `fig6_logo_counts.tsv` (per-position base counts), written from the
    annotated VCFs by `make_fig6_logo_counts.R`. The file is no longer
    tracked, but it is still in the code repo's git history. So the code
    repo itself will not be released. The release will be a new repo made
    from the tracked files with no history (`git archive HEAD`, then
    `git init`). Data repo `linking_tumors/README.md` now says the file is
    not released. Matching its
    rows to the VCFs showed it came from 3 tumors per signature (C_ID4:
    HMF003015A, SP48008, SP124364; ID_F: HMF004354A, SP103894,
    SP5559), not the two linking tumors, and not the 6 C_ID4 tumors listed
    in the notebook. 6 of its 4,066 logo deletions are not in the current
    VCFs, so 3 of the 4 logos differ slightly from the paper's panel C.

## Open: Steve with Mo

## Open: Mo (and Mini)

- Mo: send the raw simulated VCFs from SigProfilerSimulator (all 6,975
  tumors, default seed). The topography rerun cannot start until they
  arrive (asked 2026-12-01). See "Get the original simulated VCFs from Mo
  and rerun the topography analysis" under "Open: Steve", II.
  On 2026-12-01 Mo sent
  `~/MEGA/important_mut_sig_data/simulated_vcfs_from_mo_2026_12_01/all.simulated.vcfs/`,
  but these are the old annotated files (`<tumor>_<run>.annotated.txt.gz`,
  69,750 = 6,975 tumors x 10 runs), not the raw VCFs. They hold
  215,858,283 rows, the same as `all_simulated_with_annotation.txt`, and
  the G deletions are already lost: in DEL:C:1:5+, 19,472 1-bp G deletions
  vs 2,034,977 1-bp C deletions. So they cannot be used for the rerun.
  Still needed: the raw SigProfilerSimulator VCFs (columns `#Chrom`, `Pos`,
  `Sample`, `Ref`, `Alt`, ..., `Simulations`, `Genome`, `matGenClass`,
  `Strand`), as in the example VCF Mo sent. Steve emailed Mo again asking
  for them (2026-12-01), and the annotated files were deleted.
  Received (2026-12-02): 69,750 raw VCFs (6,975 tumors x 10 runs, all
  present), with the G deletions, mostly right-justified. But they were
  simulated from an older catalog (May and June 2025): 21.75 million
  indels per run vs 18.48 million in `liu_et_al_83_spectra.tsv`, the excess
  in long repeats. Tried (2026-12-02): drop simulated indels with R > 9
  and downsample each tumor, run and ID83 class to the real count
  (`annotate_simulated_vcf.R` in the code repo). Stopped after 237 tumors
  (partial output in
  `~/MEGA/important_mut_sig_data/simulated_annotated_clipped_downsampled_2026_12_02/`):
  after clipping, most classes fall a few percent short of the real
  counts, and the PCAWG input was already effectively downsampled, so
  PCAWG should not be downsampled again. On hold until Steve talks with
  Mo. Steve will see whether new, oversampled simulations can be made
  locally. 31 tumors have fewer simulated than real indels (for example
  HMF002693A, 4,557 vs 34,084), 22 of them MSI-H (list in
  `~/MEGA/important_mut_sig_data/simulated_vcfs_check_2026_12_02/undershoot_tumors.tsv`).
  Two of the MSI-H tumors are far too low: CPCT02230086T (HMF002693A),
  4,557 simulated vs 34,084 real (13%), and SP96133 (PCAWG), 45,920 vs
  77,388 (59%). The other 20 MSI-H tumors are at 76% to 99% of the real
  count, by Hartwig internal ID: DRUP01330020T 76%, DRUP01070080T 81%,
  CPCT02380029T 84%, WIDE01010069T 84%, DRUP01010022T 85%,
  CPCT02210016T 85%, DRUP01010122T 86%, DRUP01010051T 87%,
  CPCT02130140T 88%, DRUP01010148T 90%, CPCT02070023TII 90%,
  CPCT02010882T 91%, DRUP01050002T 91%, DRUP01070008T 91%,
  CPCT02070023T 92%, CPCT02010654T 94%, DRUP01090003T 94%,
  DRUP01340016T 94%, DRUP01070085T 98%, WIDE01010606T 99%.
  Decided (2026-12-02): regenerate the simulations locally instead of
  using Mo's VCFs (see "Open: Steve", II). Steve emailed Mo and Mini
  about this (2026-12-02). Still to ask Mo: why the run numbers in his
  files are 1, 3, 5, ..., 20, and whether he knows why the 31 tumors
  above have too few simulated indels.

(The other topography items moved to "Open: Steve", II, on 2026-11-19.)

## Open: Xueming

(None open.)

## Do just before submission and before posting on bioRxiv

- Steve: release the code as a new GitHub repo, not `Liu2026_code_and_data` itself
  (decided 2026-10-24). The working repo's git history still holds
  controlled-access per-variant data
  (`build_fig6/ID4_IDF_linking_tumor_indel_annotated_vcf.txt`, untracked
  since 2026-10-24), so the working repo stays private and keeps its history
  for internal use.
  - Make the new repo from the tracked files only, with no history:
    ```
    git -C ~/github/Liu2026_code_and_data archive --prefix=Liu2026_release/ HEAD | tar -x -C ~/github
    git -C ~/github/Liu2026_release init && git -C ~/github/Liu2026_release add -A && git -C ~/github/Liu2026_release commit -m "Initial release"
    ```
  - Use `git archive`, not a copy of the folder without `.git`: it copies only
    tracked files (278 MB of the folder's 5.5 GB on 2026-10-24), and leaves
    out untracked and ignored files, such as the old Figure 6 file, scratch
    output, and renders. The repo has no Git LFS files, so no LFS pointer
    files are copied.
  - Not a shallow clone: it keeps the old commit IDs, can be deepened with
    `git fetch --unshallow`, and GitHub often refuses a push from a shallow
    clone to a new remote ("shallow update not allowed"). It gives one
    commit anyway.
  - Before making it, check `git ls-files` in the working repo for anything
    else controlled access, because every tracked file is copied.
  - Before running `git archive`, replace Steve's local paths
    (`~/MEGA/important_mut_sig_data/...`) in `local_dir` in
    `find_annotated_vcfs()` and `find_partial_credit()` in `find_data.R`
    with placeholders, such as
    `"path/to/hartwig/annotated/vcfs"`. Also check
    the other scripts that hard-code `~/MEGA` paths (`rg -l MEGA` in the
    code repo, for example in `build_sup_table_s9/` and
    `build_sup_table_s1/`).
  - Leave out `ID89_topography_analysis_code/likely_dead_ID89_topography_code/`
    (plots from the ID89 r.09 that the paper does not use, moved there on
    2026-10-24). The code repo's `.gitattributes` marks it `export-ignore`,
    so `git archive` already skips it. The same holds for
    `msiseq/likely_dead_msiseq_code/` (the old MSIseq script, moved there on
    2026-10-24). (`build_sup_table_s1/likely_dead_sup_table_s1_files/` was
    deleted on 2026-11-06.) Check that they are absent from the release
    repo, and treat
    any other `likely_dead_*` folder the same way.
  - Fixes made later in the working repo must be copied to the release repo
    again (rerun `git archive` and commit the differences).
  - The data repo `unified_indels_data` gets the same treatment (decided
    2026-11-05), see the next item.

- Steve: make the history-free version of the data repo
  `indelsig/unified_indels_data`, from a `git archive` of `HEAD` as for the
  code repo, because the old history keeps the Hartwig internal IDs. First
  settle the two MSIseq PDFs (see the data repo item under "Open: Steve").
  Also consider removing, before the public copy, the cancer type labels
  of the 21 Hartwig tumors that are not in Martinez-Jimenez et al. 2023
  (`Finest_Cancer_Type`, and `Cancer_Subtype` where it comes from the same
  source, in `sample_info.tsv`). `build_cancer_types/build_cancer_types.R`
  takes them from Mo's Hartwig clinical metadata
  (`~/MEGA/important_mut_sig_data/metadata-from-mo-nov-2026/metadata.tsv`),
  which may be controlled access (added 2026-11-19). The labels of all
  other Hartwig tumors are public in the Martinez-Jimenez supplement.

- Xueming: make the history-free public browser repo
  `XmWU123/indelsig-browser` from the final browser, or bring it up to the
  final version if he already made it after the emails of 2026-11-06, and
  serve indelsig.net from it. Since 2026-11-24 the repo is temporarily
  private. It was public from about 2026-11-11 with 8 commits made before
  the HMF ID fix of 2026-11-24, so its history may hold Hartwig internal
  IDs in the old plots. Remake it with no history before making it public
  again, and check it for Hartwig internal IDs and forks.

- Xueming: once the browser is final, tag a new GitHub release (for
  example V1.1.0), so that Zenodo archives the current app under the same
  concept DOI (10.5281/zenodo.20092288), and add a "How to cite" line (this
  paper and the DOI) to https://indelsig.net and the GitHub README.

## Done

- 2026-12-01: closed. Hartwig internal IDs on indelsig.net, and the
  emails to Xueming of 2026-11-06 and 2026-11-07. Xueming updated the site
  and GitHub from the new files and made a new Zenodo version
  (2026-11-12), and Mo added the GitHub link to the home page
  (2026-11-18). After Steve's email of 2026-11-19, Xueming replaced the
  Hartwig internal IDs in the sample decomposition plots of every
  signature with HMF IDs and made `XmWU123/indelsig-browser` temporarily
  private (2026-11-24). Checked 2026-12-01: `XmWU123/indelsig` is private
  with no forks, GitHub code search finds no CPCT, DRUP or WIDE IDs in it,
  and Steve's spot check of indelsig.net found only HMF IDs. Still to send
  Xueming: the vignette text corrections (per-signature notes, items 4 to
  14), for one more release that also links the Zenodo concept DOI.
- 2026-10-31: one presence threshold. A signature is active in a tumor if
  it accounts for at least 5% of the tumor's indels, in Figures 4A, S1, and
  S6 and Tables S14 and S15. `build_fig_s6/build_fig_s6_stats.R` changed
  from more than 1% (and any exposure > 0 for the Spearman correlations) to
  setting exposures under 5% to 0 when it reads the assignments, and Figure
  4A from > 5% to >= 5% (one exposure is exactly 5%, InsDel6 in
  HMF001288B, and its dot changed imperceptibly). Results, as in the
  check of 2026-10-29: sex hits at q < 0.2 go from 10 to 11 (C_ID19 in
  "Other", male, now in the text), Colon C_ID4 / InsDel4 drop out of the age
  correlations, and the FDR < 0.05 counts of the cancer-type-adjusted age
  models change (exposure 31 to 26, presence 17 to 15, burden-adjusted
  presence 16 to 22). None of the age results in the text changed. The
  methods (signature assignment section) and the Figure S6 legend now state
  the 5% rule. Figures 4 and S6 and Tables S14 and S15 were rebuilt.
- 2026-10-31: closed. MSIseq. Mini reran MSIseq on all 6,975 tumors (Mo's email "The new
  MSIseq result", 2026-10-23). The results, Mini's script
  (`run_MSIseq_overlap_6975.R`), the earlier 220-tumor script
  (`prev-run-MSIseq.R`), and the emails are in
  `unified_indels_data/new-mini-msi-calls/` (committed 2026-10-23 as
  provisional: if Mini and Mo say these are not the right files, move them
  and delete the folder). The new
  calls use a rule set by hand, S.ind > 0.4 and T.ind > 1.2: 204 MSI-H
  (202 before, 195 in both, 7 dropped, 9 added). Checked 2026-10-23: the
  6,975 tumors are exactly those of Tables S11 and S16, and the indel count
  per tumor behind T.ind (T.ind x 3,200) equals the cap-9 spectrum total
  for all of them, so the indel input matches the spectra. Steve emailed
  Mini and Mo (2026-10-23) asking whether `Hg19repeats.rda` is the MSIseq
  package file (answered 2026-10-29: the package help points to
  https://steverozen.net/data/Hg19repeats.rda, and with that file
  `Compute.input.variables()` reproduces Mini's T.ind and S.ind exactly
  for 199 tumors, 104 of them near the cutoffs), whether all Hartwig SBS and indel rows
  are FILTER = PASS (answered by Steve 2026-10-29: yes, only FILTER = PASS
  rows are used for SBS and indels), and (most important) why the hand-set rule was used rather than
  `MSIseq.classify()`, how the two compare, and for
  `MSI_classified_overlap_6975.tsv`. Done (2026-10-30): the new calls are
  in `sample_info.tsv` (16 tumors changed, 204 MSI-H), and Figure 4A and
  Tables S9, S10, and S16 were rebuilt and copied here. MSI-H refit with
  mSigAct is now 197 of 204 (was 200 of 202), MSS-hyper 51 tumors (was 48),
  and Table S10 177 MSI-H and 6,768 MSS (was 175 and 6,770). `ms.qmd` takes
  these numbers from `ms_numbers.R`, so its text needed no edit. Figure 4A
  has the same dots, with small changes in FDR and odds ratio. The project
  CLAUDE.md was updated. Still to do: the MSIseq methods (run on all
  tumors, the inputs, the classification rule, and Mo's request to drop
  the sentence on how the 4,000 cutoff was chosen). Also copy the script
  that made the adopted calls into the code repo's `msiseq/`, with its paths
  set through `find_data.R`, and add it to `data_flow/`.
  Found 2026-10-29: no code applies the S.ind > 0.4 and T.ind > 1.2 rule.
  Mini's script calls `MSIseq.classify()`, and the rule column was added by
  hand. Done (2026-10-30): Mo sent the code that applies the rule. It is
  `msiseq/call_msi_h.R` in the code repo, which reads
  `new-mini-msi-calls/mutationNum_overlap_6975.tsv` through `find_data()`,
  writes `msiseq/msi_h_calls.tsv`, and reproduces the hand-added column
  exactly (204 MSI-H; 195 in both, 7 dropped, 9 added vs. `sample_info.tsv`;
  197 of the 204 are among the 731 mSigAct refits). It is in `data_flow/`.
  Done (2026-10-31): Mo answered (`msiseq_methods_for_mo_2026-10-30.md`):
  he checked SBS6, SBS14, SBS15, SBS20, SBS21, SBS26, and SBS44. He chose
  1.2 to exclude as many false positives as possible. The poly-T
  description matches what he saw. The methods paragraph in `ms.qmd` was
  rewritten with this, with counts from `ms_num$msiseq` (274 by
  `MSIseq.classify()`, 204 by the rule, 70 removed). His spectra of the 70
  are in `unified_indels_data/new-mini-msi-calls/`. Steve (2026-10-31):
  the paper does not mention SP123975 (MSI-H-like but excluded). It is
  noted in the code repo's `msiseq/README.md`. `MSIseq.classify()` has no threshold argument. Its built-in
  classifier (MSIseq 1.0.0) is the single split S.ind > 0.394737, which gives
  274 MSI-H on our tumors. The rule's 204 are a subset of these, so the added
  T.ind > 1.2 drops 70 borderline tumors. To ask Mo at the meeting of
  2026-10-29 (`questions_for_mo_2026-10-29.md`). Once decided, the methods
  and the code repo's `msiseq/README.md` must give the rule and its
  justification. TO DO
  stubs are in both (blue note in the `ms.qmd` section "MSI/MSS status and
  high/low TMB status").
- 2026-10-31: closed. Redo the topography partial credit with the new assignments (needed for
  Tables S12 and S13, `all.indel.ID83.partial.credit.txt`). Mo sent version
  1026 on 2026-10-26. Check
  that it uses the new assignments. Mo knows the new
  assignments are approved. Steve asked Mo (2026-10-23) whether Mini has the
  partial-credit information, how it is computed, and whether we have the
  intermediate results. Waiting for the answer. Mo (2026-10-23): Mini is
  working on the topography analysis, with results in a few days. The
  partial-credit code may be `ID83_topography_analysis_code/
  add_partial_credit.R` and `generate_partialcredit_match_file.R` in the
  code repo. Then Mini reruns r.01 to
  r.04 (the raw inputs are on the Huang-lab server), and we rerun r.05
  onward (Tables S12 and S13, Figure 5, Figures S3 and S4).
  2026-10-30: Mini sent the rerun ("rerun topography results", 2026-10-30,
  with `ID83-results.zip` holding the new r.04 to r.10 outputs, and the
  updated plotting scripts `r.10_proportion_bubbleplot.R` and
  `r.signature_summary.R`). Mini reports changed results: C_ID1 and C_ID7
  no longer show transcription-strand enrichment, 7 signatures are
  enriched in genic regions, and C_ID7, C_ID18, and ID_K are no longer flat
  in replication timing. Done (2026-10-30, replication strand 2026-10-31): the
  new r.04 matrices are in the code repo, r.05, r.06, and r.09 reproduce
  Mini's outputs exactly from them, `build_fig5/assign_asymmetry_type.R`
  uses Mini's corrected summary rule and reproduces her tables, Figures 5,
  S3, and S4 and Tables S12 and S13 were rebuilt and copied here, and the
  `ms.qmd` text was updated (blue notes mark the changes). Figure 5D now
  shows C_ID1 instead of ID_K as the flat example, since ID_K is no longer
  flat. Check: the etiologies of C_ID10 and ID_B, which are now genic (blue
  note in `ms.qmd`). Done (2026-10-31): Mini sent the simulated
  replication-strand matrix. With it, r.05 and r.06 reproduce her
  replication-strand outputs exactly, and Figure 5B, Figure S3B, and Table
  S12 were rebuilt. Still 12 of 26 signatures show replication strand
  asymmetry, but the set changed (blue note in `ms.qmd`). ID_K is still on
  the leading strand.
- 2026-10-31: closed. Mini confirmed that the topography rerun of
  2026-10-30 excluded indels in regions with genes on both strands from the
  transcription-strand analysis, as the methods say ("Indels in
  bidirectionally transcribed regions were ignored"). The earlier code kept
  them (114,297 indels, 0.6%). The scripts in the code repo's
  `ID83_topography_analysis_code/` are the earlier versions, so they do not
  show this step. Done (2026-11-06): Mini's updated scripts, with the
  bothstrand step in r.04 and the new `append_bothstrand.R`, replaced them.
- 2026-10-30: closed. mSigAct refit (added 2026-10-25, spot checked 2026-10-26). Mo's code
  (`mSigAct_for_rerun.R`, from his email of 2026-10-26) is cleaned up
  as `Extraction_and_assignment_code/run_mSigAct_refit.R` in the code repo,
  replacing `mSigAct.R`. It refits only the 89-type part of the spectrum and
  doubles the exposures. Run on 16 of the 731 refit tumors, it reproduced
  all their exposures in `liu_et_al_8?_assignment.tsv`, except InsDel1b of
  HMF001490A (13,340 vs 13,342). Mo confirmed (2026-10-30) that he used
  mSigAct2 1.0.0 (github.com/Rozen-Lab/mSigAct2, branch v3.0.3-branch,
  commit b3e11fc) and mSigTools 1.0.8. Done (2026-10-30): the methods give
  these versions and say that mSigAct refit only the 89-type spectrum and
  that, for all tumors, the 83-type exposures are the 89-type exposures
  summed over the 89-to-83 mapping (checked: exact for all 6,975 tumors in
  `liu_et_al_8?_assignment.tsv`).
  The selection rule reproduces the 731 tumors exactly (checked
  2026-10-26, recorded under the data_flow item).
- 2026-10-30: closed "Mo: update the assignment code for the assignments
  of 2026-10-19". Its three points no longer apply: the scripts and README
  in `Extraction_and_assignment_code/` give the new routing rule; the
  selection of the 731 tumors is coded in `run_mSigAct_refit.R` (whether it
  reproduces the list is the open part of the mSigAct item); and
  `run_SigProfilerAssignment.py` reproduces the exposures of all 6,244
  tumors that are not refit, although it sets no random seed.
- 2026-10-30: closed (Table S14 dropped). Steve (2026-10-25): get the inputs
  for running the ID89 topography steps
  r.01 to r.04 locally, so we can test them, including Mini's corrected
  `r.02.intersect_no_loop.sh`.
  - Done (2026-10-26): Mo sent the ID83 and ID89 partial-credit files
    (version 1026, `all.indel.ID{83,89}.partial.credit.1026.txt.gz`, kept
    outside the repos because they are controlled access).
    `find_partial_credit()` in `find_data.R` in the code repo locates them.
  - Done (2026-10-29): got `01.rtGroup.bed` and
    `repli_strand_info_new.bed`, the `-a` inputs of r.02. They are in the
    code repo under `ID83_topography_analysis_code/01_createBed/` and
    `ID83_topography_analysis_code/reference/ENCODE/`, and both r.02 scripts
    read them from there.
- 2026-10-30: Table S14 (89-type replication timing) dropped, with the
  89-type replication-timing sentences in `ms.qmd` and
  `ID89_topography_analysis_code/` and `build_sup_table_s14/` in the code
  repo. The analysis had no simulated control, so it could not separate a
  signature's trend from the general late-replication enrichment of
  indels. Tables S15 to S17 became S14 to S16 in both repos, the manifest,
  `ms_numbers.R` (`ms_num$s15` is now `ms_num$s14`), `data_flow/`, the
  project CLAUDE.md, and `explore-attributions/`. Table numbers in the Done
  items below and in older notes are the old ones. The question whether the
  ID89 partial credit was normalized (found 2026-10-29: the old r.04 matrix
  had about 3 counts per indel, so it could not come from per-indel
  fractions) no longer matters for the paper. The local ID89 run (28 GB,
  controlled access) is in
  `~/MEGA/important_mut_sig_data/id89_topography_run_2026-10-29/`. Its
  `ID89/01_createBed/` (18 GB, the r.01 reformatting of the ID89 partial
  credit, which is kept) was deleted on 2026-11-19, leaving 11 GB.

- 2026-10-29: Figure S1 dots. The mSigAct refits added 118 dots and removed
  12 (923 to 1,029), 84 of the added from 1 to 3 tumors. 102 of the 119
  tumor-signature pairs behind them were mSigAct refits (69 MSI-H), with a
  median exposure of 196 indels, 3.6% of the tumor's indels, which passed
  the absolute 0.03 mutations/Mb cutoff because the tumors are large.
  Steve and Mo decided to count a signature in Figure S1 only if it is at
  least 5% of the tumor's indels, as in Figure 4A (code repo 9a8a2bc, paper
  896b920, legend updated). Figure 4B is left as is. With the 5% rule it
  keeps the quoted numbers and the MMR cluster (InsDel7, InsDel_J, InsDel2c,
  InsDel2b, InsDel_D, C_ID2 with SBS44, SBS6, SBS26), but InsDel11 and
  InsDel_M drop out, and its hand-placed boxes would need adjusting.
  Precedent for a share cutoff: deconstructSigs drops signatures under 6%
  (Rosenthal et al. 2016, https://doi.org/10.1186/s13059-016-0893-4).

- 2026-10-29: Figure S1, stomach InsDel1a rose more than tenfold (0.13 to
  1.60 mean mutations/Mb) with the new assignments. Almost all of the rise
  is one tumor, HMF002760A (267,486 indels, refit with mSigAct). On the
  same double-counted scale, InsDel1a went from 0 to 116,852 and InsDel_D
  fell from 126,822 to 15,520 (InsDel_L 368,017 to 335,958, InsDel7 40,134
  to 58,926). The 14 tumors are not quite the same: HMF000095A (1,230
  indels) lost InsDel1a and HMF002760A gained it. The other 13 have about
  the same InsDel1a as before. InsDel_D and InsDel1a are similar (cosine
  0.85, both mostly T insertions into runs of 5 or more), but the tumor's T
  insertion peaks are A-flanked, as in InsDel1a, and InsDel_L covers its
  Ins C(4,6) and L(2+)R(5+) peaks. The new fit reconstructs the spectrum
  better (cosine 0.9992 vs. 0.9919). Steve decided to keep the new fit.
  Stomach C_ID1 (0.09 to 0.70) probably has the same cause (83-type ID_D
  fell as C_ID1 rose), not checked per tumor.

- 2026-10-29: reran the outputs that read the assignment tables after
  HMF002684A was changed on 2026-10-26, as Mo advised, to the exposures
  from the SPA rerun of 2026-10-25 (InsDel5a / C_ID5 = 288, was InsDel19a /
  C_ID19 = 288; data repo 706124e). It has 144 indels and a poly-T ratio of
  0.097, so it is not an mSigAct tumor, and it is not in the Figure S1 list.
  Mo says (2026-10-26) the partial-credit files of 2026-10-26 already have
  the new assignment. Rerun: Tables S9, S10, S11, S15, S16, and S17,
  `build_fig4/`, `build_fig_s1/`, `build_fig_s6/` (with the two
  prototypes), and `ms_numbers.R` (code repo e6de415). `vignette/` reads
  only the file's modification time, so it was not rerun. Tables S9, S10,
  and S17 and Figures 4, S1, and S6 are unchanged in content. Table S11
  changed only in HMF002684A. In Tables S15 and S16 the Bone/Soft tissue
  C_ID19, C_ID5, InsDel5a, and InsDel19a rows, the pooled C_ID5, InsDel5a,
  C_ID19, and InsDel19a rows, and some FDRs changed slightly. No call at
  q < 0.2 changed. Tables S11, S15, and S16 were copied to `sup_tables/`.

- 2026-10-24: Steve decided on the Figure S1 dot cutoff: a dot is hidden
  when <= 10% of tumors have the signature and the mean is < 0.03
  mutations/Mb, as in `build_fig_s1/make_figure_s1_layout.R`. The deleted
  notebook used 1%. 10% reproduces the earlier Illustrator figure.

- 2026-10-23: `QUESTIONS_FOR_MO.md` (compiled 2026-10-15: Table S17
  `mutation_burden` and poly-T ratio, mSigAct routing, the hypermutation
  definition, and MSI status) was merged into this list and deleted (it is
  in the git history). Everything in it was answered and is recorded
  below, except updating the routing code ("Open: Mo") and stating MSI status
  consistently ("Open: Steve").

- 2026-10-22: meeting with Mo (8 PM US time).

- 2026-10-22: Figures S1a and S1b are built by
  `build_fig_s1/make_figure_s1_layout.R` in the code repo, replacing the
  Illustrator assembly, with etiologies from
  `build_fig_s1/figure_s1_etiologies.tsv`. The color is the mean (not the
  median) mutations per Mb among tumors with the signature, as the code
  always computed. The legend and the caption in `sup_figs/sup_figs.qmd` now
  say so.

- 2026-10-22: new signature assignments adopted. Mo (email "Question about
  S11", 2026-10-19) could not reproduce some of the earlier assignments
  (probably because no random seed was set) and reconstructed the original
  workflow: SigProfilerAssignment on the 172-type catalogs, then mSigAct
  reruns for (1) tumors with > 4,000 indels and (2) tumors with poly-T
  ratio > 0.5 and a SigProfilerAssignment reconstruction cosine similarity
  < 0.9 in either the 83-type or the 89-type fit (731 tumors).
  - The four attachments of that email are in
    `unified_indels_data/assignments_2026-10-19/`:
    `ID83.SPA.assignment.1020.txt`, `ID89.SPA.assignment.1020.txt`,
    `assignment.high.similarity.samples.for.figureS1.txt` (6,516 tumors),
    and `mSigAct.reanalyzed.samples.txt` (731 tumors). The first two were
    removed on 2026-10-25 because they are identical to
    `liu_et_al_83_assignment.tsv` and `liu_et_al_89_assignment.tsv`. 819 tumors have
    exposures that differ from the earlier ones by more than 0.5 (Mo said
    784).
  - The list has all 248 assigned tumors with > 4,000 clipped indels. The
    one other such tumor, the exome tumor
    `WES::TCGA-EW-A2FV-01A-11D-A17D-09` (4,198 indels), is one of the 3
    tumors without assignments, because it is the only tumor with its
    signature, which is its own spectrum (Steve).
  - `mSigAct.reanalyzed.samples.txt` in this repo holds the 731-tumor list.
    The old 2026-10-18 list (1,535 tumors) is only in the git history.
  - The new tables replace `liu_et_al_{83,89}_assignment.tsv` in the data
    repo, whose README describes them. Figure 4, Figure S6, and Tables S9,
    S10, S11, S15, and S16 were rebuilt and copied here. Table S17 did not
    change.
  - The methods give the new routing rule (731 tumors refit with mSigAct,
    including 200 of the 202 MSI-H tumors), with the counts from
    `ms_numbers.R`. The blue Table S11 note was replaced: every column sum
    is now twice the indel count, which resolves the question of the 503
    tumors with single-counted sums.
  - The sex-bias paragraph follows the new Table S15 (lymphoid and "Other"
    hits gone, Pancreas InsDel12/C_ID12 female-enriched, Liver C_ID5
    added).
- 2026-10-22: age analysis adjusted for cancer type. The pooled "Overall"
  Spearman correlation in Table S16 and Figure S6B confounded age with
  cancer type (InsDel5b was significant overall but had no age effect
  within cancer types). It was replaced by regression models with cancer
  type as a covariate (`age_glm_table()` in
  `build_fig_s6/build_fig_s6_stats.R`, Table S16 sheet "Adjusted for cancer
  type"): negative binomial exposure ~ age + cancer type in tumors with the
  signature, and logistic presence ~ age + cancer type, with and without
  log10 total indels. The InsDel5b sentences were deleted, and a green
  sentence in the age paragraph gives the adjusted effects for C_ID1,
  InsDel1a, C_ID5, and InsDel5a. Prototypes of the joint age/sex models
  and of the adjusted Table S15 are in `build_fig_s6/` (see "Open: Steve
  with Mo").
- 2026-10-22: the methods give the high-TMB cutoff (Mo, 2026-10-18: > 4,000
  indels after clipping to R <= 9, and the extraction was redone after
  clipping) in the de novo extraction section (249 of 6,978 genomes, from
  `ms_num$tmb`) and in the MSI/TMB section.
- 2026-10-22: Table 1's first column is "89/476-Type Classification
  Signature ID" in the code repo's `vignette/table_1_autogenerated.xlsx`,
  its copy here, and the hand-edited `table_1_autogenerated_edited.xlsx`
  that `ms.qmd` reads.
- 2026-10-22: the vignette, the single-signature pages and Table 1 were
  rerendered with the new input data. Nothing substantive changed: the
  vignette does not read the assignments.
- 2026-10-22: `ms.qmd` cites the Degasperi et al. Zenodo data record
  (10.5281/zenodo.5571551, `SBS_v2.03.zip`) for the SBS activities in the
  Figure 4B methods, and "(Table S11)" now refers to our indel activities.
- 2026-10-22: the browser DOI was checked. 10.5281/zenodo.20092288 is the
  concept DOI (always the latest version) of the Indel Signature Browser
  by Xueming Wu, Steven G. Rozen, and Mo Liu. Its only version is V1.0.0
  (2026-05-09), archiving GitHub release V1.0.0 of
  XmWU123/indel-signature-browser, since renamed XmWU123/indelsig (GitHub
  redirects; XmWU123 is the GitHub name). The repo was pushed after that
  (2026-07-13) with no new tag, so the archive is older than the running
  app. `ms.qmd` now cites the DOI after https://indelsig.net. indelsig.net
  and the GitHub README do not give the DOI or the paper (see "Open:
  Xueming").
- 2026-10-22: Table S9 no longer has `MSI_status` ("MSI status" in the main
  sheet, "MSI status = MSI" in the summary sheet), following the decision
  to use only MSIseq. `build_sup_table_s9/build_sup_table_s9_pol_proofreading.R`
  in the code repo no longer writes them, and its comments and README say
  not to add them back. It also now spells "tumor". "Total somatic indels"
  is the column sum of the clipped 89-type spectra.
- 2026-10-18: the same MSI-H and hypermutation definitions are used
  everywhere. The scripts in `explore-attributions/` were switched on
  2026-10-17 (ce9a4f3). On 2026-10-18 the numbers in
  `id1_id2_idN_findings.md` and `more-on-attributions.md` were updated from
  the regenerated outputs (several findings about MSS hypermutated tumors
  no longer hold), and the two scripts that reproduce Mo's original figure
  with `MSI_status` say so in a comment.
- 2026-10-17: `build_fig4/all_cancer_types_enrichment.R` calls a tumor
  hypermutated if it has > 4,000 indels in the R <= 9 clipped spectra
  (column sums of `liu_et_al_83_spectra.tsv`). Figure 4A was recomputed.
  MSS-hyper now has 48 tumors instead of 723, and its only dot is InsDel3b
  instead of InsDel14. The legend already says "> 4,000 indels", and the
  results text does not mention the MSS-hyper column.
- 2026-10-17: Table S17 is built by
  `build_sup_table_s17/build_sup_table_s17.R` in the code repo.
  `mutation_burden` and the poly-T ratio are computed from the clipped
  spectra, and the other columns reproduce exactly. The legend gives the
  channels in the poly-T ratio (INS:T:1:5+ and DEL:T:1:5+, so deletions
  are from runs of 6 or more Ts) and no longer says that tumors with a
  ratio of 0.5 or more went to mSigAct. The methods wording about poly-T
  tracts was fixed on 2026-10-18.
- 2026-10-17: answered by Mo and done: ID_N and InsDel_N_beta in Table S15
  (Table S15 and Figure S6 regenerated), and `donor.all_projects.tsv.gz`
  (the ICGC portal download of 9 May 2024 named in the data repo README).

# Figures, sup figures, and sup tables vs. the code repo (2026-10-07)

Run `Rscript check_main_figures.R`, `Rscript check_sup_figures.R`, and
`Rscript check_sup_tables.R` to see the current state. Open items from this
list are in the sections above.

1. Closed (2026-10-17): read Mo's email replies. Follow-ups are in the
   sections above.
2. Topography annotations and simulations. Answered (Mo, 2026-10-07 and
   2026-10-08, and Steve, 2026-10-17): `dna.region` and `trans.strand` came
   from ICAMS with `trans.ranges.GRCh37` (GENCODE 30 CCDS genes), genome
   build hg19 (GRCh37). SigProfilerSimulator 1.2.2 was run as
   `sigSim.SigProfilerSimulator("project", "/path/to/project/", "GRCh37",
   contexts=["ID"], simulations=10)`. The strand column (+, -, Q) is
   computed by SigProfilerSimulator (`mutational_simulator.py`, lines
   1134-1151). Decision: 10 simulations per tumor is enough. Mo asked that
   we cite Otlu et al. 2023 and Bergstrom et al. 2020. Done (2026-10-17):
   filled the placeholders in the green "Simulating synthetic cancer
   datasets" and "Annotating somatic indels as genic or intergenic"
   paragraphs in `ms.qmd`, and updated the blue strand note with Mo's
   answer. Still open: indels in genes on both strands (see "Open: Mo").
3. Mini replied 2026-10-08. `ID83_topography_analysis_code/r.09_barplot.R`
   (now in the code repo) creates `09_barplot_data.xlsx` and
   `09_all_lm_trend.xlsx`, and reproduces all 714 trends in Table S13.
   Table S13 is confirmed to come from `09_all_lm_trend.xlsx`. The 89-type
   scripts are in `ID89_topography_analysis_code/`. Mini later sent the r.04
   inputs `tissue.rtGroup.{Mutation,Simulated}_50cutoff.xlsx`, now in the
   code repo. With them, r.09 reproduces Table S13, Figure S4, and Figure 5D
   exactly (2026-10-16). Mini also sent the 89-type r.04 matrix, and the
   ID89 r.09 reproduces Table S14 exactly. `build_sup_table_s14.R` now
   builds the table (2026-10-16). Still missing, but only needed to rerun
   the steps before r.04: the 89-type per-indel input
   `all.indel.ID89.partial.credit.txt` (too big to email). In `ms.qmd`, the
   89-type replication-timing result now cites only Table S14, since Figure
   S4 shows only 83-type signatures (2026-10-16). The
   replication-timing methods and the Fig 5D
   legend now follow r.09_barplot.R (500-indel minimum, trend rule), in
   green for review (2026-10-08).
4. Closed (2026-10-07): Fig S2. Mo has no assembly code, so we wrote
   `build_fig_s2/make_figure_s2_layout.R` in the code repo. It builds
   `sup_fig_s2_msighdp_signatures_draft.pdf` in the paper's layout from the Table S2, S4, and
   S6 signatures. The paper's `sup_figs/sup_fig_s2_msighdp_signatures.pdf` is edited by hand
   from the draft, as recorded in `sup_figures_manifest.tsv`.
5. Closed (2026-10-17): Table S17 (sample metadata). Patient, age, sex,
   MSI status, major cancer type, and cohort come from
   `unified_indels_data/sample_info.tsv`, which also has 41 samples not in
   S17. `MSIseq` matches `MSIseq_MSI.H` in `sample_info.tsv` for all 6,975
   tumors. `Cancer Type` matches `Original_Cancer_Type` there, except that
   Colon, Head, and Bone-SoftTissue are renamed Colon/Rectum, Head and
   neck, and Bone/Soft tissue (2026-10-07). S17 has a "legend" sheet.
   Decision (Mo, 2026-10-16): mutation counts come from the spectra in
   `unified_indels_data`, which are clipped to repeat length R <= 9 (column
   sums of `liu_et_al_83_spectra.tsv`). The earlier `mutation_burden` and
   poly-T ratio came from an older, pre-cap-9 version of the data.
6. Closed (2026-10-18): Figure 4A MSS-hyper threshold (see "Done").
7. Closed (2026-10-17): Figures S1 and S6, and Tables S15 and S16.
   - Figure S1 reproduces. It reads `sample_info.tsv` and the assignment
     tables from the data repo.
   - `HMF_metadata.tsv` (controlled-access Hartwig clinical data) was
     removed from the code repo and its git history, and the repo was
     force-pushed. Mo, Mini, and Xueming were emailed to reset their clones.
   - Table S16 reproduces. Table S15 and Figure S6A were regenerated with
     ID_N and InsDel_N_beta, which Mo had left out by mistake (186 groups,
     same 10 at FDR < 0.2).
   - Figure S6 is now assembled in R by
     `build_fig_s6/make_figure_s6_layout.R`, replacing the Illustrator
     version. The sex-bias text in `ms.qmd` was updated to match.
   Details in `sup_figs_and_tables_sources.md`, items 4 and 5.
8. Review the STAR Methods for the topography analysis (see "Open: Steve").
9. Closed (2026-10-17): SigProfilerTopography
   (https://github.com/AlexandrovLab/SigProfilerTopography) uses the same
   indel strand rule as we do. It reads the strand from the `seqInfo`
   output of SigProfilerMatrixGenerator (`MutationMatrixGenerator.py`,
   lines 1427-1443 and 1789-1799 at commit e67c5c4). There, an indel whose
   bases are only C and T is on the + strand, only G and A on the - strand,
   and mixed (for example GAGAGA->GAGA) gets strand 0 (Q), which
   SigProfilerTopography excludes (`ReplicationStrandBiasAnalysis.py`,
   lines 389-396 at commit bff7a86). Recorded in the blue strand note in
   `ms.qmd`.
10. Closed (2026-10-17): file names aligned across the two repos. Each
   paper figure or table has the same name as its source in the code repo,
   number first, then a short description: `main_figures/fig5.pdf` from
   `build_fig5/fig5.pdf`, `sup_figs/sup_fig_s3a_transcription_strand.pdf`
   from `build_fig_s3/`, and `sup_tables/sup_table_s2_msighdp_83_type_signatures.xlsx`
   from `build_sup_table_s2/`. Hand-edited figures come from a `_draft`
   source (for example `sup_fig_s5_rnase_h2_spectra_draft.pdf`).
   `Sup Tables/` was renamed `sup_tables/`. Renumbering a figure or table
   now means renaming it in both repos and in the manifests.
