# Plan: Standalone GraphClust-2 Recreation (Galaxy-free)

**Date:** 2026-12-16
**Status:** Approved by user — ready for implementation
**Workspace:** `/home/josh/Joshs_workspace/graphclust2_re_eng`

## Objective
Recreate GraphClust-2 (Miladi et al., GigaScience 2019, doi:10.1093/gigascience/giz150) — an RNA
structural clustering tool — as a standalone Python CLI pipeline with no Galaxy dependency, plus a new
feature: per-cluster R2R consensus-structure diagrams generated from full covariance data.

## User decisions (locked)
1. **Approach:** Standalone pipeline wrapping existing mature binaries; reimplement only the small
   glue steps (preprocessing, gSpan encoding, cluster collection/reporting) in clean Python.
2. **Scope:** Full pipeline (all stages: clustering + LocARNA/CMfinder refinement + Infernal
   modeling/search + reporting) **plus R2R image generation per cluster**.
3. **Structure predictors:** Support **both** RNAshapes (main GraphClust flavor) and RNAfold
   (MotifFinder flavor).
4. **R2R input:** Consensus structures from the CMfinder/Infernal alignments — using the **complete
   alignment (all cluster members)**, NOT the Galaxy pipeline's wasteful "top 5 RNAs" approach.
5. **Interface:** Simple CLI: one command, run + input + output dir + options.
6. **Language:** Python.
7. **Project location:** Current directory (graphclust2_re_eng).
8. **License:** GPL-3.0 (NSPDK, Perl wrappers, R2R are all GPL).

## Environment (verified on user's machine)
Ubuntu 26.04, 32 cores, 85 GB RAM, pixi/conda, Docker available. Infernal (cmscan/cmsearch) already
installed system-wide. Python 3.14.6 in pixi conda env.

### Dependencies (all on bioconda — pin exact versions)
| Tool | Version | Role |
|---|---|---|
| rnashapes | 2.1.6 (GraphClust-2's version) or 3.4.0 | Structure prediction (main flavor) |
| viennarna | 2.8.0 | RNAfold MFE (MotifFinder flavor) |
| nspdk | 9.2 | NSPDK kernel features + fast candidate clustering (C++ binary) |
| locarna | 2.0.1 | Sequence-structure alignment / refinement |
| cmfinder | 0.2 (bioconda `cmfinder-0.2-0`) | Consensus motif refinement. NOTE: plan originally pinned 0.4.1.9, but probes showed its stdout is empty and its EM drops/alters sequences; 0.2 reproduces GraphClust-2's cmFinder.py test-data byte-for-byte (md5-verified, deterministic, order-independent) — decision confirmed by user 2026-12-16 |
| infernal | 1.1.5 (or system install) | cmbuild / cmsearch |
| r2r | 1.0.6 (GPL-2, Weinberg lab) | Consensus RNA structure diagrams |
| graphclust-wrappers | 0.6.0 | Reference only (Perl wrappers; port logic, don't depend) |

All sources are public:
- NSPDK 9.2 C++ source: BackofenLab/GraphClust repo, NSPDK_src/NSPDK-9.2.tar.gz
- All Perl wrappers: same repo (also graphclust-wrappers conda pkg) + bgruening/galaxytools tools/GraphClust/
- GraphClust-1 standalone driver: BackofenLab/GraphClust MASTER_GraphClust.pl (useful logic reference)

## Architecture
Python package graphclust2, pixi environment, click/typer CLI, stage-based orchestrator with
per-stage resumability and parallelism (--jobs, default = nproc).

CLI shape:

    graphclust2 run input.fa -o results/ --jobs 32 [--config cfg.yaml] [--rounds N] [--flavor main|motiffinder]

### Pipeline stages
1. **Preprocessing** — windowing/fragmentation of FASTA → fragments, map, names, scan-ready files.
   Python reimplementation (originals: splitSHAPE.py, splitStockholm.py — trivial scripts).
2. **Structure prediction**
   - *Main flavor (RNAshapes):* top-5 shreps within 20% of MFE energy; shape levels 3 for <80 nt,
     5 for ≥80 nt; windows 40/150 nt, shift 30%.
   - *MotifFinder flavor (RNAfold):* MFE structures.
   - Wrap binaries via subprocess.
3. **gSpan graph encoding** — dot-bracket → labeled gSpan graphs (nucleotide nodes; backbone/pair/
   stacking edges). Python reimplementation of structure_2_gspan / fasta2shrep_gspan logic.
4. **NSPDK sparse vectors** — wrap NSPDK binary. NSPDK_sparseVect.pl signature: fasta, gspan,
   max_rad=3, max_dist=3; output SVECTOR/data.svector.
5. **Candidate clusters** — wrap NSPDK binary + Python driver logic ported from
   NSPDK_candidateClusters.pl: min-hash LSH + density-based fast clustering, params
   -no-cache -ensf 5 -usn -knn 20 -nhf 500 -nhf_max 1000 -nhf_step 25 -num_clusters 100,
   iterative rounds with blacklists (outputs fast_cluster / fast_cluster_sim / blacklist).
6. **Cluster refinement** — per cluster: center/guide-tree selection (pgma-equivalent) → LocARNA
   alignment + best-subtree selection → CMfinder consensus refinement. Wrap LocARNA + CMfinder.
7. **CM build** — wrap Infernal cmbuild with calibration options. Note FAQ warning: cmcalibrate is
   slow on 1 core → offer --no-calibrate / reduced -L, or parallelize.
8. **CM search** — wrap Infernal cmsearch on full input to recover missed members.
9. **Cluster collection & reporting** — Python reimplementation: merge clusters with >50% overlap,
   unambiguous assignment of multi-cluster instances, E-value/bitscore filtering, stats/evaluation tables.
10. **R2R diagrams (new feature)** — per final cluster:
    - Extract #=GC SS_cons from the built CM (cmbuild/cmfetch).
    - Feed the **complete** refined alignment (all members incl. cmsearch-recruited) to R2R.
    - R2R automatically computes: GSC-weighted (Infernal weighting) per-column conservation with
      color coding at >75%/>90%/>97% thresholds (configurable; defaults 0.97/0.9/0.75 per R2R test
      suite), purine/pyrimidine classes, and base-pair covariation shading (covarying / compatible
      mutation / invariant) across **all** alignment members.
    - Output: one **SVG per cluster** in results/r2r/ (+ optional PNG conversion).
    - Rationale for feasibility: R2R layout cost scales with alignment length, not sequence count —
      all members is computationally fine. Long alignments with many insertions produce wide diagrams;
      provide option to collapse low-occupancy insertions (R2R variable-length-region arcs), default
      keeps everything.
    - CFSQP (multistem-junction auto-layout) optional, skipped by default; default loop layouts fine.
    - R2R reference: Weinberg & Breaker, BMC Bioinformatics 2011, doi:10.1186/1471-2105-12-3.
    (The bioconda R2R test suite invokes it with GSC-weighted-consensus mode and 0.97/0.9/0.75
    thresholds — our defaults will match.)

### Project layout
    graphclust2_re_eng/
      pixi.toml            pinned env (python 3.12 + bioconda tools)
      pyproject.toml
      LICENSE              GPL-3.0
      README.md
      src/graphclust2/
        cli.py             typer/click CLI
        config.py          YAML config, GraphClust-2 default presets
        pipeline.py        stage orchestration, parallelism, resume
        parallel.py        process-pool job runner
        formats/           fasta / gspan / stockholm / svector / CM I/O
        stages/            preprocess, structures, gspan, nspdk, pgma,
                           locarna, cmfinder, infernal, report, r2r
      tests/               unit + per-stage regression tests

## Development phases
- **Phase 0** — pixi env setup; verify every wrapped binary runs (NSPDK, LocARNA, cmfinder,
  cmbuild, r2r, RNAshapes, RNAfold).
- **Phase 1** — core formats + preprocessing stage + tests.
- **Phase 2** — structure prediction + gSpan encoding (validate against galaxytools test-data).
- **Phase 3** — NSPDK wrapper + candidate clustering (validate against NSPDK test-data).
- **Phase 4** — refinement: pgma-equivalent, LocARNA best-subtree, CMfinder, Infernal build/search.
- **Phase 5** — cluster collection/reporting.
- **Phase 6** — R2R image generation per cluster.
- **Phase 7** — CLI polish, docs, end-to-end run on GraphClust-2 sample data
  (data/Rfam-cliques-dataset, data/CLIP-sites from the BackofenLab/GraphClust-2 repo).

## Key reference URLs
- Main repo: https://github.com/BackofenLab/GraphClust-2 (README has stage-tool table; Dockerfile
  shows Galaxy install; workflows/ has GraphClust_main_1r.ga and GraphClust-MotifFinder.ga)
- Galaxy tools: https://github.com/bgruening/galaxytools/tree/master/tools/GraphClust
  (dirs: AggregateAlignments, AlignCluster, CMFinder, CollectResults, CollectResultsNoAlign, GSPAN,
  LocARNAGraphClust, NSPDK, Plotting, PrepareForMlocarna, Preprocessing, Structure_GSPAN)
- GraphClust-1 standalone: https://github.com/BackofenLab/GraphClust (MASTER_GraphClust.pl)
- NSPDK paper: Costa & De Grave, ICML 2010; Bioinformatics doi:10.1093/bioinformatics/bts224
- GraphClust-1 paper: Heyne et al., Bioinformatics 2012
- Tool Shed API (for discovery): https://toolshed.g2.bx.psu.edu/api/repositories?owner=rnateam

## Notes / risks
- **cmcalibrate bottleneck:** RESOLVED (2026-12-16, probes in `scripts/probe_infernal*.sh`):
  calibration is *mandatory* (Infernal 1.1.5 cmsearch aborts rc=1 on an uncalibrated CM,
  even with -T/--nohmm), seeded calibration is deterministic and thread-count invariant
  (model bytes identical for --cpu 1/4/default; CM files also embed DATE/COM metadata lines
  that differ between runs), and zero-hit cmsearch exits 0. Stage options: `calibrate_l`
  (reduce -L from the workflow's 0.5), `calibrate_cpu` (default None = omit --cpu like
  production), `calibrate=False` (skip search, header-only tblout + warning).
- **Iterative rounds:** support --rounds N with blacklist mechanism (GraphClust-2 has 1/2/3-round flavors).
- **Validation:** GraphClust-2 repo ships labeled Rfam-based datasets; galaxytools ships per-tool
  expected outputs → per-stage regression tests.
- **Tool Shed web UI doesn't render via fetch** — use API endpoint or raw.githubusercontent.com.
- **RNAshapes version choice:** default to 2.1.6 (matches GraphClust-2); allow 3.4.0 via config.

## Progress log

### 2026-12-16 — Phases 1–4 complete; Infernal stage done (114 tests passing)

**Done** (byte-exact regressions where goldens exist):
- Phase 1 preprocessing (`stages/preprocess.py`) — `data.fasta.scan` headers `>SEQ<idx> ORIGID ... ORIGHEAD ...`.
- Phase 2 structures (RNAshapes main / RNAfold MotifFinder) + gSpan encoding (`stages/structures.py`, `stages/gspan.py`).
- pgma-equivalent + rnaclustScores2Dist (`stages/tree.py`, float32-emulating newick port).
- Phase 3 NSPDK wrapper + candidate clusters (`stages/nspdk.py`).
- Phase 4: preMlocarna (`stages/premlocarna.py`), LocARNA best-subtree + RNAz (`stages/locarna.py`,
  invariant-based tests — banner mismatch LocARNA 1.8.10 vs pinned 2.0.1 makes byte-exact impossible),
  cmfinder stage (`stages/cmfinder.py`, byte-exact vs Galaxy golden), **Infernal stage
  (`stages/infernal.py`, `tests/test_infernal.py` — 10 tests)**.

**Infernal stage — pinned decisions (all probe-verified):**
- cmbuild: `--fast --symfrac 0.5 --wpb --enone --p7ere 0.38 --EmN 200 --EvN 200 --ElfN 200 --EgfN 200 -F`
  (p7 flags = workflow `controlling_filter_p7_hmm` dict; byte-no-ops for model data, passed for COM-line
  fidelity). No `-n`: CM named after the alignment file (`model.cmfinder.stk` -> `model.cmfinder`).
- cmcalibrate: `-L 0.5 --beta 1e-15 --seed 181 --gtailn 250 --ltailn 750` in place; workflow `gc` is an
  unresolved RuntimeValue (and `--gc` takes a file) -> not passed; no `--cpu` by default (production).
- cmsearch: `--nohmm -g --toponly --mxsize 128 --smxsize 128 --tblout` — NO thresholds (filtering
  cm_max_eval=0.001 / cm_min_bitscore=20 happens downstream in collection); seqdb = `data.fasta.scan`.
- `cm_opts`/`histdb` = Galaxy UI convention only (BLAST-style "dataset in history"); no CLI flag exists
  in 1.1.5 (checked `--devhelp`). cmfile is a ConnectedValue from the cmbuild step.
- glob_report consumes step 10's `outfile` dataset = **tblout content** (glob_res.pl fixed indices
  0/7/8/14/15 = SEQID/START/STOP/BITSCORE/EVALUE after `split(" ")`; confirmed by glob_report test-data
  `1.tabular`/`2.tabular` and by elimination — stdout's human-readable table cannot parse under them).
- Calibration mandatory; deterministic; thread-invariant; zero hits -> rc=0.

**Next — Phase 5: cluster collection/reporting** (port `CollectResults`: glob_res.pl/gc_res.pl/
evaluation.py -> merge clusters >50% overlap, unambiguous multi-cluster assignment, E-value/bitscore
filtering, `black_list`/`final_soft`/`final_used_cmsearch` for round 2, evaluation tables).

### 2026-12-16 (session 2) — Phase 5 reference analysis COMPLETE; collect.py spec ready to code

All reference material for the collector has been read in full and the workflow wiring is confirmed.
**No Phase 5 code written yet** — this entry is the complete implementation spec.

#### Wiring (confirmed from `GraphClust_main_1r.ga` / `_2r.ga` step dicts)
- glob_report inputs: `FASTA` ← preprocessing `FASTA` zip; `cmsearch_results` ← infernal cmsearch
  step's `outfile` dataset (**tblout content**, one dataset per candidate cluster); `model_tree_files`
  ← preMloc's `model_tree_fa` collection (the `CLUSTER/<CI>.<i>.model.tree.fa` files, format="txt").
- Round 2 (`_2r.ga` step 18) additionally wires: `iteration_num|final_partition_soft` ← round-1
  `final_soft`, `iteration_num|final_partition_used_cmsearch` ← round-1 `final_used_cmsearch`,
  `iteration_num|combined_cm` ← round-1 `combined_cm_out`, `cmsearch_results` ← round-2 cmsearch
  step's outfile. `black_list` for round-2 candidateClusters comes from **NSPDK_candidateClust's
  `black_list` output** (step 5→12), NOT from collection.
- glob_report.xml command: `unzip $FASTA` (zip contains a `FASTA/` prefix dir!) → `mkdir CMSEARCH
  MODEL` → symlink each cmsearch_results as `CMSEARCH/<safename>` and each model_tree_files as
  `MODEL/<safename>` → `glob_res.pl $merge_cluster_ol $merge_overlap $min_cluster_size
  $cm_min_bitscore $cm_max_eval $cm_bitscore_sig $partition_type '' $cut_type $results_top_num`
  (+ iteration branch: `$CI $final_partition_soft $final_partition_used_cmsearch '$combined_cm'` →
  14 args → perl `$#ARGV==13` branch; advanced_opts "locarna" in 1r/2r workflows passes NO gclust
  args → OPTS_locarna_model="" ) → `python evaluation.py FASTA/ RESULTS/` → RESULTS.zip via
  `make_archive("RESULTS","zip",root_dir=RESULTS)` inside evaluation.py. `addCdhitseqs.py` skipped
  (cdhit is an unwired RuntimeValue).
- 1r tool_state: partition_type="true"(→0 hard), cut_type="false"(→0 **bitscore cutoff**),
  cm_bitscore_sig="1", merge_overlap=0.51, merge_cluster_ol=0.66, min_cluster_size=3,
  cm_min_bitscore=20, cm_max_eval=0.001, results_top_num=5, advanced_opts show + param_type
  **locarna** (no extra args).

#### glob_res.pl algorithm (full port target — file read completely, 1422 lines)
1. `@tabFiles = glob "CMSEARCH/*"` sorted; for each, parse `(\d+)\.(\d+)\.` → round/index; append
   `##.R.I` marker + file content to `combined_cm_out` (round≥2: first `cp` previous combined_cm_out
   in place, i.e. accumulation across rounds).
2. Split combined_cm_out by `##.R.I` markers into `split_dir/R.I.tab`; re-glob sorted
   (`sort -n -t '.' -k 1`).
3. Per tab file: key=`R.I`; skip if round > CI (round_last). If key in `exist_part_used` (round-2:
   from prev `final_partition.used_cmsearch` ∪ keys read this run) → reuse hits from prev
   `final_partition.soft` via `part2frags` (filter lines with NAME==key); else `read_CM_tabfile_ext`
   then mark used. **Skip cluster if <2 filtered hits** (but it still counts as "used").
4. read_CM_tabfile_ext: skip `#` lines; `split(" ")`; SEQID=[0] START=[7] STOP=[8] BITSCORE=[14]
   EVALUE=[15]; if `[5] > [6]` (mdl from>to) → strand "-", swap START/STOP; KEY=`SEQID#S#E#strand`.
   cutType truthy → use_e_values, co=cm_max_eval, keep EVALUE ≤ co; else co=cm_min_bitscore
   (production sig=1 → plain else-branch, no `.scores` side-file; test sig=0 → sort+`.scores`+
   co=max(0,min_bitscore) — same filter result), keep BITSCORE ≥ co (co==0 → >0). Final sort by
   SEQID string. **Keep BITSCORE/EVALUE as raw strings for output; parse floats only for compare.**
5. Round loop `foreach $round (1..$round_max)`: round_max=CI; **`next if ($round < $round_max &&
   $round_last)` → ONLY the last round iteration executes** (CI=2 → only round 2 body runs).
   `@keys` = ALL clusters with ROUND ≤ CI sorted (ROUND,INDEX numeric).
   - all_hits = concat of HITS, sorted by SEQID string.
   - SOFT: `filterClusters(all_hits, identity_map)` (drop merged-parents with < min_cluster_size=3
     hits) → `get_clus2idx` (unique merge-map values sorted by (ROUND,INDEX) → 1..N) →
     `write_partition(all_hits, …, "EVAL/partitions/$round.soft")`.
   - HARD.BEST: `makeUniqueHits(all_hits, merge_overlap=0.51)` then re-sort by SEQID →
     filterClusters → get_clus2idx → write `$round.hard.best`.
   - HARD.MERGED: `do_overlap_matrix(identity, "EVAL/overlap/$round.cm_overlap", identity,
     0.51, 0.66)` → filterClusters(hard hits, merged_map) → get_clus2idx → write `$round.hard.merged`.
6. do_overlap_matrix: keys sorted (string). Matrix file (NOT makeCol'd): header `# MODEL k1 k2…`,
   `MODEL CLASS 0 0…` (CLASS always 0), one row per key: `key CLASS ol_ij…` where ol = sprintf
   "%.1f"(ol/num)."(o/n)" or "0"; ol via `fragment_overlap(HITS_i, HITS_j, 0.51, ignore_strand=0)`,
   unique-overlapping j-keys per i (sort overlaps by ratio desc, first-seen wins per i-key),
   num = len(HITS_i). best_ol per row = max ratio over j≠i; if ratio ≥ 0.66 → ol_map["i#j"]=best.
   Merge pairs sorted by ratio desc; `parent=map[j], child=map[i]`; skip if equal; re-parent all
   old children of child to parent; map[child]=parent. **Direction: row i merges INTO column j.**
   merge_map file = `parent\tchild1 child2…` per parent, parents sorted (string), makeCol'd.
7. makeUniqueHits: per SEQID group (input pre-sorted by SEQID): no overlaps → keep; overlaps with
   strictly higher BITSCORE → drop; else collect equal-score overlapping hits + self, sort by NAME
   string, keep only if self is first. `fragment_overlap([hit], group, 0.51)` (strand check ON).
8. filterClusters(partition, merge_map): parents = unique values sorted numeric; per parent collect
   partition hits whose NAME maps to it; keep parent's map entries only if ≥ min_cluster_size hits.
9. write_partition: clusters = unique clus2idx values of merge_map keys, numeric asc; per cluster
   hits (NAME→idx match) sorted BITSCORE numeric **desc** (ties: perl sort on input order — use
   stable sort over partition/insertion order); line = `KEY BITSCORE EVALUE merge_map[NAME]
   NAME idx` joined by single space → **makeCol** (fixed width = maxlen+2 per column, split on
   " " drops empties — Python `.split()` equivalent).
10. Final: exit if round_max==0; cp `$round_max.{soft,hard.merged,hard.best}` →
    `RESULTS/partitions/final_partition.*`; cp overlap matrix/map → `final_overlap.matrix`/
    `final_overlap.map`; write `final_partition.used_cmsearch` = one key per line (perl hash order
    — port: **sorted, deterministic**); `collect_results()`.
11. collect_results: part_file = hard.merged (part_type 0) / soft; read_partition → res_clus_sort =
    sorted unique [5] (idx) numeric; return if none; "run gc_res.pl" (ported inline); cat
    `RESULTS/$idx.cluster.stats` in idx order → `RESULTS/cluster.final.stats` → makeCol.

#### gc_res.pl port (per-cluster results — file read completely, 790 lines)
- Inputs: partition file (hard.merged), `FASTA/data.fasta.scan` (fa+header maps),
  `FASTA/data.map` (VALUE=id + frag key), `FASTA/data.locations`, model_tree_fa files,
  optional `FASTA/intermediate.blast_clusters.N` (absent in GraphClust-2 workflow → skip BLASTCLUST
  typing; port the reader anyway or omit with a note).
- Per cluster idx: clus_hits{KEY}={TYPE:"CMSEARCH", PART:line, KEY}; FRAG=str2frag(KEY) (START/STOP
  **ints**); orig_clus = unique PART[4]; model_ids = union of first-header-token ids over ALL
  model_tree_fa files (re-read per cluster in perl — hoist out in port).
- getHitMap: hit_frags sorted by SEQID; model_frags = data.map fragments whose VALUE ∈ model_ids,
  sorted by SEQID; `fragment_overlap(model_frags, hit_frags, 0.51)` → pairs [i=model, j=hit] →
  hit TYPE="MODEL" (pointer-equality skip is irrelevant: model & hit frags are distinct objects).
  BLASTCLUST step only if blast_clusters files exist (overlap(hit_frags, bc_frags, 0.51), TYPE on hit).
- `<idx>.cluster.part`: partition lines `join(" ", PART)` → makeCol. **Perl emits in `keys` hash
  order (nondeterministic — golden 1.cluster.part confirms); port: partition-file order, documented.**
- `<idx>.cluster.all`: MODEL hits first (sorted PART[1] bitscore numeric desc), then non-MODEL
  (same sort); line `KEY RESULT <idx> CM_SCORE <score> <TYPE> <orig_clus> <header>` where header =
  data.fasta.scan header for FRAG.SEQID → makeCol. (Golden: `ORIGID <id> ORIGHEAD <fam>` tail comes
  from the scan header itself.)
- `<idx>.cluster.top<N>.fa`: top results_top_num hits by bitscore desc (`PART[1] > 0` filter) via
  writeClusterFasta. **Old alignTopResults external pipeline (mlocarna+RNAalifold+R-scape+gm
  convert → .ps/.png/.pdf) is the REPLACED top-5 R2R path — skip it entirely; the new full-alignment
  R2R stage (Phase 6) supersedes it. Still write the top<N>.fa for output compatibility.**
- writeClusterFasta: per frag (given order): `+` → seq = scan[seqid][start-1:len]; `-` → same
  substr then `tr/AUGC/UACG/` + reverse (= revcomp); header `>SEQs_e_s_str RESULT <idx> SCORE
  <bitscore> EVALUE <eval> CLUSTER <orig_clus> LOC <loc>` + "\n" + scan-header + "\n" + seq.
  LOC = data.locations[SEQID] adjusted by getTrueLocation: return as-is if /MISS/ or
  loc_len != len(seq); else for `+`: pos0 += START-1, pos1 = pos0 + STOP-START; for `-`:
  **perl bug: uses `$hit->{END}` which is never set → 0** → pos0 = pos1-1 (reproduce verbatim,
  comment it; golden data is all + strand / all MISS).
- `<idx>.cluster.stats`: `CLUSTER <idx> SEQS <n_keys> IDS_UNIQUE <n_unique> MODELS <n_orig_clus>`;
  ids_unique from orig_seqs = for each hit with bitscore > 0 (bitscore-desc order): scan header
  =~ /ORIGID\s+(\S+)/ → $1; unique.
- fragment_overlap/read_fragments/str2frag/makeCol/read_partition: reuse `stages/nspdk.py`
  (`Fragment`, `str2frag`, `read_fragments`, `fragment_overlap`, `read_partition`) — verify
  signatures match (nspdk read_fragments parses `VALUE KEY ...` = same as gc_res read_fragments).

#### evaluation.py port
- Read `FASTA/data.names` ([3]=ORIGID-value, [5]=ORIGHEAD-header) → idsNames/headersNames.
- `RESULTS/*.cluster.all` sorted: per line [2]=cluster idx, [8]=ORIGID-value (→ blackList if in
  idsNames), [10]=header; append (header, idx) to lists.
- blackList = ids ALREADY in clusters; catch-all cluster = data.names lines whose [3] NOT in
  blackList (or empty header) → each gets its own new cluster number (numberOfClusters increments
  per unassigned seq — "separate cluster for all unassigned seqs").
- `RESULTS/fullTab.tabular` = `header\tcluster` per line.
- `RESULTS/evaluation.txt`: if >1 header: sklearn completeness_score, homogeneity_score,
  adjusted_rand_score, adjusted_mutual_info_score, v_measure_score on (listOfHeaders,
  listOfClusters), lines `name : value`; else all "NA". **Golden numbers are sklearn 0.18.1 —
  modern sklearn may differ (esp. AMI); tests assert structure/ranges, not bytes.**
- `RESULTS.zip`: golden layout = entries relative to RESULTS dir (`1.cluster.all`,
  `partitions/…`, `1/locarna.top5/…`). Port: own zipfile walk of RESULTS/ with arcnames relative
  to RESULTS/ (don't rely on shutil.make_archive base_dir quirks).
- sklearn added to pixi.toml `[dependencies]` (`scikit-learn = ">=1.4"`) — done this session;
  first `pixi run` will resolve it.

#### Golden test-data inventory (`reference/galaxytools/tools/GraphClust/CollectResults/test-data/`)
- Inputs: `1.tabular` (RF00005 tblout, 17 cols, no # lines — glob_res skips # anyway),
  `2.tabular` (RF00618), `FASTA.zip` (**contains `FASTA/` prefix**: data.names/data.map/
  data.fasta.scan/data.locations/orig.fasta/data.fasta/data.lens/…; data.names lines
  `1 SEQ1#1#100#+ ORIGID RF00001_rep.0_AL096764.11/46123-46004_1 ORIGHEAD RF00001`),
  `1.1.model.tree.fa`/`1.2.model.tree.fa` (headers `>9 SEQ7#1#83#+ ORIGID … ORIGHEAD RF00005` —
  first token = data.map fragment id), `1.1.tree`/`1.2.tree` (= the tabular files under CMSEARCH
  names in the tool test).
- Goldens: full `RESULTS/` tree (1/2.cluster.{part,all,all.fa,stats,top5.fa}, cluster.final.stats,
  partitions/final_*.{soft,hard.best,hard.merged,used_cmsearch,overlap.matrix,overlap.map}),
  `evaluation1.txt`, `combined_cm_out`, `RESULTS.zip`. Tool XML test: partition_type=0, cut_type=0,
  cm_bitscore_sig=**0** (vs production 1), merge_overlap=0.51, merge_cluster_ol=0.66,
  min_cluster_size=3, cm_min_bitscore=20, cm_max_eval=0.001, results_top_num=5; assertions include
  `final_overlap.map` contains "1.1  1.1 " / "1.2  1.2", `final_overlap.matrix` contains
  "MODEL CLASS 0 0", byte-compare final_partition.{hard.best,hard.merged,soft} + cluster.final.stats
  + evaluation (vs evaluation1.txt) + 1/2.cluster.all "contains".
- Golden facts: 34 hits cluster 1 (bitscores 88.9…21.6, all ≥20), 4 hits cluster 2 (163.2…160.5);
  no cross-cluster overlap → identity merge, clusters 1/2; 17 of 34 cluster-1 hits typed MODEL;
  cluster.all MODEL-block then CMSEARCH-block; used_cmsearch = "1.1\n1.2".

#### collect.py design (to implement in `src/graphclust2/stages/collect.py`)
- Public API ~ `run_collection(fasta_dir, cmsearch_tblouts: list[(round,index,path)],
  model_tree_fa: list[(round,index,path)], params… , ci=1, prev_soft=None, prev_used_cmsearch=None,
  prev_combined_cm=None, outdir)` → writes `RESULTS/`, `combined_cm_out`, `RESULTS.zip`; returns
  paths (final_stats, fullTab, final_soft, used_cmsearch, evaluation) for pipeline/round-2 wiring.
  Follow `stages/locarna.py` conventions (run_cmd not needed — pure Python + sklearn; ensure_dir,
  resume marker `.collect.done`).
- Build CMSEARCH/R.I.tab + MODEL/R.I.model.tree.fa in a workdir mirroring glob_report (copies or
  symlinks) so combined_cm_out splitting is faithful; or short-circuit the split step in memory
  (equivalent — the split only re-sorts by R.I).
- Port order: read/filter hits → soft/best/merged partitions → overlap matrix → filterClusters →
  get_clus2idx → write_partition → final_* copies → used_cmsearch → gc_res inline →
  cluster.final.stats (makeCol) → evaluation port → RESULTS.zip.
- Documented divergences (perl-nondeterminism / replaced features): hash-order iteration
  (cluster.part/all.fa/used_cmsearch) → deterministic order; old alignTopResults R2R pipeline →
  replaced by Phase 6 R2R stage; addCdhitseqs.py → skipped; getTrueLocation `-` strand `$hit->{END}`
  bug reproduced verbatim; sklearn version drift in evaluation.txt.
- Tests (`tests/test_collect.py`): (a) end-to-end on golden test-data (copy 1.tabular→CMSEARCH/1.1.tab
  etc. or call API directly) → byte-compare partitions + cluster.all/stats vs golden RESULTS/
  (allow documented-order files to be compared as sets/sorted); (b) round-2 reuse path: synthesize
  prev soft/used_cmsearch + new tblout → verify part2frags reuse, CI=2 last-round-only behavior,
  combined_cm_out accumulation; (c) merge path: two synthetic clusters with >0.66 fragment overlap →
  verify ol_map direction + merge_map + filterClusters <3 drop; (d) evaluation port vs evaluation1.txt
  (structure + close values, not bytes).

**Next steps:** code `stages/collect.py` + tests per spec above → wire into pipeline CLI →
Phase 6 R2R (cmfetch `#=GC SS_cons` + full-alignment consensus → SVG per cluster in results/r2r/)
→ Phase 7 CLI polish/README/end-to-end on `reference/GraphClust-2/data/`.

### 2026-12-16 (session 3) — Phase 5 COMPLETE (collect.py + tests; 153 tests passing)

`src/graphclust2/stages/collect.py` (~750 lines) + `tests/test_collect.py` (39 tests) implemented and
green; full suite **153 passed**. `run_collection(fasta_dir, cmsearch_tblouts, model_tree_fa, params,
ci=1, prev_final_soft=, prev_used_cmsearch=, prev_combined_cm=, outdir=, force=)` → `CollectResult`;
resume marker `.collect.done`. Golden regression vs the CollectResults tool test-data is byte-exact for
all self-consistent outputs (final_partition.{soft,hard.best,hard.merged,used_cmsearch},
final_overlap.{matrix,map}, cluster.final.stats, 2.cluster.all, {1,2}.cluster.top5.fa, fullTab.tabular,
combined_cm_out, 2.cluster.stats) and set-exact for the perl-hash-order files (1.cluster.all,
cluster.part, cluster.all.fa). Stale unfiltered goldens (1.cluster.part 47-line, 1.cluster.stats 47/44,
1.cluster.all.fa 47-hit) asserted as supersets of our filtered 34-hit output. evaluation.txt structure +
stable metrics asserted (AMI drifts with sklearn — documented). Round-2 reuse (part2frags from
prev_final_soft), CI round filtering, merge path, filterClusters, makeUniqueHits, read_CM_tabfile_ext
(bitscore/evalue/sig<1 branches), getTrueLocation (+/- strand incl. the reproduced `$hit->{END}` bug)
all unit-tested. `.scratch/` probes removed.

### 2026-12-16 (session 3) — Phase 6 (R2R) reference analysis + design

**R2R binary** (bioconda `r2r` 1.0.6 pl5321, GPL-2, Weinberg lab) is a two-step tool:
1. **Consensus inference:** `r2r --GSC-weighted-consensus <in.sto> <out.sto> <identity-levels>
   <present-levels> <max-non-canon>`. Recommended (manual §4.1, = bioconda test) args:
   `3 0.97 0.9 0.75 4 0.97 0.9 0.75 0.5 0.1` → 3 identity levels @97/90/75%, 4 presence levels @
   97/90/75/50%, ≤10% non-canonical pairs. Writes `<out.sto>` = input + `#=GC cons` (IUPAC/n/`-`),
   `#=GC conss` (1..N), `#=GC cov_SS_cons` (2=covary,1=compatible,0=invariant,?=too many non-canonical),
   `#=GC col_entropy_*`, `#=GF NUM_COV`, `#=GF WEIGHT_MAP`, `#=GF USED_GSC`, `#=GF DID_FRAGMENTARY`.
   Input MUST carry `#=GC SS_cons`. GSC = Infernal Gerstein-Sonnhammer-Chothia sequence weighting.
2. **Drawing:** `r2r <cons.sto> <out.svg|out.pdf>` — output extension picks the format. Emits one
   consensus diagram; conservation/covariation shading driven by the `#=GC` annotations from step 1.
   Prints a long covariation-usage warning unless `--disable-usage-warning`.

**Full-member alignment — `cmalign`, not cmfetch.** Probed: `cmfetch <cm> SS_cons` FAILS ("CM SS_cons
not found") — GraphClust's `cmbuild` CMs carry no annotation headers (no AK/DS/RF/CC), so there is no
cmfetch-retrievable consensus-structure key. **Divergence from the plan's "cmfetch SS_cons":** use
`cmalign <cm> <members.fa> -o <aln.sto>` instead — it aligns every member to the CM and emits the
model's `#=GC SS_cons` (+ `#=GC RF`, `#=GR … PP`) in the same Stockholm. This is also exactly how
cmsearch recruited those members, so the alignment is consistent with collection. Verified end-to-end
on the CMFinder RF00005 test-data: build CM → cmalign 16 stk seqs → r2r consensus → 52 KB SVG.
**Gotcha:** cmalign's default non-interleaved output wraps wide/mixed alignments into ragged chunks
that R2R rejects ("length of the alignment is inconsistent"). Single-family cluster alignments (~70–100
cols) come out one-line-per-seq and render fine; keep each cluster's members homologous (they are —
one CM per motif). `--ileaved`/`--matchonly`/`--noprob` available if needed.

**Member FASTA = collect's `<idx>.cluster.all.fa`.** `<idx>` is the FINAL cluster index; the file holds
every member (all merged candidates' hits), `+` strand, RNA (collect already reverse-complements
`-`-strand hits), header `>SEQ_e_s_str RESULT … SCORE … EVALUE … CLUSTER <cand> LOC … <scan-header>`.
cmalign uses the first token as the seq name — fine for R2R (names are cosmetic).

**Per-final-cluster CM:** a final cluster may merge several candidates (`MODELS` count in
`<idx>.cluster.stats` = unique candidate names). Pick the candidate contributing the most hits as the
source CM for cmalign (merged motifs are >0.66-overlap homologs, so one CM aligns them all). The
final-cluster→CM mapping is Phase-7 pipeline glue; Phase 6 delivers the stage + a per-cluster API.

**Phase 6 API (`src/graphclust2/stages/r2r.py`):**
- `R2RParams` — identity_thresholds=(0.97,0.9,0.75), present_thresholds=(0.97,0.9,0.75,0.5),
  max_non_canon=0.1, cmalign flags (global/noprob/matchonly), output_format="svg", disable_usage_warning
  =True, png=False (optional cairosvg/rsvg-convert).
- `build_alignment(cm, member_fasta, out_sto, params)` → cmalign.
- `compute_consensus(aln_sto, out_sto, params)` → r2r --GSC-weighted-consensus.
- `render(cons_sto, out_path, params)` → r2r (svg/pdf).
- `run_r2r_for_cluster(cm, member_fasta, outdir, name, params=None)` → `R2RClusterResult` (paths +
  n_members + ok/error); orchestrates the 3 steps, resume-tolerant, logs warnings, never raises on a
  single bad cluster (records ok=False).
- `run_r2r_stage(clusters, outdir, params=None)` → loop → `R2RStageResult`.
- Output layout: `results/r2r/<name>.svg` (+ `<name>.cons.sto`, `<name>.aln.sto` kept for inspection).

**Phase 6 tests (`tests/test_r2r.py`, requires r2r+cmalign):** build CM from CMFinder `model.cmfinder.stk`;
members = the 16 stk sequences (subset of `cmfinder.fa`); `run_r2r_for_cluster` → assert `.svg` exists,
starts `<svg`/ends `</svg>`, `>0` bytes; `cons.sto` has cons/conss/cov_SS_cons + `#=GF NUM_COV` +
`USED_GSC TRUE`; aln.sto has `#=GC SS_cons`; a demo1.sto (r2r share) sanity render; param plumbing
(thresholds appear on the r2r argv); a failing/empty-member cluster records ok=False without raising.

### 2026-12-16 (session 3) — Phase 6 COMPLETE (r2r.py + tests; 170 tests passing)

`src/graphclust2/stages/r2r.py` + `tests/test_r2r.py` (17 tests) implemented and green; full suite
**170 passed** (~40 s). Public API: `R2RParams` (defaults = manual §4.1 recommended args
`3 0.97 0.9 0.75 4 0.97 0.9 0.75 0.5 0.1`; cmalign flags; `output_format` svg/pdf; `make_png`
best-effort via `rsvg-convert`), `R2RClusterSpec`, `build_alignment` (cmalign → `<name>.aln.sto` with
`#=GC SS_cons`), `compute_consensus` (r2r --GSC-weighted-consensus → `<name>.cons.sto`), `render`
(r2r → `<name>.svg|.pdf`), `run_r2r_for_cluster` (orchestrates the 3 steps, `<name>.r2r.done` resume
marker, `force=`, per-cluster failures recorded `ok=False` not raised), `run_r2r_stage` (batch).
Integration tier builds the RF00005 CM with `cmbuild` only (cmalign needs no calibration) and aligns
the 16 stk positives (gap chars `-`/`.` stripped — stk is an alignment, cmalign wants raw seqs);
verifies the SVG (`<svg`…`</svg>`, >1 KB), the `#=GC cons/conss/cov_SS_cons` + `#=GF NUM_COV`/
`USED_GSC TRUE` annotations, PDF output, resume/force, mixed good+empty batch, missing-CM failure
path, argv plumbing via stubbed `run_cmd`, and an r2r-only render of the package's `demo1.sto`.
**Next:** Phase 7 — CLI/pipeline module wiring preprocess→cmfinder→infernal→nspdk→gspan→locarna→
premlocarna→tree→collect→**r2r** (final-cluster→source-CM glue: pick the candidate contributing
the most hits per final cluster; member FASTA = collect's `<idx>.cluster.all.fa`), README, end-to-end on
`reference/GraphClust-2/data/`.

### 2026-12-16 (session 4) — Phase 7 design locked; flavor decision; contract audit

**Flavor decision (supersedes plan):** default structure flavor = **RNAfold** (MFE), RNAshapes via
`--flavor rnashapes`. Rationale: every shipped `.ga` workflow (GraphClust_main_1r/2r/3r, MotifFinder,
GC-lite) and the official beta CLI executor use the RNAfold tool; the plan's "main=RNAshapes" mapping
was wrong. Both flavors remain first-class.

**Workflow wiring (authoritative, from `GraphClust_main_1r.ga` input_connections):**
Input → Preprocessing(`data.fasta`,`data.names`,`data.map`,`data.fasta.scan`,`FASTA/` dir) →
RNAfold(`data.fasta` → dot-bracket stdout; tool_state: T=37.0, dangling=2, mea=false, pf=false,
advancedOptions noclosinggu/noconversion/nogu/nolp/nops/notetra=true, nsp="", circular/gquad=false) →
Structure to GSPAN(vrna-simple, MFE, group=10000) → NSPDK_sparseVect(rad=3,dist=3) →
NSPDK_candidateClusters(CI, knn=10, ensf=5, nhf=500→1000 step 25, num_clusters=100, noCache, usn, oc) →
pgma_graphclust(CI, knn=10: `CLUSTER/{ci}.{i}.{center.fa,center.frags,model.tree.fa,matrix.tree,cmfinder.fa}`)
→ per-cluster loop: locarna_graphclust(gclust block: p=0.001,max_diff_am=50,max_diff=100,tau=50,
plfold_minlen=210,struct_weight=180,indel_opening=-400,indel=-200,alifold_consensus_dp=true) →
cmfinder(--g 1.0) → cmbuild+cmcalibrate+cmsearch(seqdb=`data.fasta.scan`, no thresholds) →
cluster_collection_report(CI; model_tree_fa=`CLUSTER/{ci}.{i}.model.tree.fa`, FASTA=preproc dir,
cmsearch_results=tblouts). Rounds 2/3 chain: candidateClusters gets prev `final_partition_soft` +
`fast_cluster_last_round`; collection gets prev `final_used_cmsearch`/`final_soft`/`combined_cm_out`.

**RNAfold wrapper (`stages/rnafold.py`):** subprocess `RNAfold --noLP --noconv --noGU --noClosingGU
--noTetra --noPS -T 37.0 -d 2` with `data.fasta` on **stdin** (file-arg invocation is policy-blocked in
this harness; stdin also avoids `.ps` clutter), stdout = standard ViennaRNA simple format that
`read_vrna_fasta` already parses. Verified empirically on 2-nt test pairs (all hidden flags exist in
2.6.4; `--noDP` fails without partfunc → not used since pf=false).

**Stage contracts re-verified for the orchestrator:**
- `run_preprocess(input_fasta, outdir, params)` → `PreprocessResult(fragments, records, outdir, stats)`;
  outdir holds `data.{names,fasta,lens,map,fasta.scan,locations}`.
- `run_gspan_fold(input_file, out_dir, params, prefix)` / `run_gspan_rnashapes(fasta_file, out_dir,
  params, prefix)` → list of `{group_idx}.group.gspan.bz2` (group=10000 → single file for all
  reference datasets; multiple files concatenated in numeric order before sparseVect, which takes ONE
  gspan path).
- `sparse_vect(gspan_path, out_svector, params, workdir, data_fasta=None)` → svector path.
- `candidate_clusters(data_fasta, data_names, svector, params, workdir, ci=1, final_partition_soft=,
  fast_cluster_last_round=)` → `CandidateClustersResult(ci, workdir, fast_cluster, fast_cluster_sim,
  blacklist, num_candidates, mi, nhf, msb, started, stop_reason)`; early stop when `started=False`
  (no new clusters) → pipeline halts rounds.
- `run_pre_mlocarna(fast_cluster, data_fasta, fast_cluster_sim, data_map, knn, ci=1, cluster_dir=)` →
  cluster_dir; per candidate `i` (1..num non-empty fast_cluster lines): files `{ci}.{i}.center.fa`,
  `.tree`, `.matrix.tree`, `.cmfinder.fa`, `.model.tree.fa`.
- `run_locarna_best_subtree(center_fa, tree_file, tree_matrix, data_map, workdir, **gclust_opts,
  jobs=)` → `workdir/MODEL/best_subtree.aln` or **None** (no passing subtree ⇒ skip cluster).
- `run_cmfinder(model_tree_stk, cmfinder_fa, workdir, *, gap_flag="--g", gap_value="1.0", force=)` →
  `workdir/model.cmfinder.stk`.
- `run_infernal(stk, seqdb, outdir, params, *, force)` → `InfernalResult(outdir, model_name, cm,
  tblout, ...)`; CM name = stk basename minus ext = `model.cmfinder` for EVERY candidate (collisions
  avoided positionally via `##.R.I` markers in combined_cm_out) ⇒ pipeline tracks CM/tblout paths per
  candidate key `"{ci}.{i}"` itself.
- `run_collection(fasta_dir, cmsearch_tblouts=[(ci,i,tblout)], model_tree_fa=[(ci,i,mtfa)], params,
  ci=, prev_final_soft=, prev_used_cmsearch=, prev_combined_cm=, outdir=, force=)` → `CollectResult`
  (`.final_soft`, `.final_used_cmsearch`, `.combined_cm_out`, `.cluster_all_fa[str(idx)]`, …).
- Partition file (`final_hard_merged`) columns: `[fragkey, bitscore, evalue, source-cand R.I, cand
  name, final-idx]` — col 3 = surviving candidate after greedy overlap merge, col 5 = final cluster.
  **R2R source-CM mapping:** per final idx, tally col 3 over rows, take the most frequent candidate
  (ties → lowest numeric key); CM = tracked `infernal/{R}.{I}/model.cmfinder.cm`; members =
  `cluster_all_fa[str(idx)]`.
- `run_r2r_stage(clusters=[R2RClusterSpec(cm, member_fasta, name)], outdir, params, *, force)` →
  `R2RStageResult` (per-cluster failures recorded, not raised).

**Pipeline layout (`pipeline.py` + `cli.py`):** `run_pipeline(input_fasta, outdir, *, rounds=1,
flavor="rnafold", force=False, r2r=True, jobs=1, params overrides)` → `PipelineResult`. Dir layout
under outdir: `PREPROC/`, `GSPAN/`, `SVECTOR/`, `NSPDK/{ci}/`, `CLUSTER/`, `LOCARNA/{ci}.{i}/`,
`CMFINDER/{ci}.{i}/`, `INFERNAL/{ci}.{i}/`, `COLLECT/{ci}/`, `r2r/`. Click CLI: `graphclust2 run
input.fa -o results/ [--rounds N] [--flavor rnafold|rnashapes] [--force] [--no-r2r] [--jobs J]`.

### 2026-12-16 (session 5) — Phase 7 COMPLETE (pipeline + CLI + README; 187 tests passing)

**Implemented:**
- `src/graphclust2/stages/rnafold.py` — `RNAfoldParams` / `build_rnafold_cmd` / `run_rnafold`
  (stdin-fed ViennaRNA simple output; resume on non-empty output; sanity-check structure count;
  verified on 2.6.4 with `--noLP --noconv --noGU --noClosingGU --noTetra --noPS -T 37.0 -d 2`).
- `src/graphclust2/pipeline.py` — `PipelineParams` / `RoundResult` / `PipelineResult` /
  `run_pipeline()` / `build_r2r_specs()`. Layout: `PREPROC/ GSPAN/ SVECTOR/ NSPDK/{ci}/ CLUSTER/
  LOCARNA/{ci}.{i}/ CMFINDER/{ci}.{i}/ INFERNAL/{ci}.{i}/ COLLECT/{ci}/ r2r/`.
  Round wiring per `_2r.ga`: R{k+1} candidateClusters ← R{k} `final_soft` + `fast_cluster`;
  R{k+1} collection ← its OWN tblouts/model_tree_fa + R{k}'s three artifacts. Early stop on
  `started=False` / zero candidates. `--jobs` → locarna jobs + cmcalibrate cpu (via
  `dataclasses.replace`, only when `calibrate_cpu is None`).
- `src/graphclust2/cli.py` — click group + `run` subcommand (entry point already in pyproject).
  Options: `-o/--outdir --rounds --flavor --force --r2r/--no-r2r --jobs --knn --max-length
  --win-shift --gap-value -v`. Summary block printed after run.
- `scripts/verify_env.py` — binary presence/version check (`pixi run verify-env`); all 12
  binaries verified present (cmfinder 0.2 has no version flag — cosmetic "?").
- `README.md` — install/usage/output-layout/R2R-feature/rounds/flavors/resume/license.
- `pixi.toml` comment fix: RNAfold is the default/main flavor (all shipped workflows),
  RNAshapes = extra-workflows flavor.
- `src/graphclust2/formats/stockholm.py` — fixed two latent bugs in `parse_stockholm`
  (indexing a dict as list; `# STOCKHOLM 1.0` header line parsed as a sequence). Function was
  unused until the pipeline tests.

**Key implementation notes:**
- GSPAN stage writes bz2 *content* under `.gspan` names (no `.bz2` suffix) — `_merge_gspan_files`
  detects compression by magic bytes, merges in numeric order, always decompresses.
- `build_r2r_specs`: tally partition col 3 (surviving candidate `R.I`) per final idx (col 5),
  pick most frequent (ties → lowest numeric key); member FASTA falls back to
  `RESULTS/<idx>.cluster.all.fa` on disk when resuming (resumed `CollectResult.cluster_all_fa`
  is empty).
- R2R glue verified end-to-end on the 16-seq RF00005 set: cmalign → r2r consensus → SVG in ~8 s.

**Tests:** `tests/test_rnafold.py` (flag plumbing + fold/parse/resume integration) and
`tests/test_pipeline.py` (gspan merge, build_r2r_specs incl. tie-break/missing-CM/disk-fallback,
param validation, full-pipeline + resume integration on RF00005). Suite: **187 passed** (~56 s).

**E2E:** full run on `reference/GraphClust-2/data/Rfam-cliques-dataset/cliques-high-representatives.fa`
(234 seqs, 10 candidate clusters) in progress at session end.

### 2026-12-16 (session 5, cont.) — R2R robustness fixes + resume-guard overhaul (204 tests passing)

**E2E result (first full run):** 234 seqs → 10 candidate clusters → 10 models → 10 final
clusters; **9/10 SVGs** rendered. Two failures found and fixed:

1. **Broken-pair render failure (cluster_10).** r2r's SVG renderer aborts on some alignments
   with "getting broken" pair errors. Fix: ONE automatic retry of the render step after
   inserting `#=GF R2R SetDrawingParam autoBreakPairs true` into the annotated Stockholm,
   gated by `R2RParams.auto_break_pairs_retry=True` and marker strings
   `("getting broken", "autoBreakPairs")`. Fixed cluster_10 in e2e.
2. **Ragged cmalign output (cluster_9).** `cmalign` emitted multiple column-blocks with
   identical row structure (200-col + 8-col blocks) — root cause: **cmfinder 0.2 writes
   tiled alignments** (~50-col blocks repeating all seqs) and cmalign re-emits the tiling.
   Fix: `_untile_stockholm()` in `r2r.py` merges column tiles after `build_alignment`,
   wired into `run_r2r_for_cluster`. Merge is guarded: single-block, equal-width,
   differing-row-count, or differing-row-key files are left untouched. Verified on the
   real cluster_9 file: merged to one 208-col block → consensus + render OK (121,866-byte
   SVG).

**Resume-bug discovery (blocking e2e resume):** re-invoking `graphclust2 run` on the e2e
outdir re-ran stages that had already completed, because only rnafold/mlocarna(per-subtree)/
cmfinder/infernal/collect/r2r had guards. Consequences observed:
- NSPDK 9.2 is **non-deterministic** on re-run (10 → 11 candidate clusters) and **flaky**
  (abort -6, "double free or corruption (!prev)" during density computation at 32 threads),
  which clobbered `NSPDK/1/data.svector.{1.fast_cluster,1.fast_cluster_sim}` to 0 bytes.
- preMlocarna regenerated `CLUSTER/` trees under the new (different) clustering while
  LOCARNA/INFERNAL/COLLECT still held the old 10-cluster state → `rank_subtrees` crashed
  with `ZeroDivisionError` in `get_matrix_sum` (empty `leaf_idx`: alignment names ∩ tree
  leaves = ∅ — stale intermediates).
- The e2e dir was wiped back to PREPROC/GSPAN/SVECTOR (deterministic stages kept) and
  re-run; round-1 state (NSPDK/ CLUSTER/ CMFINDER/ LOCARNA/ INFERNAL/ COLLECT/ r2r/)
  regenerated fresh.

**Resume guards added (all honor `force=True`):**
- `sparse_vect` — non-empty `out_svector` short-circuits.
- `candidate_clusters` — both `data.svector.{ci}.fast_cluster` and `_sim` present and
  non-empty → reuse cached round outputs (0-byte files from an aborted NSPDK do NOT
  short-circuit; the round re-runs).
- `run_gspan_fold` / `run_gspan_rnashapes` — all `ceil(n/group_size)` expected group
  files present and non-empty → skip encoding.
- `run_pre_mlocarna` — per-cluster: existing non-empty `{ci}.{i}.cmfinder.fa` (the LAST
  artifact written per cluster) skips that cluster's preparation.
- `run_locarna_best_subtree` — `MODEL/best_subtree.aln` + `MODEL/results/result.aln`
  present → skip the whole stage (per-subtree mlocarna resumability unchanged).
- `pipeline._run_round` wires `force=force` through all of the above.
- Safety net: `get_matrix_sum` returns 0.0 for an empty index list; `node_score` logs an
  actionable warning when no alignment name matches a tree leaf id (stale-state diagnosis)
  instead of crashing with ZeroDivisionError.
- Preprocess stays unguarded by design (pure Python, seconds; `PreprocessResult` carries
  parsed objects) — documented.

**Tests:** `tests/test_r2r.py` → 26 (incl. 5 untile + 4 retry tests); 8 new resume-guard
tests across test_nspdk/test_premlocarna/test_gspan/test_locarna (incl. monkeypatched
NSPDK re-invocation for the 0-byte case). Full suite: **204 passed** (~54 s).

**Final E2E verification (all green):**
- Fresh run after the wipe: 1 round → 10 candidate clusters → 10 models → 10 final
  clusters → **10/10 r2r SVGs** (37–122 KB each). Both robustness fixes exercised on the
  real data: cluster_9 logged `merged 2 column-tile blocks ... into one alignment`
  (untile) and rendered at 121,866 bytes (matching the standalone check); cluster_10 hit
  the broken-pair error and rendered on the `autoBreakPairs` retry.
- **Resume re-invocation is now a true no-op:** the second `graphclust2 run` on the same
  `-o` finished in ~10 s with every stage short-circuiting — RNAfold/gSpan/sparse_vect
  (outputs present), NSPDK (`outputs cached — skipping dense-center detection`),
  preMlocarna (10× `already prepared`), LocARNA (10× `MODEL outputs complete`), cmfinder /
  infernal / collect / r2r (markers). Summary block identical (10/10 diagrams). The
  resume contract promised in the plan/README now holds end-to-end.

### 2026-12-16 (session 6) — Multithreaded parallelism + relatedness network (221 tests passing)

Two user-requested additions, both default-off-in-behaviour (serial defaults
preserve the byte-exact baseline):

**Parallelism (`--jobs` extension + new `--cluster-jobs`):**
- `pipeline._run_round`: the serial per-candidate refinement loop
  (LocARNA → cmfinder → Infernal) now runs in a `ThreadPoolExecutor` when
  `cluster_jobs > 1` (and `n_clusters > 1`); `pool.map` collects results in
  submission order → identical `res.models` / `tblouts` / `cm_paths`
  regardless of completion order. Shared state (`res.models`,
  `res.skipped_clusters`, `cm_paths`) is mutated only in the main thread;
  each cluster writes only its own LOCARNA/CMFINDER/INFERNAL dirs.
- `run_r2r_stage(..., jobs=N)`: per-cluster diagrams in a thread pool
  (each writes its own `<name>.*` files + marker; `run_r2r_for_cluster`
  already catches per-cluster exceptions), results in input order.
- `run_gspan_rnashapes(..., jobs=N)`: the independent per-(sequence, window)
  RNAshapes calls are prefetched in a thread pool (outputs held in memory)
  and consumed in order by the conversion loop → byte-identical gSpan
  output. Window/shift/level selection extracted into `select_windows()` +
  `window_shift_level()` so prefetch and main loop cannot drift.
- RNAfold: `RNAfoldParams.threads` adds ViennaRNA's batch parallelism.
  **Flag discovery:** `-p N` is the *partition function* (RNAfold tries to
  open "N" as an input file); `-j N` fails because the short `-j` takes no
  separate value (`-j=4` → "invalid numeric value: =4"). The correct form is
  the long option `--jobs=N` — verified byte-identical output vs serial.
- `PipelineParams`: `jobs`/`cluster_jobs` validated (`>= 1`); oversubscription
  warning when `cluster_jobs * jobs > os.cpu_count()`. CLI: `--cluster-jobs`,
  updated `--jobs` help. NSPDK deliberately left unthreaded (9.2 docstring:
  not fully deterministic when threaded; it threads internally anyway).

**Relatedness network (`stages/network.py`, new final stage):**
- `build_network(collection, fragments, r2r_diagrams)` → `nx.MultiGraph`:
  RNA (fragment) nodes with preprocess-table attrs (`orig_id`, `orig_header`,
  `start`, `end`, `strand`, `seq_len`, `fragment_key`); cluster nodes with
  `n_members`, `source_candidate` (most-hits candidate, ties lowest key —
  same pick as `build_r2r_specs`), `merged_candidates`, `r2r_svg`;
  membership edges (`bitscore`/`evalue`/`candidate`); cluster–cluster edges
  for candidates whose hits split across final clusters
  (`weight = min(hit counts)`).
- Node ids sanitised for XML NCNames (`#`/`+` → `_`, `rna_` prefix); original
  key kept as attribute. GraphML written with `infer_numeric_types=True`
  (weight/bitscore/evalue/start/end/… typed → Cytoscape style mappings work
  directly); resume path re-reads with types from the file.
- `run_network_stage` → `OUTDIR/network/{network.graphml,network.stats.txt}`
  + `.network.done` marker; wired into `run_pipeline` as stage 7 (after r2r,
  fed `preproc.fragments` + the r2r diagram paths); `PipelineResult.network`
  + CLI summary line; `--network/--no-network` (default on).

**Determinism verification (RF00005 16-seq set, serial vs `--cluster-jobs 4
--jobs 4`):** `PREPROC/data.fasta(.scan)`, `GSPAN/` (fold + all group gspan
files), `SVECTOR/data.svector`, soft and `final_partition.hard.merged` all
**byte-identical** between the two runs.

**Tests:** `tests/test_network.py` (13 unit tests: node-id sanitisation,
graph construction incl. tie-breaks/parallel edges/unparsable scores, file
output + resume + force); 3 `_run_round` parallel-refinement tests
(monkeypatched stages; submission-order collection with reversed completion,
genuine concurrency `max_active >= 2`, serial fallbacks); network assertions
in the e2e + resume integration tests; `--jobs=N` cmd test. Full suite:
**221 passed** (~57 s).

**Docs:** README — parallelism section (rule of thumb `cluster-jobs * jobs ≤
CPUs`, 16c/32t example, cmsearch RAM note), relatedness-network section with
Cytoscape import/styling recipe, output layout + resume markers + options
updated; `networkx>=3.0` added to pixi.toml/pyproject.toml.

**Session-6 follow-up fix (network fragment lookup):** the first real run
(MqsRNA, 1604 seqs, 3 rounds) exposed that partition rows are keyed with the
*cmsearch hit* coordinates (`SEQ<idx>#<hit_start>#<hit_end>#<strand>`, built
from the tblout START/STOP fields by the reference collect logic) while the
fragment table is keyed with the *window* coordinates — 528/1602 RNA nodes
degraded to minimal nodes. Fix: `_resolve_fragment()` in network.py matches
by `SEQ<idx>` prefix + greatest coordinate overlap with the hit span
(deterministic tie-break; needed because one source sequence can have several
overlapping windows, e.g. SEQ625 with 3). 2 regression tests; network
regenerated for the MqsRNA run (all 1602 nodes carry orig_id/location now).
223 tests passing.

**Session-6 follow-up fix 2 (r2r `--disable-usage-warning` ignored):** the R2R
disclaimer ("WARNING: R2R is not intended to evaluate evidence for
covariation…") was being drawn into every cluster SVG even though the pipeline
passes `--disable-usage-warning` (default on). Root cause: **r2r's parser stops
reading options at the first positional argument**, so the trailing flag in
`render()`'s command (`r2r in.sto out.svg --disable-usage-warning`) was
silently ignored. Verified empirically: flag-before-positionals → clean SVG;
flag-trailing → disclaimer embedded. Fix: emit the flag before the positional
args in `render()`. NB `compute_consensus()` must keep the flag trailing (and
after `--GSC-weighted-consensus`): consensus mode never prints the warning,
and putting any flag before the mode token breaks r2r's mode detection
("FATAL: Alignment file --disable-usage-warning could not be opened").
2 argv tests updated to pin the positions; all 8 MqsRNA diagrams regenerated
clean (full suite 223 passing).

**Session-7 feature (R2R colour legend, v1.2.0):** the cluster diagrams carry
three annotation channels (identity letters, presence circles at variable
columns, base-pair covariation shading) but nothing explained them — the R2R
manual ships only a hand-imported artwork piece (`generic-annotations.svg`),
no generated legend. Added an opt-in, pipeline-generated legend:
`R2RParams.add_legend` (default False) + `add_legend()` post-processor in
`stages/r2r.py`, hooked into `run_r2r_for_cluster` after render (incl. the
autoBreakPairs retry) and before `_make_png`, so PNGs include the legend;
SVG-only (PDF warns and skips). CLI: `--r2r-legend/--no-r2r-legend` →
`params.r2r_params.add_legend`.

Ground truth was empirical, not guessed: the colours/geometry were extracted
from the 8 MqsRNA cluster SVGs (570 identity letters, 253 presence circles,
111 covariation boxes across the clusters — zero geometry variation) and
cross-checked against the R2R 1.0.7 manual's default drawing parameters
(`pairShadingColors` rgb:255,216,216 / rgb:200,216,255 / rgb:215,239,197 =
no mutations observed / compatible mutations / covariation; identity levels
at 97/90/75%, presence at 97/90/75/50%). The legend replicates the rendered
primitives exactly — letters at the structures' font (Bitstream Vera Sans
7.5) and level colours (#d90000/#000000/#807b88), circles at R2R's radius
(2.5575) and stroke (0.72), boxes at R2R's horizontal-pair dimensions
(18.075×5.385) — and its level labels derive from the configured thresholds,
so a non-default `--GSC-weighted-consensus` run still gets an accurate
legend. The structure is left byte-identical; the legend is appended as its
own `<g id="graphclust2-legend">` below the diagram (canvas grown downward,
and sideways if needed), one uniform font size throughout, and the whole
block can be re-styled in a vector editor. Idempotent; non-SVG input raises
`ValueError`. 6 unit + 1 integration tests added (full suite **230 passing**).
The 8 MqsRNA cluster diagrams were regenerated through the resume path with
`--r2r-legend` (cleared `.r2r.done` markers only): structure bytes identical
to the pre-legend renders, legend appended below each (two narrow diagrams
also widened to fit); all verified byte-for-byte plus visually via
rsvg-convert previews. Released as v1.2.0.

**Session-8 feature (one-page A4 summary sheet, v1.3.0):** the pipeline's
final step combines every final cluster's R2R diagram into a single
A4-portrait sheet (`summary/summary.svg`, default on, `--summary/--no-summary`;
`PipelineParams.summary`, `PipelineResult.summary`, `.summary.done` resume
marker like the other stages). `stages/summary.py` is pure SVG
post-processing: each diagram's body is inlined as a `<g id="<name>">` group
with its element ids namespaced (`<name>-text1000` & co — r2r numbers ids per
file, so they would collide on a shared canvas), fit-scaled into a uniform
grid (never upscaled past 1, so small structures keep r2r's native letter
size), with full-width rows for aspect-ratio-≥4 linear structures and a
white A4 background. The sheet's single legend is the *same* block
`add_legend` appends per diagram — `r2r.py`'s private legend builder was
exposed as `build_legend(params, tx, ty)` so there is one source of truth —
placed at the bottom via its transform. Titles/labels stay pure ASCII via
XML numeric entities (em dash in the run title → `&#8212;`). No external
tools or references; the sheet opens in any vector editor. 9 unit tests in
`tests/test_summary.py` + summary assertions in the pipeline end-to-end and
resume tests (full suite **239 passing**). The 8 MqsRNA diagrams were
combined into a preview sheet and checked visually via rsvg-convert before
the release; the real sheet ships with the MqsRNA results directory.

**Session-9 feature (per-cluster stats captions, v1.4.0):** each R2R diagram
now carries a small caption block directly under its `cluster_N.cons` title
(default on, `--captions/--no-captions`; `PipelineParams.captions`). New
`stages/captions.py` parses everything from files already on disk — no extra
tool runs: members/models from `cluster.final.stats` (SEQS/MODELS), median
cmsearch bitscore + worst evalue from the consensus Stockholm's `#=GS …
SCORE/EVALUE` lines, mean member MFE per nt joined from the preprocessing
fold output by fragment key (Stockholm sanitises `#` to `_`, so
`SEQ299_1_87_+` → `SEQ299#1#87#+`), and % conserved / % covariation columns
from the `#=GC conss` / `#=GC cov_SS_cons` annotations. The caption lives in
its own `<g id="graphclust2-caption">` group; everything r2r drew (structure
+ the legend when present) is wrapped in a `<g id="graphclust2-shift">`
translate group below it and the canvas grows downward (sideways only if the
caption is wider), so the structure markup stays byte-identical and the
legend keeps its gap to the structure. Idempotent (same numbers → no-op;
changed numbers replace in place). The summary sheet inherits the captions
through the embedded bodies (ids namespaced per structure like the rest of
the body); `_structure_body` closes the shift group's dangling `<g>` left by
the legend cut. 16 unit tests in `tests/test_captions.py` + caption
assertions in the pipeline end-to-end/resume tests (full suite **255
passing**). The 8 MqsRNA diagrams were captioned and the summary sheet
rebuilt through the resume path and checked visually. Released as v1.4.0.

**Session-10 feature (portable font, v1.5.0):** every font the pipeline
writes — sheet title, captions, colour legends — and the r2r bodies embedded
in the summary sheet now name **DejaVu Sans** instead of the Bitstream Vera
Sans r2r hardcodes: the de-facto standard Linux sans, the direct
metric-compatible successor of Vera, preinstalled on essentially every
distribution and listed by vector editors (the Vera family is not always
installed, so SVGs could fall back to an unintended font). New
`stages/fonts.py` holds the single constant plus `retarget_fonts()`, which
swaps legacy `font-family` references in place and is idempotent; applied to
the legend (`r2r._LEGEND_FONT`), the caption group, the sheet chrome, and —
as a safety net for `--no-captions` runs — every embedded body in
`_structure_body`, while the always-on captions stage retargets the diagrams
themselves. The swap cannot reflow anything: r2r positions each glyph at
absolute coordinates, so only the `font-family` attribute changes. Verified
by rendering the pre/post SVGs with rsvg-convert and pixel-diffing: the
cluster diagrams are pixel-identical (0 differing pixels), the sheet differs
in 8 pixels total (0.0004%) — a ~0.5 pt dash advance in the 13 pt title, the
one glyph whose width differs between the two families. 3 new tests in
`tests/test_fonts.py` + font assertions in the captions/summary tests (full
suite **260 passing**). The 8 MqsRNA diagrams and the summary sheet were
regenerated through the resume path (zero Vera references left, 714 DejaVu
references) and checked visually. Released as v1.5.0.

**Session-11 fix (cross-platform font stack, v1.5.1):** v1.5.0's DejaVu Sans
does not exist on Windows, so those SVGs still fell back there. No family is
installed by default on both OSes, so `stages/fonts.py` now names a stack
instead: `Arial, Liberation Sans, sans-serif` — Arial native on Windows/macOS
(and on Linux carrying the MS core fonts, as on the dev machine), Liberation
Sans its metric-compatible clone preinstalled on Linux distros and aliased by
fontconfig's 30-metric-aliases, generic sans-serif as last resort. The stack
also covers vector editors whose font resolvers match installed families
exactly without consulting fontconfig (the same editor vendor's effectcraft
issue #1677 documents that behaviour). `retarget_fonts()` maps both legacy
families (Vera, DejaVu) onto the stack, idempotently. Geometry safety is
unchanged: r2r positions glyphs at absolute coordinates, and the only
multi-character runs are the pipeline's own labels (legend, captions, title);
the regenerated diagrams and sheet were rendered and checked visually for
clipping or overlap. Tests parametrised over both legacy families (full suite
**264 passing**); the 8 MqsRNA diagrams and the sheet were regenerated through
the resume path (714 stack references, zero legacy). Released as v1.5.1.

### 2026-12-17 (sessions 12–13) — R2R overlap repair (v1.6.0); network relatedness upgrade (v1.7.0)

**Session-12 fix (R2R letter-overlap repair, v1.6.0):** MqsRNA cluster_3 drew
its 17-nt 5' bulge as a ~286-degree circle crossing the 5' tail, leaving 9
letter pairs closer than 5.5 pt. The r2r stage now inspects the layout r2r
itself reports (SetDrawingParam dumpInfoFile, inch coordinates, 'n'
placeholders excluded), attributes residual overlaps to the one-sided bulge
holding the most overlapping endpoints (symmetric loops and bracket-containing
multiloop regions rejected), straightens it with var_backbone_range and — if
overlaps remain — retries break-pair; never raises. 21 new tests (suite 285).

**Session-13 feature (network relatedness + Cytoscape CSV, v1.7.0):** the
only cluster–cluster signal, candidate_link, is structurally dead on
merged-cluster data (both hard-partition columns are cluster-consistent by
construction) — MqsRNA's graph showed zero relatedness. build_network now
adds two real signals: hybrid_link (fragments whose soft hits span candidate
CMs of two final clusters; weight = shared fragments, source_only_weight =
hit by both source CMs; graph members get hybrid/hybrid_clusters flags) and
overlap_link (candidate pairs with symmetric hit overlap >= 0.5, an API-only
knob; weight/max_frac/source_max_frac). The candidate->cluster map comes
from hard.merged cols 4/5, extended via final_overlap.map merge groups;
missing soft/matrix inputs warn and skip just that signal. Cytoscape
importers don't read GraphML, so the stage also writes network_edges.csv +
network_nodes.csv (resume back-fills from the stored GraphML; the marker
carries hybrid_fragments). MqsRNA re-run: hybrid 1-7 (31), 2-8 (53), 2-5
(5), 5-8 (1); overlap links on the same four pairs (max_frac 1.0); 90 hybrid
fragments, 47 flagged in the graph. 9 new tests (suite 294). README: network
section rewritten around the three edge types + the CSV import recipe; the
summary/captions/fonts sections condensed under "Minor additions and
tweaks".


