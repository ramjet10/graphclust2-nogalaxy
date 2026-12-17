# graphclust2

[![CI](https://github.com/ramjet10/graphclust2-nogalaxy/actions/workflows/ci.yml/badge.svg)](https://github.com/ramjet10/graphclust2-nogalaxy/actions/workflows/ci.yml)
[![License: GPL-3.0-or-later](https://img.shields.io/badge/license-GPL--3.0--or--later-blue.svg)](LICENSE)

Standalone, Galaxy-free recreation of **GraphClust-2** — RNA structural
clustering by sparse graph kernels (Miladi, Westhof, Findeiß & Höner zu
Siederdissen, *Systematic evaluation of RNA structural dissimilarity metrics
reveals determinants of clustering performance*, Methods 2019).

The pipeline wraps the same mature binaries as the original Galaxy workflows
(NSPDK, LocARNA, CMfinder, Infernal, RNAfold/RNAshapes) and adds two new
features: **per-final-cluster R2R consensus diagrams** — every cluster the
pipeline finds is rendered as an [R2R](https://www.jotset.de/r2r/)
consensus-structure diagram of its complete member set — and an
**RNA/cluster relatedness network** exported as GraphML and CSV tables for
[Cytoscape](https://cytoscape.org/) (see below).

```
input.fa
  └─ preprocess ──────────────► PREPROC/  (windowed fragments, scan DB)
      ├─ RNAfold (MFE) ───────► GSPAN/data.fasta.fold
      ├─ gSpan ───────────────► GSPAN/*.group.gspan
      ├─ sparseVect ──────────► SVECTOR/data.svector
      └─ per round:
           NSPDK candidate clustering ─► NSPDK/<round>/
           pre-MoLocarna per candidate ─► CLUSTER/
           LocARNA best-subtree ───────► LOCARNA/<round>.<i>/
           CMfinder consensus motif ───► CMFINDER/<round>.<i>/
           Infernal build/calib/search► INFERNAL/<round>.<i>/
           collection (partitioning) ──► COLLECT/<round>/
      ├─ R2R consensus diagrams ──────► r2r/cluster_<idx>.svg
      └─ relatedness network ─────────► network/network.graphml
```

## Installation

Requires [pixi](https://pixi.sh). The pinned environment (bioconda) provides
every external binary:

```sh
pixi install
pixi run verify-env        # check all binaries are present
pixi run pytest            # run the test suite
```

Pinned tool versions: ViennaRNA 2.6.4 (RNAfold/RNAshapes), NSPDK 9.2,
LocARNA 2.0.1, RNAz 2.1, CMfinder 0.2, Infernal 1.1.5, R2R 1.0.6.

## Usage

```sh
pixi run graphclust2 run input.fa -o results/
```

```
Usage: graphclust2 run [OPTIONS] INPUT_FASTA

Options:
  -o, --outdir PATH       Output directory (default: results)
  --rounds INT            Clustering rounds, 1-3 (default: 1)
  --flavor [rnafold|rnashapes]
                          Structure encoding: MFE (default) or shape
                          suboptimals
  --force                 Redo every stage, ignoring resume markers
  --r2r / --no-r2r        Produce per-cluster R2R diagrams (default: on)
  --r2r-legend / --no-r2r-legend
                          Append a colour legend to each R2R SVG
                          (default: off; SVG output only)
  --network / --no-network
                          Produce the RNA/cluster relatedness network
                          (GraphML + Cytoscape CSV tables; default: on)
  --summary / --no-summary
                          One-page A4 sheet combining all cluster diagrams
                          with a single shared legend (default: on)
  --captions / --no-captions
                          Stats caption under each cluster title: members,
                          models, cmsearch evidence, member MFE, conserved /
                          covariation columns (default: on)
  --jobs N                Intra-stage parallelism per candidate cluster:
                          LocARNA subtree alignments, cmcalibrate CPUs,
                          RNAshapes calls, RNAfold threads (default: 1)
  --cluster-jobs N        Candidate clusters refined concurrently
                          (LocARNA -> cmfinder -> Infernal) + R2R diagrams
                          (default: 1)
  --knn INT               Neighbourhood size per candidate cluster (10)
  --max-length NT         Preprocessing window size (workflow: 250)
  --win-shift PCT         Window shift in percent (workflow: 70)
  --gap-value FLOAT       cmfinder --g value (workflow: 1.0; MotifFinder: 0.9)
  -v, --verbose           Debug logging
```

Example — two-round run with shape suboptimals:

```sh
pixi run graphclust2 run reference/GraphClust-2/data/Rfam-cliques-dataset/cliques-high-representatives.fa \
    -o results/ --rounds 2 --flavor rnashapes --jobs 4
```

### Parallelism

Two independent knobs, both defaulting to serial (1) so the default run is
byte-identical to the single-threaded baseline:

* `--jobs N` — parallelism *within* one candidate cluster's work: LocARNA
  subtree alignments, `cmcalibrate --cpu`, RNAshapes calls (`rnashapes`
  flavor) and RNAfold batch threads (`rnafold` flavor).
* `--cluster-jobs N` — number of *candidate clusters* refined concurrently
  (the LocARNA → cmfinder → Infernal chain) and drawn in parallel by R2R.

Rule of thumb on a multicore box: keep `cluster-jobs × jobs ≤ CPU count`
(the pipeline warns when it is exceeded). On a 16-core/32-thread machine, a
good starting point is `--cluster-jobs 8 --jobs 4`. Note that each concurrent
Infernal stage holds its cmsearch scan database in memory, so very large
`--cluster-jobs` values multiply peak RAM. Outputs are deterministic: every
parallel stage collects results in submission order, and the RNAfold/RNAshapes
parallelism produces output identical to the serial run.

### Rounds

`--rounds N` (default 1) refines the previous round's clusters: round *k+1*
feeds on round *k*'s final soft partition and blacklists its found clusters,
so subsequent rounds find *new* candidate clusters instead of re-finding the
same ones. The loop stops early when a round starts no new clusters. This
mirrors the `GraphClust_main_{1r,2r,3r}.ga` workflow chain.

### Structure flavors

* `rnafold` (default) — MFE secondary structures. All shipped GraphClust-2
  workflows (main 1r/2r/3r, MotifFinder, GC-lite) use this flavor.
* `rnashapes` — shape-suboptimal structures via RNAshapes (the
  "extra-workflows" flavor).

### Resume

Re-invoking `graphclust2 run` with the same `-o` directory redoes only
missing or incomplete work; pass `--force` to redo everything. Every stage
short-circuits on its own completion state:

* **RNAfold / gSpan / sparse vectors** — existing non-empty outputs are
  reused (gSpan checks that all expected group files are present).
* **NSPDK candidate clustering** — a round whose `fast_cluster` /
  `fast_cluster_sim` outputs exist and are non-empty is reused as-is. This
  matters: NSPDK's dense-center detection is not fully deterministic, so a
  completed round is never silently recomputed.
* **pre-MoLocarna** — per candidate cluster; skipped when its
  `CLUSTER/<round>.<i>.cmfinder.fa` (the last artifact) already exists.
* **LocARNA** — per candidate cluster; skipped when
  `LOCARNA/<round>.<i>/MODEL/best_subtree.aln` and its `results/result.aln`
  exist. Individual subtree alignments inside are resumable separately.
* **CMfinder / Infernal / Collect / R2R / network** — completion markers
  (`.pp.DONE`, `.infernal.done`, `.collect.done`, `.r2r.done`,
  `.network.done`).
* **Preprocessing** is the one stage that always re-runs (pure Python, a
  few seconds; it reconstructs its in-memory fragment table).

An interrupted run can simply be re-invoked; partially written outputs (e.g.
0-byte NSPDK results from an aborted process) are detected and redone.

## Output layout

| Path | Contents |
|---|---|
| `PREPROC/` | windowed fragments (`data.fasta`), names/map, cmsearch scan DB |
| `GSPAN/` | folded structures (`data.fasta.fold`), gSpan encodings |
| `SVECTOR/` | NSPDK sparse feature vectors |
| `NSPDK/<round>/` | candidate clusters (fast cluster + similarity) |
| `CLUSTER/` | per-candidate subsets, trees, CMfinder inputs |
| `LOCARNA/<round>.<i>/` | best-subtree alignment (`MODEL/best_subtree.aln`) |
| `CMFINDER/<round>.<i>/` | consensus-motif alignment (`model.cmfinder.stk`) |
| `INFERNAL/<round>.<i>/` | CM, calibration, cmsearch tblout |
| `COLLECT/<round>/` | final partitions, per-cluster FASTAs, `RESULTS.zip`, `evaluation.txt` |
| `r2r/` | one consensus diagram per final cluster |
| `network/` | `network.graphml` + `network_edges.csv` / `network_nodes.csv` (Cytoscape) + `network.stats.txt` |

The final cluster assignments live in
`COLLECT/<round>/RESULTS/partitions/final_partition.hard.merged`
(columns: fragment key, bitscore, e-value, source candidate `R.I`, candidate
name, final cluster index); per-cluster member FASTAs are
`RESULTS/<idx>.cluster.all.fa`.

## R2R consensus diagrams (new feature)

After the final round, each final cluster is diagrammed with
[R2R](https://www.jotset.de/r2r/):

1. A final cluster may merge several candidate clusters; the **source CM** is
   the candidate contributing the most partition hits (ties: lowest key).
2. The cluster's **complete** member set (including cmsearch-recruited
   sequences) is aligned to that CM with `cmalign`.
3. `r2r --GSC-weighted-consensus` computes a GSC-weighted per-column
   consensus (color thresholds 0.97 / 0.9 / 0.75) and `r2r` renders it to
   `r2r/cluster_<idx>.svg`.

This replaces the original GraphClust-2 web workflow's "top 5 RNAs"
diagramming with a diagram of the *whole* final cluster.

With `--r2r-legend`, the pipeline appends a generated colour legend to each
SVG (opt-in, SVG output only): one block below the structure explaining the
three annotation channels — identity letters (weighted-conservation levels),
presence circles at variable columns, and base-pair covariation shading —
with example symbols that replicate R2R's own primitives exactly (same font
and size, circle radius/stroke, box dimensions and fills) and level labels
derived from the configured thresholds. The structure itself is untouched and
the legend sits in its own `<g id="graphclust2-legend">` group, so it can be
re-styled wholesale in a vector editor.

## Relatedness network (new feature)

After the final round the pipeline builds an RNA–cluster relatedness network
and exports it into `network/`:

* `network.graphml` — the graph for GraphML-aware tools (Gephi, yEd,
  networkx);
* `network_edges.csv` + `network_nodes.csv` — flat tables for
  [Cytoscape](https://cytoscape.org/), whose importers read
  `.csv/.txt/.tsv/.cx2/.sif` — not GraphML;
* `network.stats.txt` — node/edge counts and a per-cluster summary.

The graph is a `networkx.MultiGraph`:

* **RNA nodes** — one per clustered *fragment* (the unit the pipeline
  clusters, key `SEQ<idx>#<start>#<end>#<strand>`), carrying the source
  sequence's attributes (`orig_id`, `orig_header`, `start`, `end`, `strand`,
  `seq_len`) so fragments can be grouped/labelled by their original sequence.
  Fragments the soft partition shows to be hybrids — hit by candidate CMs of
  more than one final cluster — additionally carry `hybrid` /
  `hybrid_clusters`.
* **Cluster nodes** — one per final cluster, with `n_members`, the
  `source_candidate` (the candidate contributing most hits — the same pick
  the R2R stage uses), all `merged_candidates`, and the R2R diagram path
  (`r2r_svg`) when diagrams were produced.
* **Membership edges** (RNA ↔ cluster) — with the cmsearch evidence
  (`bitscore`, `evalue`) and the originating `candidate`.
* **Cluster–cluster relatedness edges** — three flavours:
  * `candidate_link` — a candidate whose hits the overlap merge split across
    several final clusters (`weight = min(hit counts)`);
  * `hybrid_link` — fragments whose soft hits include candidates of both
    clusters (`weight` = shared fragments, `source_only_weight` = the subset
    hit by both clusters' source CMs);
  * `overlap_link` — candidate CM pairs in the two clusters whose
    hit-overlap fraction reaches 0.5 (`weight` = qualifying pairs, plus
    `max_frac` and `source_max_frac`).

Numeric attributes are written with typed GraphML keys, so GraphML-aware
tools can use them directly for styling.

### Visualising in Cytoscape

1. **File → Import → Import from File…** → `network/network_edges.csv`
   (network: *undirected*). The wizard recognises `source`/`target` as the
   interaction columns and offers the rest (`edge_type`, `weight`,
   `candidate`, `bitscore`, `evalue`, …) as edge attributes.
2. `network/network_nodes.csv` is the node table — its `id` column carries
   the same identifiers as the network's nodes; import it as a table to
   bring the RNA-node attributes (origins, hybrid flags) into the session.
3. Suggested styling (Style panel):
   * *Node Fill Color* — split by `node_type` (RNA light blue, cluster
     orange), or map `n_members` for a size gradient on cluster nodes;
     hybrids carry `hybrid` / `hybrid_clusters`.
   * *Edge Stroke Color / Width* — split by `edge_type`: membership edges
     thin grey, the relatedness edges coloured per type and weighted by
     `weight`.
4. A common first view: a force-directed layout, then filter membership
   edges out (Edge Filter on `edge_type != "membership"`) to see the
   cluster-level relatedness alone.

## Summary sheet (new feature)

As the pipeline's final step it combines every final cluster's R2R diagram
into a single **A4-portrait** sheet (`summary/summary.svg`, default on,
`--no-summary` to disable). The sheet carries the run title, all structures
fit-scaled into a grid (never upscaled, so small structures keep r2r's native
letter size), full-width rows for long linear structures, and **one shared
colour legend** at the bottom — the very block `--r2r-legend` appends to the
individual diagrams, so the sheet explains them exactly. The result is a
self-contained, pure-ASCII SVG: every structure is an inline `<g>` group with
namespaced element ids (no duplicate ids, no external references), so it
opens in any vector editor for further rearranging or printing.

## Stats captions

Default on (`--no-captions` to disable), the pipeline annotates every cluster
diagram with a small caption block directly under its title, so each diagram
says what the cluster is and how confident the displayed model is:

* **members / models** — from `cluster.final.stats` (SEQS / MODELS);
* **median cmsearch bitscore + worst evalue** — the model-to-member evidence
  (the `#=GS … SCORE/EVALUE` lines of the consensus Stockholm file);
* **mean member MFE per nt** — joined from the preprocessing fold output
  (`GSPAN/data.fasta.fold`) by fragment key;
* **% conserved / % covariation columns** — from the `#=GC conss` /
  `#=GC cov_SS_cons` annotations of the consensus alignment.

Everything is parsed from files already on disk — no extra tool runs. The
caption is its own `<g id="graphclust2-caption">` group; the r2r structure
(and the legend, when present) is wrapped in a `<g id="graphclust2-shift">`
translate group below it and the canvas grows downward, so the structure
markup stays byte-identical. The summary sheet inherits the captions through
the embedded bodies.

## Portable fonts

No single family is installed by default on *both* Windows and Linux (DejaVu
is Linux-only, Arial/Segoe are Windows-only), so the pipeline names a stack:
**`Arial, Liberation Sans, sans-serif`**. Arial is native on Windows and
macOS (and on Linux systems carrying the Microsoft core fonts); Liberation
Sans is its metric-compatible clone, preinstalled on essentially every Linux
distribution and aliased by fontconfig (`Arial` -> Liberation Sans); the
generic family is the last resort. The first two are metric-identical, so
layout and the width estimates hold on every platform, and the stack also
covers vector editors whose font resolvers match installed families exactly
without consulting fontconfig. This replaces the Bitstream Vera Sans r2r
hardcodes into the structures (and, for one release, DejaVu Sans), neither of
which is installed on Windows — those SVGs fell back to an unintended font
there. r2r positions each glyph at absolute coordinates, so the swap touches
no geometry — only the `font-family` attribute (legacy references are
retargeted in place, idempotently).

## Development

```sh
pixi run pytest                    # full suite (~1 min; integration tests
                                   # skip when binaries are missing)
pixi run verify-env                # binary presence + versions
```

Stage modules live in `src/graphclust2/stages/` (one per wrapped tool), the
orchestrator in `src/graphclust2/pipeline.py`, the CLI in
`src/graphclust2/cli.py`. The original Galaxy workflows and tool wrappers
used as the porting reference are under `reference/`.

## License & references

GPL-3.0-or-later (following GraphClust-2).

* Miladi N., Westhof E., Findeiß S., Höner zu Siederdissen C. (2019).
  *Systematic evaluation of RNA structural dissimilarity metrics reveals
  determinants of clustering performance.* Methods.
* Original implementation: <https://github.com/CharFS/graphclust>
* R2R: Höner zu Siederdissen C. (2015). *R2R — Expliciting RNA multiple
  sequence alignments with R.* Bioinformatics.