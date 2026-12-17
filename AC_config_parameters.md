# AmpliconClassifier Configuration Parameters

This document describes all configuration parameters available in AmpliconClassifier's `default_config.json` file. These parameters control various aspects of amplicon classification, including size thresholds, copy number cutoffs, and structural variant detection criteria.

---

## Table of Contents
- [General Amplicon Parameters](#general-amplicon-parameters)
- [Copy Number Parameters](#copy-number-parameters)
- [Cycle Classification Parameters](#cycle-classification-parameters)
- [Segmental Duplication Parameters](#segmental-duplication-parameters)
- [Decomposition Parameters](#decomposition-parameters)
- [Low-Complexity Filtering Parameters](#low-complexity-filtering-parameters)
- [BFB (Breakage-Fusion-Bridge) Parameters](#bfb-breakage-fusion-bridge-parameters)
- [Known False Amplicon Filter Parameters](#known-false-amplicon-filter-parameters)
- [CycleExtractor Parameter Values](#cycleextractor-parameter-values)

---

## General Amplicon Parameters

### `tot_min_del`
- **Default:** 5000 (bp)
- **Description:** Minimum size threshold for a deletion to be considered non-trivial or significant. Used when determining if a cycle is rearranged by checking distances between consecutive segments.
- **Usage:** In `isRearranged()`, if the distance between two consecutive segments exceeds this threshold, the cycle is classified as rearranged.

### `minCycleSize`
- **Default:** 5000 (bp)
- **Description:** Minimum size of an AmpliconArchitect (AA) cycle to be considered as a valid amplicon. Cycles smaller than this are typically filtered out as too small to represent true amplifications.
- **Usage:** 
  - Used throughout the code to filter small cycles
  - In `cycleIsNoAmpInvalid()` to reject cycles below this threshold
  - Can be overridden with `--min_size` command-line argument

---

## Copy Number Parameters

### `min_amp_cn`
- **Default:** 4.5
- **Description:** Minimum copy number threshold for a segment to be considered part of a focal amplification. This is the baseline CN requirement for calling an amplicon.
- **Usage:** Used in multiple functions including `cycleIsNoAmpInvalid()` and `classifyBFB()` to determine if copy numbers are sufficiently elevated to indicate amplification.

### `sig_amp`
- **Default:** 7
- **Description:** Minimum copy number for a segment to be considered significantly amplified. This is a higher threshold than `min_amp_cn` and indicates stronger amplification.
- **Usage:** 
  - Used in `cycleIsNoAmpInvalid()` to determine if cycles show sufficient CN elevation
  - Used in `segdup_cycle()` to exclude high-CN regions from being classified as segmental duplications

### `high_amp`
- **Default:** 12
- **Description:** Minimum copy number threshold for high-level amplification. This represents very strong amplification events.
- **Usage:** Used in `segdup_cycle()` to exclude extremely high CN regions from being called as segmental duplications.

### `ampLenOverMinCN`
- **Default:** 5000 (bp)
- **Description:** Minimum amount (length) of amplicon sequence that must be above `min_amp_cn` to trigger a focal amplification call. Ensures amplified regions are of sufficient size to be biologically meaningful.
- **Usage:** Used in `classifyAmpliconProfile()` and `classifyBFB()` to validate that amplicons have sufficient high-CN content.

---

## Cycle Classification Parameters

### `compCycContCut`
- **Default:** 500000 (bp) (50000 before AC 2.1)
- **Description:** Minimum total size of complex cycles for classifying an amplicon as containing complex cyclic structures. This is specifically for complex (rearranged) cycles.
- **Usage:** Used in `classifyAmpliconProfile()` to determine if complex cyclic content is substantial enough to classify the amplicon as "Cyclic". The value comes from manual review of AA/CycleExtractor disagreements and of the AA calls it changed: for amplicons made Cyclic through the 50000 cutoff alone, mostly by long low-CN cycles, the non-cyclic call was usually better supported. `compCycHighCN` keeps the old cutoff for cycles at higher CN.

### `compCycHighCN`
- **Default:** 2.5 (0 turns the rule off)
- **Description:** Complex circular cycles with at least this copy count also make an amplicon Cyclic when their total size exceeds `compCycHighCNContCut`. CycleExtractor amplicons use 0: their profile was reviewed without this rule.
- **Usage:** Used in `get_raw_cycle_props()` and `classifyAmpliconProfile()`. New in AC 2.1.

### `compCycHighCNContCut`
- **Default:** 50000 (bp)
- **Description:** Minimum total size of complex circular cycles with copy count of at least `compCycHighCN` for classifying an amplicon as Cyclic.
- **Usage:** Used in `classifyAmpliconProfile()`. New in AC 2.1.

### `anyCycContcut`
- **Default:** 10000 (bp)
- **Description:** Minimum total size of any cyclic path/cycle (simple or complex) for an amplicon to be considered as containing meaningful cyclic content.
- **Usage:** Used in `classifyAmpliconProfile()` to ensure cyclic amplicons have sufficient cyclic content.

### `cycCut`
- **Default:** 0.12
- **Description:** Minimum proportion (fraction) of cycle weight in the decomposition for classifying an amplicon as ecDNA. This is the threshold for the combined weight of trivial and complex cycles relative to total amplicon weight.
- **Usage:** In `classifyAmpliconProfile()`, if `cycSig` (sum of "Trivial cycle" and "Complex-cyclic" weights) exceeds this threshold (along with size requirements), the amplicon is classified as "Cyclic".

### `compCut`
- **Default:** 0.3
- **Description:** Minimum proportion of cycle weight attributed to "complex" (complex non-cyclic and cyclic) structures for classification purposes.
- **Usage:** Used in `classifyAmpliconProfile()` as an alternative pathway for classification when cyclic signatures don't dominate.

### `rearr_cnc_min_edges`
- **Default:** 5
- **Description:** Number of rearrangement edges in the graph (same-orientation edges, or edges whose ends are more than `fb_dist_cut` apart) at which an amplicon that would otherwise be Linear is classified Complex-non-cyclic.
- **Usage:** In `classifyAmpliconProfile()`, applied when a profile has No amp/Invalid mass and Linear/Invalid > 0.25, and, if `rearr_cnc_require_invalid_mass` is false, also when Linear is the largest category.

### `rearr_cnc_require_invalid_mass`
- **Default:** true
- **Description:** Whether the rearrangement-count rule above needs No amp/Invalid mass in the profile. AA decompositions usually give rearranged amplicons some Invalid mass; CycleExtractor decompositions rarely do, so the rule would never apply to them.

### `rearr_cnc_min_amp_len`
- **Default:** 0 (bp)
- **Description:** Minimum length amplified over `min_amp_cn` for the rearrangement-count rule to give Complex-non-cyclic.

### `nofscna_count_cnc`
- **Default:** true
- **Description:** For a profile with No amp/Invalid mass, count Complex-non-cyclic mass together with Linear mass when testing whether the amplified mass is more than 0.25 of the Invalid mass. If it is, the amplicon is Linear or Complex-non-cyclic (by the rearrangement-count rule) instead of No amp/Invalid. With false, only Linear mass counts, so an amplicon whose amplified mass is mostly Complex-non-cyclic could be called No-FSCNA. The default was false before AC 2.1. CycleExtractor amplicons use false: the change was reviewed on AA decompositions only.
- **Usage:** `classifyAmpliconProfile()`.

---

## Segmental Duplication Parameters

### `max_segdup_size`
- **Default:** 1000000 (bp / 1 Mb)
- **Description:** Maximum allowed size for a cycle to potentially be classified as a segmental duplication. Cycles larger than this cannot be segmental duplications regardless of other properties.
- **Usage:** In `segdup_cycle()`, cycles exceeding this size are immediately excluded from being called as segmental duplications.

### `segdup_max_extra_fraction`
- **Default:** 0.25
- **Description:** Maximum additional copy number ratio beyond the baseline 2× (diploid) for a region to be classified as a segmental duplication. For example, with default value 0.25, the cycle CN / border CN ratio must be ≤ 2.25 to be called a segmental duplication.
- **Usage:** In `segdup_cycle()`, the ratio of cycle CN to flanking CN is calculated. If `(ratio - 2) <= segdup_max_extra_fraction`, and other criteria are met, the cycle may be called a linear segmental duplication rather than an ecDNA amplification.

---

## Decomposition Parameters

### `decomposition_strictness`
- **Default:** 0.1
- **Description:** Scaling factor (between 0 and 1) controlling how strictly to filter low copy number decomposed paths/cycles. Higher values filter more aggressively, removing more low-weight decompositions. When multiplied against the maximum copy number found in the amplicon, it defines the minimum assigned CN a trivial valid cycle can have. Used to control the CN threshold for singleton paths/cycles when determining validity.
- **Usage:** 
  - In `cycleIsNoAmpInvalid()`, multiplied by `maxCN` to create a threshold: `scale = min(min_flow, maxCN * decomposition_strictness)`
  - Can be overridden with `--decomposition_strictness` command-line argument
  - Default can be changed via config file

### `min_flow`
- **Default:** 1.0
- **Description:** Minimum flow (copy number weight) to consider a path in the AA decomposition as valid for classification as a focal amplification. Paths with flow below this threshold are filtered out.
- **Usage:** 
  - Used in `cycleIsNoAmpInvalid()` as part of the scaling calculation
  - Used in `clusterECCycles()` to filter cycles with insufficient CN
  - Can be overridden with `--min_flow` command-line argument

---

## Low-Complexity Filtering Parameters

### `lc_cycle_max_bp_fraction`
- **Default:** 0.10
- **Description:** Maximum fraction of a path/cycle's segment base pairs that may overlap low-complexity or poor-mappability intervals before that path/cycle is removed during cycle parsing.
- **Usage:** In `parseCycle()`, segment lengths are counted in the order they appear in the path/cycle, so repeated segment uses contribute repeatedly. Paths/cycles are retained only when the LC-overlapping bp fraction is below this threshold and the LC breakend fraction is also below `lc_cycle_max_breakend_fraction`.

### `lc_cycle_max_breakend_fraction`
- **Default:** 0.10
- **Description:** Maximum fraction of discordant-junction breakends used by a path/cycle that may fall in low-complexity or poor-mappability intervals before that path/cycle is removed.
- **Usage:** In `parseCycle()`, discordant junctions are inferred from adjacent signed segments in the path/cycle and matched against graph discordant edges. Concordant reference adjacencies and CoRAL path constraints are not counted. Each matched discordant junction contributes two breakends. Paths/cycles are retained only when this breakend fraction is below the threshold and the LC bp fraction is also below `lc_cycle_max_bp_fraction`.

---

## BFB (Breakage-Fusion-Bridge) Parameters

BFB is a specific type of genomic amplification mechanism characterized by inverted duplications and foldback structures.

### `min_fb_read_prop`
- **Default:** 0.25
- **Description:** Minimum proportion of structural variant reads supporting foldback inversions required to call a BFB event. This ensures sufficient read-level evidence for the foldback structures characteristic of BFB.
- **Usage:** In `classifyBFB()`, if `fb_read_prop < min_fb_read_prop`, BFB classification is rejected.

### `fb_break_weight_prop`
- **Default:** 0.25 (0.3 before AC 2.1; CycleExtractor amplicons use 0.3)
- **Description:** Minimum proportion of utilized path/cycle structural variants that must support BFB foldback patterns, where each SV is weighted by the path/cycle's assigned CN. This measures how dominant the BFB signature is among all structural variants in the amplicon, weighted by how dominant the path/cycle is.
- **Usage:** In `classifyBFB()`, if `fb_bwp < fb_break_weight_prop`, BFB classification is rejected.

### `bfb_linear_walk_weight`
- **Default:** 1.0 (0 for CycleExtractor decompositions)
- **Description:** Multiplier on the CN of open paths longer than 100 kbp without SV steps when they are added to the break weight that `fb_break_weight_prop` and `max_nonbfb_break_weight` divide by. These paths dilute the foldback share of large, mostly linear amplicons. CycleExtractor puts the bulk of a BFB amplicon's CN into such paths and the foldbacks into low-CN walks, so it leaves them out.
- **Usage:** `BFBEvidence.proportions()` in `ampclasslib/bfb_walk_evidence.py`.

### `fb_dist_cut`
- **Default:** 50000 (bp)
- **Description:** Maximum distance between breakpoint ends for an inversion to be classified as a foldback. Foldbacks are short-range inversions, so inversions spanning longer distances are not considered foldbacks.
- **Usage:** 
  - In `compute_f_from_AA_graph()`, inversions are only counted as foldbacks if they are on the same chromosome and within this distance
  - In `cycles_file_bfb_props()`, used to distinguish foldback breaks from distal breaks
  - In `summarize_breakpoints()` (`ac_annotation.py`), same-orientation inversions within this distance are labeled `foldback` in the `*_SV_summaries/` tables

### `min_fb_break_weight`
- **Default:** 1.5
- **Description:** Minimum foldback weight for native (cycles-file) BFB evidence: the number of foldback steps in all paths/cycles, each weighted by its path/cycle copy count.
- **Usage:** Gate in `cycles_file_bfb_props()` (via `ampclasslib/bfb_walk_evidence.py`); below it the BFB proportions are reported as 0.

### `min_bfb_walks`
- **Default:** 2
- **Description:** Minimum number of BFB paths/cycles: those with a foldback step and with neither an interchromosomal step nor an everted edge joining their ends.
- **Usage:** Gate in `cycles_file_bfb_props()`.

### `min_bfb_foldbacks`
- **Default:** 2
- **Description:** Minimum number of foldback steps in the BFB paths/cycles. With the default `min_bfb_walks` of 2 this changes nothing (each BFB path/cycle has a foldback step); it lets a single path/cycle that crosses two or more foldbacks qualify when `min_bfb_walks` is 1.
- **Usage:** Gate in `cycles_file_bfb_props()`.

### `bfb_allow_interchrom_walks`
- **Default:** false
- **Description:** If an amplicon has no BFB path/cycle as defined under `min_bfb_walks`, use its paths/cycles that have both a foldback step and an interchromosomal step instead. They must pass the same gates, and are then treated as BFB rather than ecDNA. CycleExtractor amplicons use true: it can join a BFB and an interchromosomal junction into one walk that AA reports as separate paths.
- **Usage:** `summarize_bfb_evidence()` in `ampclasslib/bfb_walk_evidence.py`.

### `bfb_skip_simple_inversions`
- **Default:** true (false before AC 2.1)
- **Description:** Count the two junctions of a simple inversion as distal SVs instead of foldbacks. In a simple inversion the path/cycle crosses a run of segments once, reversed, between its two reference neighbors (`1+,2-,3+`), so nothing is folded back on itself. Inversions wider than `fb_dist_cut` are always counted as distal. At either junction, at most 10% of the inverted run may be copied twice and at most `tot_min_del` bp lost. CycleExtractor amplicons use true: with `min_bfb_walks` 1, one path through an inversion would be enough for BFB.
- **Usage:** `simple_inversion_steps()` in `ampclasslib/bfb_walk_evidence.py`.

### `max_foldback_edges_qc`
- **Default:** 100
- **Description:** Maximum number of foldback discordant edges allowed before the amplicon is treated as a foldback-orientation QC artifact.
- **Usage:** If `compute_f_from_AA_graph()` finds more than this many foldback edges, AmpliconClassifier suppresses native BFB calls and skips BFBArchitect for that amplicon regardless of foldback read fraction. This catches cases with many low-support foldback-like edges where non-foldback read support keeps `foldback_read_prop` below the artifact threshold.

### `fb_artifact_min_amp_len`
- **Default:** 50000 (bp)
- **Description:** When the foldbacks of an amplicon are judged artifactual (`max_foldback_edges_qc` or the foldback-density check), BFB and ecDNA are suppressed and the amplicon keeps a Linear or Complex-non-cyclic call only if more than this many bp are amplified over `min_amp_cn` and its maximum CN is above `sig_amp`; otherwise it is Invalid.
- **Usage:** Used in `process_amplicon()`. Before AC 2.1 this check used `compCycContCut`, which was 50000 then.

### `max_nonbfb_break_weight`
- **Default:** 0.5
- **Description:** Maximum proportion of utilized path/cycle structural variants that can support non-foldback SV connections while still calling BFB, where each SV is weighted by the path/cycle's assigned CN. If too many SVs are non-foldback, the amplicon likely isn't a pure BFB.
- **Usage:** In `classifyBFB()` (via `cycles_file_bfb_props()`), if `nonbfb_sig > max_nonbfb_break_weight`, additional checks on cycle ratio are required.

### `min_bfb_cycle_weight_ratio`
- **Default:** 0.6
- **Description:** Minimum cycle CN × length-weighted proportion of BFB-like paths/cycles required for BFB classification when non-BFB content is also present. This ensures BFB structures dominate the amplicon.
- **Usage:** In `classifyBFB()`, when non-BFB signal is high, `bfb_cyc_ratio` must exceed this threshold to maintain BFB classification.

### `min_bfb_feature_size`
- **Default:** 5000 (bp)
- **Description:** Minimum total size of a BFB feature after its intervals are limited to AA graph segments with copy number ≥ 4. Applies to BFB features from AC's own detection and from BFBArchitect.
- **Usage:** BFB features below this size are dropped. An amplicon is reported as `BFB+` only if at least one BFB feature remains.

### `bfbarchitect_max_score`
- **Default:** 2.8
- **Description:** Maximum BFBArchitect reconstruction score considered passing. Lower BFBArchitect scores indicate a more parsimonious reconstruction.
- **Usage:** When BFBArchitect is available and not disabled by `--no_bfbarchitect`, first-pass BFBArchitect graph-region results are considered passing at or below this score. If no candidate regions are returned, or all candidate regions score above this cutoff, AmpliconClassifier calls BFBArchitect again with `whole_graph=True`.

### `bfbarchitect_cycle_overlap_threshold`
- **Default:** 0.95
- **Description:** Minimum fraction of a cycle's genomic span that must overlap snapped BFBArchitect-positive intervals before the cycle is marked as BFB.
- **Usage:** BFBArchitect-positive intervals are snapped to the nearest AA graph segment endpoints, then cycles meeting this overlap threshold are marked as BFB cycles for native-style BFB annotation and feature reporting.

### `bfbarchitect_min_lp_bound`
- **Default:** 25
- **Description:** Largest acceptable BFBArchitect fit (mismatch with the copy numbers and foldbacks) per BFB copy. When no BFB sequence fits within it, BFBArchitect returns no reconstruction for that region.
- **Usage:** Passed to BFBArchitect's `reconstruct_bfb_from_graph()` as `min_lp_bound`. From BFBArchitect 1.0.5 it applies to every solver and to the best fit itself. Before, only Gurobi applied it, to an early estimate that could change between runs.

### `bfbarchitect_max_time`
- **Default:** 7200
- **Description:** Time limit in seconds for each BFBArchitect reconstruction. Use 0 for no limit.
- **Usage:** Passed to BFBArchitect's `reconstruct_bfb_from_graph()` as `max_time` (BFBArchitect's own default is 900). Most reconstructions take seconds. One that reaches the limit logs a warning and returns the best sequence found so far, which may differ between runs.

### `bfbarchitect_deletion`
- **Default:** true
- **Description:** Turns on BFBArchitect's deletion correction. In graph mode, BFBArchitect adds the CN of a same-chromosome deletion edge back to the sequence segments the deletion skips, before it finds candidate regions and builds the BFB copy-number vector.
- **Usage:** Passed to BFBArchitect's `reconstruct_bfb_from_graph()` as `deletion`. BFBArchitect 1.0.3 turned this off by default; AmpliconClassifier keeps it on because its BFB calls were tuned with it on. In a test of 200 amplicons called BFB+ with BFBArchitect 1.0.2, 1.0.3 kept 197 with it on and 192 with it off.

### `bfbarchitect_whole_graph_max_sequence_edges`
- **Default:** 250
- **Description:** Maximum AA graph sequence-edge count allowed for BFBArchitect whole-graph fallback when foldback signal is weak.
- **Usage:** If the first-pass BFBArchitect graph-region call has no passing reconstruction, AmpliconClassifier checks graph complexity before retrying with `whole_graph=True`. The whole-graph retry is skipped when this sequence-edge threshold or `bfbarchitect_whole_graph_max_discordant_edges` is exceeded and the foldback edge fraction is below `bfbarchitect_whole_graph_min_foldback_fraction`.

### `bfbarchitect_whole_graph_max_discordant_edges`
- **Default:** 50
- **Description:** Maximum AA graph discordant-edge count allowed for BFBArchitect whole-graph fallback when foldback signal is weak.
- **Usage:** Used with `bfbarchitect_whole_graph_max_sequence_edges` and `bfbarchitect_whole_graph_min_foldback_fraction` to avoid sending highly rearranged, weakly foldback-like graphs to the expensive BFBArchitect whole-graph solver.

### `bfbarchitect_whole_graph_min_foldback_fraction`
- **Default:** 0.1
- **Description:** Minimum fraction of discordant AA graph edges that must be BFBArchitect-style foldbacks for a complex graph to receive whole-graph fallback.
- **Usage:** Foldbacks are counted as same-strand intrachromosomal discordant edges with endpoints within 50 kbp, matching the BFBArchitect graph-region convention. Graphs below this fraction are still allowed through if they are below both whole-graph complexity thresholds.

### `bfbarchitect_whole_graph_max_large_chrom_count`
- **Default:** 3
- **Description:** Number of chromosomes with substantial sequence-edge span that causes BFBArchitect whole-graph fallback to be skipped.
- **Usage:** If at least this many chromosomes each contribute at least `bfbarchitect_whole_graph_min_large_chrom_bp` sequence-edge base pairs, AmpliconClassifier skips the BFBArchitect `whole_graph=True` retry because the graph is unlikely to represent a single-arm BFB.

### `bfbarchitect_whole_graph_min_large_chrom_bp`
- **Default:** 250000
- **Description:** Minimum sequence-edge span on one chromosome for that chromosome to count toward the multichromosomal whole-graph skip.
- **Usage:** Used with `bfbarchitect_whole_graph_max_large_chrom_count`; sequence-edge spans are summed per chromosome from the AA graph.

---

## Known False Amplicon Filter Parameters

These control how features are matched to AC's list of known false amplicons (`ampclasslib/resources/known_false_events_<ref>.tsv`) and, for events that have one, to their footprint (`known_false_footprints_<ref>.tsv`). A matching feature is removed from AC's outputs, and the removal is logged with the event ID. Turn the filter off with `--no_known_false_filter`.

### `known_false_min_score`
- **Default:** 0.855
- **Description:** Minimum AC feature similarity score (the `--filter_similar` score: 0.25 × shared-DNA share + 0.75 × shared-SV share, averaged over both directions, SV ends within 250 bp) between a feature and a stored event row, used when either the feature or the row has an SV.
- **Usage:** A feature matching any one stored row at or above this score matches that row's event.

### `known_false_min_jaccard`
- **Default:** 0.90
- **Description:** Minimum Jaccard index of genomic segments between a feature and a stored event row, used when the feature has no SV larger than `known_false_max_ignored_sv_size`. Applies to any feature class, and to rows with or without SVs.
- **Usage:** Features without SVs score at most 0.25 against any row, so they are matched by segment overlap instead of the similarity score. A feature with its own larger SV must pass `known_false_min_score` instead, however closely its segments match. The cutoff matches the spread of ends among stored rows of the same no-SV event (pairwise Jaccard mostly 0.90–0.99 for GRCh37 events), since unrelated people carrying one germline event rarely share its exact ends.

### `known_false_max_ignored_sv_size`
- **Default:** 1000 (bp)
- **Description:** Feature SVs with both ends on one chromosome and a span up to this size, in any orientation, do not count as SVs when deciding whether the `known_false_min_jaccard` test applies, and are ignored by the footprint test. They still count in the similarity score.
- **Usage:** Keeps a small extra SV, such as a tiny foldback-shaped edge, from spoiling an otherwise exact match. Note that AC's similarity parsing already drops same-chromosome SVs under 2,500 bp whose two ends have opposite orientations (small deletion- or duplication-like edges), so in practice this rule acts on small inversion-like (`++`/`--`) edges.

### `known_false_min_copy_share`
- **Default:** 0.65
- **Description:** Footprint test: minimum share of a feature's copies that must lie in an event's footprint. Copies are counted above CN 4.5, as bp × (CN − 4.5) summed over the feature's segments. Applies to events with a footprint in `ampclasslib/resources/known_false_footprints_<ref>.tsv`.
- **Usage:** Set on the GRCh37 discovery cohort (Kim et al.) against reviewed features. Every feature reviewed as not false had a share of 0.615 or less, or carried its own SV at CN 4.5 or more. At 0.65 the filter caught 117 of 121 features reviewed as false, whose shares started at 0.676. Checked without refitting on the GRCh38 Tongwu cohort: 153 of 155 features reviewed as false flagged and 0 of 4 not false; any cutoff from 0.60 to 0.80 gives about the same result. Lower values flag real amplifications that reach into a footprint; higher values miss germline events with extra pieces of their own.

### `known_false_private_sv_max_cn`
- **Default:** 4.5
- **Description:** Footprint test: every feature SV larger than `known_false_max_ignored_sv_size` that is not in the event's junction set must have CN below this value.
- **Usage:** A germline event's own recurring junctions are allowed at any CN. Other SVs are tolerated only at low CN, such as stray low-support edges. A real amplification forming on a germline event carries its own junctions at high CN; this keeps it unflagged even when its DNA lies in the footprint. The default equals `min_amp_cn`: an SV at that CN is amplified by AC's definition. On GRCh37 no reviewed feature has a private SV between CN 4.5 and 5.0; on GRCh38 two (CN 4.64 and 4.69) are kept that 5.0 would flag.

---

## Customizing Parameters

### Via Config File
You can create a custom configuration file and pass it using:
```bash
amplicon_classifier.py --config my_custom_config.json ...
```
Parameters left out of the file keep their defaults.

Do not edit `ampclasslib/default_config.json`. Without `--config`, AmpliconClassifier always runs with its built-in defaults: it restores that file when it differs, and logs a warning that lists the values it did not use.

The log of every run records the parameters in effect that differ from the defaults, after the config file and the command-line flags are both applied, or says that all parameters have their default values.

### Via Command Line
Some parameters can be overridden directly via command-line arguments. A flag that is given takes precedence over the same parameter in `--config`; a flag that is left out does not change it:
- `--min_flow`: Override `min_flow`
- `--min_size`: Override `minCycleSize`
- `--decomposition_strictness`: Override `decomposition_strictness`

### Example Custom Config
```json
{
    "minCycleSize": 10000,
    "min_amp_cn": 5.0,
    "sig_amp": 8,
    "cycCut": 0.15,
    "decomposition_strictness": 0.15
}
```

---

## CycleExtractor Parameter Values

### `cycleextractor_overrides`
- **Default:** `{"rearr_cnc_require_invalid_mass": false, "rearr_cnc_min_amp_len": 5000, "min_bfb_walks": 1, "bfb_linear_walk_weight": 0, "bfb_allow_interchrom_walks": true, "bfb_skip_simple_inversions": true, "compCycContCut": 500000, "compCycHighCN": 0, "fb_break_weight_prop": 0.3, "nofscna_count_cnc": false}`
- **Description:** Parameter values used instead of the ones above for amplicons whose cycles file starts with CycleExtractor's `#CycleExtractor <version>` header. CycleExtractor walks end at copy-number steps rather than running to the amplicon ends, so rearranged walks carry less of the amplified mass, and one walk often crosses several foldbacks of a BFB structure. Amplicons from AmpliconArchitect (and CoRAL) keep the values above, so one run can mix both. `fb_break_weight_prop` and `nofscna_count_cnc` keep their values from before AC 2.1 and `compCycHighCN` is off, when the CycleExtractor values were reviewed; the AA defaults changed after that review.
- **Usage:** `process_amplicon()` detects the header and applies these values while that amplicon is classified (logged on its "Classification started" line). Any parameter in this file can be given; keys in a custom config replace the defaults one by one.

---

## Parameter Interactions

### Amplicon Size Classification
Multiple parameters work together to define amplicon size thresholds:
- `minCycleSize`: Base minimum size
- `anyCycContcut`: Minimum cyclic content
- `compCycContCut`: Minimum complex cyclic content
- `compCycHighCNContCut`: Minimum complex cyclic content at CN of at least `compCycHighCN`
- `fb_artifact_min_amp_len`: Minimum amplified size kept when foldbacks are judged artifactual
- `ampLenOverMinCN`: Minimum high-CN content

### Copy Number Hierarchy
Three CN thresholds create a hierarchy of amplification strength:
1. `min_amp_cn` (4.5): Basic amplification
2. `sig_amp` (7): Significant amplification
3. `high_amp` (12): High-level amplification

### BFB Detection
BFB classification requires multiple criteria to be met simultaneously:
1. Sufficient foldback read support (`min_fb_read_prop`)
2. Dominant foldback breakpoint weight (`fb_break_weight_prop`)
3. Limited non-foldback content (`max_nonbfb_break_weight`)
4. Strong BFB cycle representation (`min_bfb_cycle_weight_ratio`)
5. Adequate amplification (`min_amp_cn`, `ampLenOverMinCN`)

---

## Notes

- All size parameters are in base pairs (bp)
- All proportion parameters are fractions between 0 and 1
- Copy number parameters are in absolute copy number units
- Parameters marked with command-line override options provide runtime flexibility
- Most parameters have been empirically tuned based on analysis of real cancer genomics data
