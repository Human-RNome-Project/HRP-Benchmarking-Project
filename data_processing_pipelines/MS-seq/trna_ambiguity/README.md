# Merged tRNA evidence from NASE

The MS-seq image provides two commands. **trna-merged** searches the 260 mature human tRNA entries with the image's pinned NASE, retains the native member-level results, and projects the OMS matches onto the merged reference. **trna-project** projects one or more saved NASE OMS files without repeating the search.

## Search one recording

From the MS-seq directory, build the image and run with the INI appropriate for the recording.

    docker build -t hrp-ms-seq:local .
    docker run --rm --network none -v "$PWD/data:/data" hrp-ms-seq:local \
      trna-merged /data/sample.mzML --sample-id sample --output-dir /data/search \
      --nase-ini /opt/hrp-ms-seq/NASE_tRNA/HRP_C_008_4.ini

The search writes the native NASE files and places the merged reports under search/projection/. Use an empty output directory for a new search. Use --resume with the same inputs and settings to resume an interrupted run. Search parameters come from the specified INI, with explicit flags applied as overrides. Leave NASE fdr:cutoff at 1 so the OMS retains exact-score alternatives that lack an individual q-value. Control the reporting threshold with --q-cutoff, which defaults to 0.05. If using a previously saved OMS, the reporting step requires that those alternatives were retained at search time.

## Pool saved recordings

Pass each recording once, with a unique sample name. The default reference must match the target accessions and sequences stored in the OMS. Supply the reference and maps explicitly for a search that used a different compatible reference.

    docker run --rm --network none -v "$PWD/data:/data" hrp-ms-seq:local \
      trna-project --input sample1=/data/search1/search.oms \
      --input sample2=/data/search2/search.oms --output-dir /data/projected

Use --phase2-ms-bed /data/previous_MS_rRNA_tRNA.bed to also write a combined Phase 2 input that replaces the nuclear tRNA rows and preserves the other records from the supplied BED.

| Output | Use |
|---|---|
| samples/<sample>/individual_mappings.tsv | Inspect member accessions, oligo and spectrum IDs, member intervals, and each placement's projection. Member intervals are 0-based and end-exclusive. |
| samples/<sample>/spectrum_evidence.tsv and site_observations.tsv | Inspect cluster assignment and site ambiguity independently. |
| merged_site_frequencies_pooled.tsv | Read per-base modification counts and frequencies at 1-based positions on the merged reference. |
| phase2/MS_tRNA.bed and optional phase2/MS_rRNA_tRNA.bed | Input to the Phase 2 harmonizer. BED sites are 0-based and half-open. Scores are 1 minus the minimum supporting PSM q-value to suit the higher-is-better grid. Regenerate tRNA grid thresholds after replacing the MS input and use sequencing BEDs on the same reference. |
| phase3/<sample>.bed and phase3/tRNA_with_multimap.bed | Fragment coverage and pooled site overlay for Figure 6C. Fragment bounds are 0-based and inclusive for the figure reader. Scores are PSM q-values. Gaps split projected coverage spans. |

A cluster-specific spectrum has all its best target placements in one assigned cluster. An unassigned placement can prevent that assignment and remains in the individual mappings. For a merged site to contribute to the frequency denominator, the placements must agree on the merged position, fragment offset, member base, and presence or absence of a modification. Each spectrum contributes at most once to a site. When placements disagree on the modification label but agree on its presence, the report counts the modification once and flags the label ambiguity. The frequency is the observed fraction of eligible spectra carrying a modification.

## Render Figure 6C

From the repository root, use the figure environment with pandas, NumPy, Matplotlib, and openpyxl installed.

    python3 figure_generation/figure_06/figure_6c.py \
      --phase3-dir /path/to/projected/phase3 --output tRNA_MS_heatmap.svg

Use --merged-reference to match a custom projection reference. The plot aligns the length-discordant selenocysteine tRNA row to the Sprinzl workbook and displays the calls at merged positions 36 and 39 at Sprinzl positions 34 and 37. The BED and TSV outputs retain merged FASTA coordinates.

## Reference provenance

The files under reference/ are the inputs used for the RNOME revision. The individual FASTA uses Step1_260_seq_hg38-mature-tRNAs_CCA_HisG-1.fa. It adds CCA to the 260 published member sequences and a 5′ G to the His-GTG entry. The 47 merged sequences and cluster membership follow the revised Yuri/Alex reference package. member_to_group.json and group_to_members.json give the same membership in both directions. The supplied tRNA_position_dict_final.json represents member-to-merged positions as 1-based keys and values. Its 26 NaN gaps are stored as JSON null. Three disputed terminal CCA coordinates are retained in the input and reported in uncertain_cca_projections.tsv. Those sites are excluded from the projected counts while the individual alignments remain available.

The output manifest records SHA-256 checksums for the inputs and exported files. The search also records the NASE and DecoyDatabase binary checksums and the search options.
