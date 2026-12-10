# Merged tRNA evidence from NASE

## NeoNASE tRNA container

The default `trna` command searches the 260 mature human tRNAs and projects the matches onto the 47 merged clusters. The aliases `trna-merged` and `trna-neonase` run the same workflow. It builds OpenMS commit `cc966988c282841f407fd269200025fb55d1c1d7` from the #10945 development series. The classic commands continue to use their original OpenMS binaries, catalogs and RNase-aware decoy generator. The enhanced command selects its own executable, libraries and data directory for each subprocess.

From `data_processing_pipelines/MS-seq`, build and run the image with Docker:

```bash
./docker/build-neonase.sh
docker run --rm -v "$PWD":/data localhost/hrp-ms-seq:neonase-10945 \
    trna /data/sample.mzML --profile 001 --sample-id sample01 \
    --threads 12 --output-dir /data/results/sample01
```

The build script verifies its source selection by exporting the pinned Git object. Set `OPENMS_GIT_DIR` to an existing checkout containing that commit to reuse it. `BUILD_JOBS` controls compiler parallelism, `IMAGE_TAG` selects the local tag, and `CONTAINER_ENGINE=podman` selects Podman. The build downloads public dependencies. Searches run offline.

The default `NASE_tRNA/NASE.ini` matches profile 001. Choose 008 or 015 explicitly for those acquisitions. For other instruments, set the tolerances explicitly or supply a native NeoNASE INI with `--nase-ini` in place of `--profile`.

| Profile | Precursor tolerance (ppm) | Fragment tolerance (ppm) | Precursor isotope offsets | Threads |
| --- | ---: | ---: | --- | ---: |
| 001 | 10 | 10 | 0, 1, 2, 3 | 12 |
| 008 | 10 | 15 | 0, 1, 2, 3, −1 | 8 |
| 015 | 20 | 20 | 0, 1, 2, 3 | 24 |

The presets use RNase T1, the benchmark's 29 variable modification entries, at most two variable modifications per oligo, graph sequence tags, native route scoring, human background exclusion and Percolator rescoring. Backbone coverage is set to zero. The search keeps its spectrum q cutoff at 1 for projection of tied top hits. The projected reports default to a spectrum q cutoff of 0.05. Use `--q-cutoff` to change it. `--precursor-tolerance`, `--product-tolerance`, `--min-coverage` and `--threads` override the selected profile.

The command reads MS2 type annotations from mzML. It runs PeakPickerHiRes on MS level 2 for profile recordings and passes already-centroided recordings directly to NeoNASE. The peak picker preserves MS1 and other MS levels. For missing type annotations, specify `--ms2-type profile` or `--ms2-type centroid` after checking the acquisition. For a file mixing profile and centroid MS2 scans, supply a uniformly centroided mzML. The command records the acquisition decision and input checksums in `provenance.json`.

`completed.json` reports whether Percolator rescored the winners or the native score was used. The pinned engine requires at least 100 decoy winners and checks its fitted model. The search log records its decision. `search.oms` is the input for pooling. The native bedRMod writer requires a registered chemical identity. The enhanced workflow writes its BED files from OMS through the RNOme ambiguity-aware exporters, which can retain labels such as `mxA`. The per-recording `projection/` directory contains the individual mappings, merged-site frequencies and Phase 2 BED. To also write the Figure 6C tracks, pass `--figure6c` to `trna` or `trna-merged-classic`. Use an empty directory for a new run. Use `--resume` with the same inputs, settings and software for an interrupted run.

## Pool saved recordings

Pass each recording once, with a unique sample name. The default reference must match the target accessions and sequences stored in the OMS. Supply the reference and maps explicitly for a search that used a different compatible reference.

To reproduce the Figure 6C comparison, use the sample IDs below when searching each mzML. Store each run in a directory with that ID under `results/`. Use profile 001 for the two 001 recordings, 008 for the two 008 recordings, and 015 for the remaining recording.

```bash
docker run --rm --network none -v "$PWD":/data localhost/hrp-ms-seq:neonase-10945 \
    trna-project --figure6c \
    --input HRP_C_001_tRNA_run1=/data/results/HRP_C_001_tRNA_run1/search.oms \
    --input HRP_C_001_tRNA_run2=/data/results/HRP_C_001_tRNA_run2/search.oms \
    --input HRP_C_008_tRNA_run1=/data/results/HRP_C_008_tRNA_run1/search.oms \
    --input HRP_C_008_tRNA_run2=/data/results/HRP_C_008_tRNA_run2/search.oms \
    --input HRP_C_015_tRNA_run1=/data/results/HRP_C_015_tRNA_run1/search.oms \
    --output-dir /data/projected
```

Omit `--figure6c` for standard pooling. The flag only adds the `phase3/` files. You can run `trna-project --figure6c` later on the same saved OMS files in a new output directory without repeating the searches.

Use `--phase2-ms-bed /data/previous_MS_rRNA_tRNA.bed` to also write a combined Phase 2 input that replaces the nuclear tRNA rows and preserves the other records from the supplied BED.

| Output | Use |
|---|---|
| samples/<sample>/individual_mappings.tsv | Inspect member accessions, oligo and spectrum IDs, member intervals, and each placement's projection. Member intervals are 0-based and end-exclusive. |
| samples/<sample>/spectrum_evidence.tsv and site_observations.tsv | Inspect cluster assignment and site ambiguity independently. |
| merged_site_frequencies_pooled.tsv | Read per-base modification counts and frequencies at 1-based positions on the merged reference. |
| phase2/MS_tRNA.bed and optional phase2/MS_rRNA_tRNA.bed | Input to the Phase 2 harmonizer. BED sites are 0-based and half-open. Scores are 1 minus the minimum supporting PSM q-value to suit the higher-is-better grid. Regenerate tRNA grid thresholds after replacing the MS input and use sequencing BEDs on the same reference. |
| `phase3/<sample>.bed`, `phase3/tRNA_with_multimap.bed` and `phase3/figure6c_omitted_mixed_base_sites.tsv` | Only with `--figure6c`. Fragment coverage, pooled site overlay and omitted mixed-base sites. Fragment bounds are 0-based and inclusive for the figure reader. Scores are PSM q-values. Gaps split projected coverage spans. |

A cluster-specific spectrum has all its best target placements in one assigned cluster. An unassigned placement can prevent that assignment and remains in the individual mappings. For a merged site to contribute to the frequency denominator, the placements must agree on the merged position, fragment offset, member base, and presence or absence of a modification. Each spectrum contributes at most once to a site. When placements disagree on the modification label but agree on its presence, the report counts the modification once and flags the label ambiguity. The frequency is the observed fraction of eligible spectra carrying a modification.

### Fragment coverage and modification localization

A spectrum covers a residue when its tied placements agree on the projected coordinate, fragment offset and member base. If the placements disagree only on modification presence, the residue still contributes to fragment coverage. It contributes to neither the numerator nor the denominator of the site frequency. A true gap in the merged reference splits coverage into separate segments. Alternative clusters remain visible in the multimapper tracks.

For the original oligo length, subtract `start_0based` from `end_exclusive` in `individual_mappings.tsv` for each placement. Phase 2 BED intervals describe sites. Phase 3 fragment bounds describe contiguous spans on the merged reference and can be shorter than the original molecule.

To regenerate corrected tracks from an earlier run, use `trna-project --figure6c` with the saved OMS files and a new output directory. No new search is required.

## Render Figure 6C

First export the tracks with `trna-project --figure6c` as shown above. From the repository root, use the figure environment with pandas, NumPy, Matplotlib, and openpyxl installed.

    python3 figure_generation/figure_06/figure_6c.py \
      --phase3-dir /path/to/projected/phase3 --output tRNA_MS_heatmap.svg

Use --merged-reference to match a custom projection reference. The plot aligns the length-discordant selenocysteine tRNA row to the Sprinzl workbook and displays the calls at merged positions 36 and 39 at Sprinzl positions 34 and 37. The BED and TSV outputs retain merged FASTA coordinates.

## Reference provenance

The files under reference/ are the inputs used for the RNOME revision. The individual FASTA uses Step1_260_seq_hg38-mature-tRNAs_CCA_HisG-1.fa. It adds CCA to the 260 published member sequences and a 5′ G to the His-GTG entry. The 47 merged sequences and cluster membership follow the revised Yuri/Alex reference package. member_to_group.json and group_to_members.json give the same membership in both directions. The supplied tRNA_position_dict_final.json represents member-to-merged positions as 1-based keys and values. Its 26 NaN gaps are stored as JSON null. Three disputed terminal CCA coordinates are retained in the input and reported in uncertain_cca_projections.tsv. Those sites are excluded from the projected counts while the individual alignments remain available.

The output manifest records SHA-256 checksums for the inputs and exported files. The search also records the NASE and DecoyDatabase binary checksums and the search options.

## Classic merged search

Use `trna-merged-classic` to reproduce the earlier 97-position benchmark. For each of the five recordings, choose the corresponding INI under `NASE_tRNA/classic/` and disable the 80% coverage filter with `--min-coverage 0`. Use `trna-project` on those OMS files to pool the results.

```bash
docker run --rm --network none -v "$PWD":/data localhost/hrp-ms-seq:neonase-10945 \
    trna-merged-classic /data/sample.mzML --sample-id sample --output-dir /data/search \
    --nase-ini /opt/hrp-ms-seq/NASE_tRNA/classic/HRP_C_008_4.ini --min-coverage 0
```

The classic profiles are `HRP_C_001_3.ini`, `HRP_C_008_4.ini` and `HRP_C_015_2.ini`. Both merged workflows require target-decoy q-values and `fdr:cutoff=1` to preserve exact-score alternatives. The reporting threshold defaults to `--q-cutoff 0.05`.
