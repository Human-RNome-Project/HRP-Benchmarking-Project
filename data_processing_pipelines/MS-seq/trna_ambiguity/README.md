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

The presets use RNase T1, the benchmark's 29 variable modification entries, at most two variable modifications per oligo, graph sequence tags, native route scoring, human background exclusion and Percolator rescoring. Backbone coverage is set to zero. The search keeps its spectrum q cutoff at 1 for projection of tied top hits. The fragment export applies no additional q-value cutoff. `--precursor-tolerance`, `--product-tolerance`, `--min-coverage` and `--threads` override the selected profile.

The command reads MS2 type annotations from mzML. It runs PeakPickerHiRes on MS level 2 for profile recordings and passes already-centroided recordings directly to NeoNASE. The peak picker preserves MS1 and other MS levels. For missing type annotations, specify `--ms2-type profile` or `--ms2-type centroid` after checking the acquisition. For a file mixing profile and centroid MS2 scans, supply a uniformly centroided mzML. The command records the acquisition decision and input checksums in `provenance.json`.

The search writes `search.oms`, `projection/<sample>.bedrmod` and a projection manifest with SHA-256 checksums. `completed.json` records the rescoring decision. Use an empty directory for a new run. Use `--resume` with the same inputs, settings and software for an interrupted run.

## Fragment bedRMod

The 14 columns follow the classic rRNA writer. Each OMS match needs its own PSM q-value. An unscored alternative never inherits another match’s score. The exporter keeps all scored target matches on assigned references, including multimappers.

- Translate each residue using the supplied member coordinates. Skip unassigned members and residues with null coordinates. Keep the remaining residues at their supplied positions.
- Collapse identical placements of the same match. `unique_mapping` counts distinct merged placements, including separate loci in one cluster. Both loci retain their own rows.
- BED intervals are zero-based and half-open. `frag_start` and `frag_end` are the first and last mapped positions, one-based and inclusive. A gap can make the span longer than the number of observed residues.
- The score is the PSM q-value. Coverage is the rounded precursor intensity, with a minimum of one. Frequency is the rounded percentage of placements at this cluster position carrying this residue code, calculated after merging within each recording and before downstream filters.

## Convert saved recordings

Pass each OMS once with a unique sample name. Use matching reference and map files for a custom search. The following example produces five independent bedRMods in one directory for the consensus command.

```bash
docker run --rm --network none -v "$PWD":/data localhost/hrp-ms-seq:neonase-10945 \
    trna-project \
    --input HRP_C_001_tRNA_run1=/data/results/HRP_C_001_tRNA_run1/search.oms \
    --input HRP_C_001_tRNA_run2=/data/results/HRP_C_001_tRNA_run2/search.oms \
    --input HRP_C_008_tRNA_run1=/data/results/HRP_C_008_tRNA_run1/search.oms \
    --input HRP_C_008_tRNA_run2=/data/results/HRP_C_008_tRNA_run2/search.oms \
    --input HRP_C_015_tRNA_run1=/data/results/HRP_C_015_tRNA_run1/search.oms \
    --output-dir /data/projected
```

Run [consensus](../MS_consensus_creation/README.md) separately, with output outside the sample directory.

```bash
docker run --rm --network none -v "$PWD":/data localhost/hrp-ms-seq:neonase-10945 \
    consensus --tRNA --input-folder /data/projected --out-file /data/consensus.bed \
    --unique-mapping --q-score 0.05 --freq 10 --min-overlap 100 --norm-spectral-count 0
```

Use `--no-unique-mapping` to include multiple placements. The filters operate on the original per-recording frequencies. The old Phase 2 writer and pooled evidence tables have been removed.

## Render Figure 6C

Add `--figure6c` to the conversion in a new directory to generate `phase3/` alongside the unchanged bedRMods. The manuscript tracks use their original tied-spectrum rules and zero-based inclusive coverage spans. These are separate from consensus results. The optional `--q-cutoff` applies only to these tracks and defaults to 0.05.

From the repository root, use the figure environment with pandas, NumPy, Matplotlib, and openpyxl installed.

    python3 figure_generation/figure_06/figure_6c.py \
      --phase3-dir /path/to/projected/phase3 --output tRNA_MS_heatmap.svg

Use --merged-reference to match a custom projection reference. The plot aligns the length-discordant selenocysteine tRNA row to the Sprinzl workbook and displays the calls at merged positions 36 and 39 at Sprinzl positions 34 and 37. The BED and TSV outputs retain merged FASTA coordinates.

## Reference provenance

The files under reference/ are the inputs used for the RNOME revision. The individual FASTA uses Step1_260_seq_hg38-mature-tRNAs_CCA_HisG-1.fa. It adds CCA to the 260 published member sequences and a 5′ G to the His-GTG entry. The 47 merged sequences and cluster membership follow the revised Yuri/Alex reference package. member_to_group.json and group_to_members.json give the same membership in both directions. The supplied tRNA_position_dict_final.json represents member-to-merged positions as 1-based keys and values. Its 26 NaN gaps are stored as JSON null. The bedRMod exporter uses the supplied non-null coordinates, including three disputed terminal CCA coordinates. The optional manuscript tracks retain their original exclusion of these coordinates.

The output manifest records SHA-256 checksums for the inputs and exported files. The search also records the NASE and DecoyDatabase binary checksums and the search options.

## Classic merged search

Use `trna-merged-classic` to reproduce the earlier 97-position benchmark. For each of the five recordings, choose the corresponding INI under `NASE_tRNA/classic/` and disable the 80% coverage filter with `--min-coverage 0`. Use `trna-project` on those OMS files for per-recording merged bedRMods.

```bash
docker run --rm --network none -v "$PWD":/data localhost/hrp-ms-seq:neonase-10945 \
    trna-merged-classic /data/sample.mzML --sample-id sample --output-dir /data/search \
    --nase-ini /opt/hrp-ms-seq/NASE_tRNA/classic/HRP_C_008_4.ini --min-coverage 0
```

The classic profiles are `HRP_C_001_3.ini`, `HRP_C_008_4.ini` and `HRP_C_015_2.ini`. Both merged workflows require target-decoy q-values and `fdr:cutoff=1` to preserve exact-score alternatives.
