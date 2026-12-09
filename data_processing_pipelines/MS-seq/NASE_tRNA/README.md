# NeoNASE tRNA searches

The `trna` command runs NeoNASE with the 260 mature human tRNAs and the RNOme cluster and position maps. It centroids profile MS2 spectra with PeakPickerHiRes, passes through centroided MS2, and uses graph sequence tags, route scoring, human background exclusion and Percolator. The native score is retained when the Percolator training requirements or model checks fail. See `completed.json` for the decision on each recording.

Build from the parent MS-seq directory with `./docker/build-neonase.sh`. Run each recording in a separate output directory.

```bash
docker run --rm --network none -v "$PWD":/data localhost/hrp-ms-seq:neonase-10945 \
    trna /data/sample.mzML --profile 001 --sample-id sample01 --output-dir /data/results/sample01
```

Omitting both `--profile` and `--nase-ini` selects `NASE.ini`, which matches profile 001. Choose 008 or 015 explicitly for those acquisitions. Select a custom NeoNASE INI with `--nase-ini`. An optional FASTA supplied positionally or via `--reference-fasta` must match the member and coordinate maps.

The output includes `search.oms`, individual and merged evidence under `projection/samples/` and a Phase 2 input under `projection/phase2/`. Add `--figure6c` to write the optional tracks under `projection/phase3/`. You can also generate them later from saved OMS files with `trna-project --figure6c`. See [profiles and pooling](../trna_ambiguity/README.md#neonase-trna-container) for the full five-recording workflow.

## Reproducing the classic search

Use `trna-classic` for the earlier standalone FASTA workflow. It runs classic NASE with `classic/NASE.ini` (profile 001, 10/10 ppm, 80% backbone coverage) and writes a fragment-level `.bedrmod` for the classic consensus command. The alternate classic INIs are under `NASE_tRNA/classic/`. Explicit precursor and product tolerances are in ppm.

```bash
docker run --rm --network none -v "$PWD":/data localhost/hrp-ms-seq:neonase-10945 \
    trna-classic /data/sample.mzML /data/ref.fasta --output-dir /data/results/classic
```

Use [trna-merged-classic](../trna_ambiguity/README.md#classic-merged-search) for the 260-member classic benchmark with `--min-coverage 0`.
