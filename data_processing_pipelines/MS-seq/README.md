# MS-seq Analysis

This directory contains the pipeline modules used to process MS-seq data and identify post-transcriptional RNA modifications across the RNA biotypes rRNA and tRNA. In contrast to the other methods MS-seq technology was not used to analyze poly(A) RNA sequences. With the current technology, the analyzed fragments are too small to align them truthfully to big references, like the whole human transcriptome.

The MS-seq image runs classic NASE for rRNA and NeoNASE for tRNA. The classic fragment-level bedRMod files feed the MS consensus command. For tRNA, pool the NeoNASE OMS files to create the Phase 2 input. Add `--figure6c` to export the Figure 6C tracks as well.

## Overall Pipeline Architecture

```mermaid
graph TD
    A["Raw data (.mzML)"] --> B["rrna or trna-classic"]
    B --> C["Fragments (.bedrmod)"]
    C --> D["consensus"]
    D --> E["Consensus and statistics (.bed)"]
    A --> F["trna (NeoNASE)"]
    F --> G["Per-recording matches (.oms)"]
    G --> H["trna-project"]
    H --> I["Phase 2 MS BED and merged evidence"]
    H -.->|--figure6c| J["Figure 6C tracks"]
```

## Directory Overview

The folder is divided into five main components:

### 1. [`NASE_rRNA/`](NASE_rRNA/) (rRNA-pipeline)
- **Purpose:** rRNA specific generation of digested fragments and their spectra, matching of these spectra with the sample, scoring of the results 
- **Key Features:**
    - Pipeline execution script (see details in [README.md](NASE_rRNA/README.md)).
    - Pipeline Specifications for generation of decoy database and general workflow

### 2. [`NASE_tRNA/`](NASE_tRNA/) (tRNA-pipeline)
- **Purpose:** tRNA specific generation of digested fragments and their spectra, matching of these spectra with the sample, scoring of the results 
- **Key Features:**
    - Pipeline execution script (see details in [README.md](NASE_tRNA/README.md)).
    - Pipeline Specifications for generation of decoy database and general workflow


### 3. [`MS-seq Consensus creation/`](MS_consensus_creation/) (Sample Merging/Filtering pipeline)
- **Purpose:** Filtering and merging of different aligned fragment files to a consensus modification map.
- **Key Features:**
  - Consensus_creation_main python script. Initiates the pipeline (see details in [README.md](MS_consensus_creation/README.md)).

### 4. [`Docker/`](docker/)
- **Purpose:** Provides a docker entry point bash script to utilize the Docker image and MS-seq functions.

### 5. [`OpenMS/`](OpenMS/) (Main MS software bundle)
- **Purpose:** Links to the OpenMS github page. Further Details for developers and scientists to adapt our pipeline and use additional tools.

---

## Getting started

Run the build script from `data_processing_pipelines/MS-seq`. It builds the pinned NeoNASE runtime and the classic OpenMS tools into a single image. The searches can run offline.

```bash
./docker/build-neonase.sh
HRP_MS_SEQ_IMAGE=localhost/hrp-ms-seq:neonase-10945
docker run --rm --network none -v "$PWD":/data "$HRP_MS_SEQ_IMAGE" rrna \
    /data/rrna.mzML /data/rrna.fasta --output-dir /data/results/rRNA
docker run --rm --network none -v "$PWD":/data "$HRP_MS_SEQ_IMAGE" trna \
    /data/trna.mzML --profile 001 --sample-id sample01 --output-dir /data/results/sample01
```

| Command | Search engine | Settings and outputs |
| --- | --- | --- |
| [`rrna`](NASE_rRNA/README.md) | Classic NASE | Defaults to `NASE_rRNA/NASE.ini` (001, 15/14 ppm). Writes fragment bedRMod. |
| [`trna`](NASE_tRNA/README.md) | NeoNASE | Defaults to `NASE_tRNA/NASE.ini` (001, 10/10 ppm). Use `--profile 008` or `--profile 015` for the other acquisitions. Writes OMS, mapping reports, merged frequencies and the Phase 2 BED. |
| [`trna-project`](trna_ambiguity/README.md#pool-saved-recordings) | Reads saved OMS files | Pools the member-level matches on the merged reference. Add `--figure6c` for Phase 3 tracks. |
| `trna-classic` | Classic NASE | Earlier tRNA workflow with a supplied FASTA. Uses `NASE_tRNA/classic/NASE.ini` and writes fragment bedRMod. |
| `trna-merged-classic` | Classic NASE | Uses the 260-member mature reference. Use `--min-coverage 0` for the classic merged benchmark. |
| [`consensus`](MS_consensus_creation/README.md) | Reads classic bedRMod | Writes consensus and statistics BEDs for the supplied samples. |

The command selects the search engine. The classic INIs use 80% backbone coverage. The NeoNASE presets disable that cutoff. Tolerances are precursor/fragment in ppm. Both engines use the RNase-aware DecoyDatabase with an RNA profile.

`trna-merged` and `trna-neonase` are aliases for `trna`. Use a separate output directory per recording and pool saved OMS files with [these instructions](trna_ambiguity/README.md). The default tRNA command uses the bundled mature reference. For the earlier two-positional-argument workflow with a standalone FASTA, use `trna-classic`.

### Classic image

Building the [base Dockerfile](Dockerfile) alone creates a classic-only image. Use `./docker/build-neonase.sh` for NeoNASE tRNA searches. The original published Linux/amd64 image remains available for reproducing historical analyses. Its `trna` command corresponds to `trna-classic` in the new image. A private package requires GHCR authentication.

```bash
docker pull ghcr.io/human-rnome-project/hrp-ms-seq:legacy-export-0bd0798-857ad796@sha256:a8ade7b56ec5c2680a6b4aa556f9ee9c446487ba4666586bfe15d8dbbe6e1e88
```

## Paper Data-Availability
All analyzed samples are available under https://rnome.jgi.lbl.gov/mass_spectrometry/. Corresponding refrences are available under "Add link when available". Which reference, percursor/product-tolerance and further adaptations to the .ini files were used, is documented in the metadatasheet under https://rnome.jgi.lbl.gov/metadata.html HRP_C. Our pipeline only supports .mzML files, in case of other formats (e.g. .mzXML) we refer to the msconvert function of proteowizard (conda install bioconda::proteowizard or https://proteowizard.sourceforge.io/ or https://github.com/ProteoWizard/pwiz).
For the MS-seq Analysis following samples were used:

**rRNA**
- HRP_C_001_1
- HRP_C_002_1
- HRP_C_005_4
- HRP_C_006_4
- HRP_C_014_1

**tRNA**
- HRP_C_001_3
- HRP_C_008_4
- HRP_C_015_2
