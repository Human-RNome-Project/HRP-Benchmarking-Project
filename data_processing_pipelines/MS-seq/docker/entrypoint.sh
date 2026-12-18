#!/usr/bin/env bash
# Dispatches to an HRP MS-seq pipeline based on the first
# argument, so a single image can process one input file per container run
# (e.g. one HPC array-job task per mzML/sample folder).
set -euo pipefail

PIPELINE_ROOT=/opt/hrp-ms-seq

usage() {
    cat <<'EOF'
Usage: docker run [docker-opts] <image> <mode> [args...]

Modes:
  rrna        Run the rRNA NASE wrapper (NASE_rRNA/run_rRNA_analysis.py)
EOF
    if [[ -x /opt/neonase/bin/NucleicAcidSearchEngine ]]; then
        echo "  trna        Run NeoNASE and write one bedRMod. Use --no-merge for individual tRNAs."
    fi
    cat <<'EOF'
  trna-classic         Run classic NASE on a supplied tRNA FASTA and write bedRMod
  trna-merged-classic  Project classic NASE matches onto mature tRNA clusters
  trna-project Write one bedRMod per saved NASE OMS file
  consensus   Run the consensus creation pipeline (MS_consensus_creation/consensus_creation_main.py)

Add --figure6c to trna, trna-merged-classic or trna-project for Figure 6C tracks.

Any other first argument is executed as-is (e.g. "bash" for an interactive shell).

Run "docker run <image> <mode> help" (or with no further args) to print that
mode's own --help text.

Examples:
  docker run --rm -v "$PWD":/data image rrna /data/sample.mzML /data/ref.fasta \
      --precursor-tolerance 10 --product-tolerance 20 --output-dir /data/results

  docker run --rm -v "$PWD":/data image trna /data/sample.mzML \
      --precursor-tolerance 10 --product-tolerance 20 --output-dir /data/results

  docker run --rm -v "$PWD":/data image trna /data/sample.mzML /data/ref.fasta \
      --no-merge --nase-ini /data/search.ini --output-dir /data/results

  docker run --rm -v "$PWD":/data image consensus \
      --input-folder /data/samples --out-file /data/consensus.bed
EOF
}

if [ "$#" -eq 0 ] || [ "$1" = "-h" ] || [ "$1" = "--help" ] || [ "$1" = "help" ]; then
    usage
    exit 0
fi

mode="$1"
shift

# Forward bare "help"/no-args as --help so the script's own argparse help prints,
# instead of "help" being consumed as a positional argument.
if [ "$#" -eq 0 ] || [ "$1" = "help" ]; then
    set -- --help
fi

case "$mode" in
    rrna|rRNA|NASE_rRNA)
        exec python3 "${PIPELINE_ROOT}/NASE_rRNA/run_rRNA_analysis.py" "$@"
        ;;
    trna|tRNA|NASE_tRNA|trna-merged|trna-neonase)
        if [[ ! -x /opt/neonase/bin/NucleicAcidSearchEngine ]]; then
            echo "$mode requires the NeoNASE image. Build it with ./docker/build-neonase.sh or select trna-classic for classic NASE." >&2
            exit 2
        fi
        exec python3 "${PIPELINE_ROOT}/NASE_tRNA/run_tRNA_analysis.py" "$@"
        ;;
    trna-classic)
        exec python3 "${PIPELINE_ROOT}/NASE_tRNA/run_tRNA_classic.py" "$@"
        ;;
    trna-merged-classic)
        exec python3 "${PIPELINE_ROOT}/trna_ambiguity/container_pipeline.py" "$@"
        ;;
    trna-project)
        exec python3 "${PIPELINE_ROOT}/trna_ambiguity/phase_exports.py" "$@"
        ;;
    consensus|MS_consensus_creation)
        exec python3 "${PIPELINE_ROOT}/MS_consensus_creation/consensus_creation_main.py" "$@"
        ;;
    *)
        exec "$mode" "$@"
        ;;
esac
