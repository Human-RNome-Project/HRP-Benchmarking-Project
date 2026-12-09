#!/usr/bin/env bash
# Build the enhanced image alongside the classic image from this checkout.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
engine=${CONTAINER_ENGINE:-docker}
commit=cc966988c282841f407fd269200025fb55d1c1d7
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
source_repo=${OPENMS_GIT_DIR:-"$work/source"}
if [[ -z ${OPENMS_GIT_DIR:-} ]]; then
    git init -q "$source_repo"
    git -C "$source_repo" fetch --quiet --depth 1 https://github.com/OpenMS/OpenMS.git "$commit"
fi
mkdir "$work/context"
git -C "$source_repo" archive "$commit" | gzip -1 > "$work/context/openms.tar.gz"
runtime="localhost/hrp-neonase-runtime:${commit:0:12}"
classic="localhost/hrp-ms-seq:classic-$(git -C "$root" rev-parse --short HEAD)"
"$engine" build -f "$root/docker/Dockerfile.neonase-runtime" --build-arg "BUILD_JOBS=${BUILD_JOBS:-8}" -t "$runtime" "$work/context"
"$engine" build -f "$root/Dockerfile" -t "$classic" "$root"
"$engine" build -f "$root/docker/Dockerfile.neonase" --build-arg "CLASSIC_IMAGE=$classic" \
    --build-arg "NEONASE_RUNTIME=$runtime" -t "${IMAGE_TAG:-localhost/hrp-ms-seq:neonase-10945}" "$root"
