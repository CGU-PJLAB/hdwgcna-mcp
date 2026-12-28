#!/bin/sh
set -eu

build_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd -P)
source_image=${HDWGCNA_DOCKER_IMAGE:-sinnn90/hdwgcna-mcp-app:0.1.2}
baseline_image=${HDWGCNA_BASELINE_IMAGE:-hdwgcna-baseline:0.1.2}
platform=linux/arm64

if [ "$source_image" = "$baseline_image" ]; then
  printf '%s\n' 'Use different tags for the source and baseline images.' >&2
  exit 1
fi
docker version --format '{{.Server.Version}}' >/dev/null
if ! source_platform=$(docker image inspect --format '{{.Os}}/{{.Architecture}}' "$source_image"); then
  printf 'The MCP App source image must already be present locally: %s\n' "$source_image" >&2
  exit 1
fi
if [ "$source_platform" != "$platform" ]; then
  printf 'Source image must be %s; found %s.\n' "$platform" "$source_platform" >&2
  exit 1
fi
source_id=$(docker image inspect --format '{{.Id}}' "$source_image")
tmp_dir=$(mktemp -d "${TMPDIR:-/tmp}/hdwgcna-baseline.XXXXXX")
trap 'rm -rf "$tmp_dir"' EXIT

docker build --platform "$platform" --pull=false --load \
  --iidfile "$tmp_dir/image-id" \
  --build-arg "SOURCE_IMAGE=$source_image" \
  --build-arg "SOURCE_IMAGE_ID=$source_id" "$build_dir"
candidate=$(cat "$tmp_dir/image-id")
if [ "$(docker image inspect --format '{{.Id}}' "$source_image")" != "$source_id" ]; then
  printf '%s\n' 'The source image tag changed during the build.' >&2
  exit 1
fi

inventory() {
  docker run --rm --platform "$platform" --entrypoint Rscript "$1" --vanilla -e '
    packages <- installed.packages(noCache = TRUE)[, c("Package", "Version", "LibPath", "Built"), drop = FALSE]
    packages <- packages[order(packages[, "Package"], packages[, "LibPath"]), , drop = FALSE]
    writeLines(R.version.string)
    write.table(packages, sep = "\t", row.names = FALSE, quote = FALSE)
  '
}
inventory "$source_id" >"$tmp_dir/source-r.tsv"
inventory "$candidate" >"$tmp_dir/baseline-r.tsv"
diff -u "$tmp_dir/source-r.tsv" "$tmp_dir/baseline-r.tsv"

docker run --rm --platform "$platform" --entrypoint /bin/sh "$candidate" -ec '
  test ! -e /opt/hdwgcna
  test ! -e /opt/hdwgcna-release
  if command -v hdwgcna-mcp-app >/dev/null; then exit 1; fi
  python3 -c '"'"'from importlib.util import find_spec; assert all(find_spec(name) is None for name in ("hdwgcna_mcp_app", "fastmcp", "mcp"))'"'"'
  Rscript --vanilla -e '"'"'packages <- c("hdWGCNA", "Seurat", "WGCNA", "corrplot", "enrichR"); for (package in packages) { stopifnot(requireNamespace(package, quietly = TRUE)); cat(package, as.character(packageVersion(package)), "\n") }'"'"'
  pdftoppm -v
'

docker image tag "$candidate" "$baseline_image"
printf 'Matched R and R package inventories with source image %s.\n' "$source_id"
docker image inspect --format '{{index .RepoTags 0}} {{.Id}} {{.Os}}/{{.Architecture}}' "$baseline_image"
