#!/usr/bin/env bash
# Run the same immutable images, tests and resource limits locally and in CI.
set -euo pipefail

if [[ $# -ne 2 ]]; then
  echo "Usage: bash docker/smoke-tests/run-smoke.sh IMAGE_ID OUTPUT_DIRECTORY" >&2
  exit 2
fi
test_id="$1"
repo_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
mkdir -p "$2"
output_dir="$(cd "$2" && pwd)"
image="$(jq -er --arg id "$test_id" '.images[] | select(.id == $id) | .image' "$repo_dir/docker/images.lock")"
docker_cmd=(docker)
if [[ -n "${DOCKER_CONTEXT:-}" ]]; then
  docker_cmd+=(--context "$DOCKER_CONTEXT")
fi
common=(--rm --cpus 2 --memory 8g
  --env OMP_NUM_THREADS=2 --env OPENBLAS_NUM_THREADS=2 --env MKL_NUM_THREADS=2
  --env NUMBA_NUM_THREADS=2 --env MPLBACKEND=Agg --env SMOKE_OUTPUT_DIR=/output
  --mount "type=bind,source=$repo_dir,target=/repo,readonly"
  --mount "type=bind,source=$output_dir,target=/output")

run_check() {
  local name="$1"
  shift
  "${docker_cmd[@]}" run "${common[@]}" --network none "$image" \
    python3 /repo/docker/smoke-tests/resource-run.py \
    --report "/output/$name-resources.json" -- "$@" 2>&1 | tee "$output_dir/$name.log"
}

case "$test_id" in
  roci-python|marg-python)
    run_check "$test_id" python3 "/repo/docker/smoke-tests/$test_id.py" /repo/Atlas_DEMO.h5ad
    ;;
  roci-r|marg-r)
    run_check "$test_id" Rscript --vanilla "/repo/docker/smoke-tests/$test_id.R" /repo/Atlas_DEMO.h5ad
    ;;
  *)
    echo "Unknown image id: $test_id" >&2
    exit 2
    ;;
esac

if [[ "$test_id" == marg-python ]]; then
  # This is the only network-enabled test step, and fetches just the locked 9 MB file.
  "${docker_cmd[@]}" run "${common[@]}" "$image" \
    python3 /repo/docker/smoke-tests/model-smoke.py \
    --model-dir /output/model-cache --download-only 2>&1 | tee "$output_dir/model-download.log"
  run_check model python3 /repo/docker/smoke-tests/model-smoke.py \
    --model-dir /output/model-cache --demo /repo/Atlas_DEMO.h5ad --output-dir /output
  run_check figure python3 /repo/docker/smoke-tests/figure-smoke.py \
    /repo/Atlas_DEMO.h5ad --output-dir /output
fi
