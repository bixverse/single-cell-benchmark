#!/usr/bin/env bash
# Usage: [COLD=1|0] [DATA_MOUNT=bind|volume] [DATA_REFRESH=0|1] [INPUT=mtx|h5ad|zarr|dask|dask_zarr|disk] [BIX_KNN=kmknn] [BIX_TSNE_KNN=nndescent] [TAG=suffix] [STEP_TIMEOUT=2700] [R_IMAGE=scbench-r] scripts/run.sh <tool> <dataset>
#   tool: scanpy | scanpy_scbix | cytearc | brisc | omicverse | bixverse_py | seurat_bpcells | seurat_standard | scrapper | bixverse
# omicverse takes INPUT=h5ad (in memory) or INPUT=disk (streams the h5ad).
# WARM=1 reconnects to the on-disk data the last cold run left in the scratch
# volume (bixverse | bixverse_py | seurat_bpcells | cytearc only), so run the cold run first.
# DATA_MOUNT=volume reads the input from a named volume inside the VM
# (scbench-data-<dataset>, filled on first use, DATA_REFRESH=1 refills it)
# instead of the virtiofs bind mount.
# Container is capped like a MacBook Air: 8 cores, 24 GB RAM plus swap.
# A run is killed when no step has finished for STEP_TIMEOUT seconds.
set -euo pipefail
tool="$1"; dataset="$2"
root="$(cd "$(dirname "$0")/.." && pwd)"
# Rosetta in Docker Desktop slows paired vector loads in arm64 containers about 20x
if grep -q '"UseVirtualizationFrameworkRosetta": *true' "$HOME/Library/Group Containers/group.com.docker/settings-store.json" 2> /dev/null; then
  echo "Rosetta is on in Docker Desktop: switch it off before timing anything" >&2; exit 1
fi
mem="${MEM:-24g}"; memswap="${MEMSWAP:-32g}"
warm="${WARM:-0}"; suffix=""; [ "$warm" = 1 ] && suffix="_warm"
out="$root/results/$dataset/$tool${suffix}${TAG:+_$TAG}"
rm -rf "$out"; mkdir -p "$out"

# Parse 10M: Harmony on donor, five cytokines each against PBS, no tSNE
batch_col=sample; dge_col=sample; dge_cases=""; dge_ref=""; tsne=1
case "$dataset" in parse_10m*)
  batch_col=donor; dge_col=cytokine; dge_ref=PBS; tsne=0
  dge_cases=IFN-gamma,IFN-beta,TNF-alpha,IL-4,IL-2 ;;
esac

net=bridge
case "$tool" in
  scanpy) image=scbench-py; cmd=(python /bench/pipelines/scanpy_pipeline.py /data /out) ;;
  scanpy_scbix) image=scbench-scbix; cmd=(python /bench/pipelines/scanpy_pipeline.py /data /out) ;;
  brisc)  image=scbench-brisc; cmd=(python /bench/pipelines/brisc_pipeline.py /data /out) ;;
  # omicverse tracks its users on import, so it gets no network at all
  omicverse) image=scbench-omicverse; net=none; cmd=(python /bench/pipelines/omicverse_pipeline.py /data /out) ;;
  bixverse_py)
    image=scbench-bixverse-py; script=bixverse_pipeline.py; [ "$tsne" = 0 ] && script=bixverse_10m.py; [ "$warm" = 1 ] && script=bixverse_py_warm.py
    cmd=(python "/bench/pipelines/$script" /data /out /scratch) ;;
  cytearc)
    image=scbench-cytearc; script=cytearc_pipeline.py; [ "$warm" = 1 ] && script=cytearc_warm.py
    cmd=(python "/bench/pipelines/$script" /data /out /scratch) ;;
  bixverse) image=scbench-bixverse-r; cmd=(Rscript "/bench/pipelines/bixverse${suffix}.R" /data /out /scratch) ;;
  *)      image="${R_IMAGE:-scbench-r}";  cmd=(Rscript "/bench/pipelines/${tool}${suffix}.R" /data /out /scratch) ;;
esac

# on-disk scratch lives in a volume inside the VM, not a slow bind mount
if [ "$warm" != 1 ]; then
  docker volume rm -f scbench-scratch > /dev/null
  docker volume create scbench-scratch > /dev/null
fi

data_mount="${DATA_MOUNT:-bind}"
data_src="$root/data/$dataset"
if [ "$data_mount" = volume ]; then
  data_src="scbench-data-$dataset"
  [ "${DATA_REFRESH:-0}" = 1 ] && docker volume rm -f "$data_src" > /dev/null
  if ! docker volume inspect "$data_src" > /dev/null 2>&1; then
    docker volume create "$data_src" > /dev/null
    docker run --rm -v "$root/data/$dataset:/src:ro" -v "$data_src:/dst" --entrypoint cp "$image" -a /src/. /dst/ \
      || { docker volume rm -f "$data_src" > /dev/null; exit 1; }
  fi
fi

docker rm -f scbench-run > /dev/null 2>&1 || true

# cold read (COLD=0 skips it): empty the macOS file cache, which backs both the
# bind mount and the VM disk image. Needs a sudoers entry:
#   <user> ALL=(root) NOPASSWD: /usr/sbin/purge
# Input in a volume is also in the VM's page cache, so evict those files too
# (per file, rather than a global drop_caches in a privileged container).
if [ "${COLD:-1}" = 1 ]; then
  sudo -n /usr/sbin/purge || { echo "purge failed: add the sudoers entry or set COLD=0" >&2; exit 1; }
  if [ "$data_mount" = volume ]; then
    docker run --rm -v "$data_src:/data:ro" --entrypoint sh "$image" \
      -c 'for f in /data/*; do dd if="$f" iflag=nocache count=0 status=none; done'
  fi
  # the store a warm run reopens sits in the VM's page cache too
  if [ "$warm" = 1 ]; then
    docker run --rm -v scbench-scratch:/s --entrypoint sh "$image" \
      -c 'sync; find /s -type f -exec dd if={} iflag=nocache count=0 status=none \;'
  fi
fi

# watchdog: steps.csv gains a line per finished step, so its mtime is the end
# of the last step (or the pipeline start)
step_timeout="${STEP_TIMEOUT:-2700}"
(
  start=$(date +%s)
  # $$ is run.sh: stop once it has exited, in case the kill below misses
  while sleep 10 && kill -0 $$ 2> /dev/null; do
    last=$(date -r "$out/steps.csv" +%s 2> /dev/null || echo "$start")
    if [ $(( $(date +%s) - last )) -gt "$step_timeout" ]; then
      touch "$out/TIMEOUT"
      docker kill scbench-run > /dev/null 2>&1
      break
    fi
  done
) &
watchdog=$!

status=0
# /dev/shm at the memory cap, not Docker's 64 MB: brisc reads h5ads into Python
# shared memory, which falls back to a file on disk when /dev/shm is too small
docker run --rm --name scbench-run --network "$net" --cpus=8 --memory="$mem" --memory-swap="$memswap" --shm-size="${SHM:-$mem}" \
  -e BATCH_COL="$batch_col" -e DGE_COL="$dge_col" -e DGE_CASES="$dge_cases" -e DGE_REF="$dge_ref" -e TSNE="$tsne" \
  -e LOAD_ONLY="${LOAD_ONLY:-0}" -e OMP_NUM_THREADS=8 -e OPENBLAS_NUM_THREADS=8 -e RAYON_NUM_THREADS=8 -e NUMBA_NUM_THREADS=8 -e INPUT="${INPUT:-mtx}" -e CHUNK="${CHUNK:-50000}" -e BIX_CSC_GB="${BIX_CSC_GB:-8}" -e BIX_KNN="${BIX_KNN:-nndescent}" -e BIX_TSNE_KNN="${BIX_TSNE_KNN:-kmknn}" -e DGE_METHOD="${DGE_METHOD:-}" -e SCBIX="$([ "$tool" = scanpy_scbix ] && echo 1 || echo 0)" \
  -v "$data_src:/data:ro" \
  -v "$out:/out" \
  -v "$root/pipelines:/bench/pipelines:ro" \
  -v scbench-scratch:/scratch \
  "$image" /out "${cmd[@]}" || status=$?
kill "$watchdog" 2> /dev/null || true
# what the tool left on disk (bixverse's store, BPCells' matrix dirs); input data excluded
docker run --rm -v scbench-scratch:/s --entrypoint du "$image" -sk /s 2> /dev/null | cut -f1 > "$out/scratch_kb" || true
# docker kill, or an OOM kill of the whole container, takes the entrypoint
# with it, so it never writes the exit line. The leading newline ends a
# progress bar left without one
if [ -f "$out/TIMEOUT" ]; then
  printf '\nexit=124\n' >> "$out/log.txt"
elif ! grep -q "^exit=" "$out/log.txt"; then
  printf '\nexit=%s\n' "$status" >> "$out/log.txt"
fi
exit "$status"
