#!/usr/bin/env bash
# Usage: [COLD=1|0] [KEEP_SCRATCH=0|1] [WARM=0|1] [PYENV=<venv>] [TOOL=r|py] [BACKEND=wgpu|mlx|cpu] [BIX_KNN=kmknn] [BIX_TSNE_KNN=kmknn] scripts/run_native.sh <dataset>
# Runs bixverse on the host: bixverse_gpu.R on Metal via wgpu or, with
# BACKEND=mlx, MLX (needs bixverse.gpu built against mlx-c); BACKEND=cpu runs
# the Docker CPU pipeline bixverse.R natively, the control for the GPU rows.
# TOOL=py runs bixverse_pipeline.py with the same backends instead, from two
# venvs (PyPI wheels; the MLX twins are never in a wheel, so pyenv-mlx carries
# bixverse-gpu built from the py-v0.7.0 tag with --features mlx):
#   uv venv pyenv --python 3.12
#   uv pip install --python pyenv "bixverse[embed]==0.7.0" bixverse-gpu==0.7.0 manifolds-rs==0.11.0
#   uv venv pyenv-mlx --python 3.12 && <same install into pyenv-mlx>, then from
#   bixverse-rs python/gpu at py-v0.7.0:
#   uvx maturin build --release --features mlx --out <dir>
#   uv pip install --python pyenv-mlx --reinstall --no-deps <dir>/*.whl
# PYENV overrides the venv. KEEP_SCRATCH=1 leaves the store in scratch_native/
# after the run; WARM=1 (bixverse_10m.py only) reopens it instead of loading,
# and keeps it.
# No memory cap on macOS. RSS of the R or Python process is sampled once a second instead
# of cgroup anon memory; it includes resident file-mapped pages, so the tables
# take the peak footprint that /usr/bin/time -l reports instead.
set -uo pipefail
dataset="$1"
root="$(cd "$(dirname "$0")/.." && pwd)"
backend="${BACKEND:-wgpu}"
case "$backend" in
  mlx) run=bixverse_mlx; script=bixverse_gpu.R ;;
  cpu) run=bixverse_native; script=bixverse.R ;;
  *)   run=bixverse_gpu; script=bixverse_gpu.R ;;
esac
cmd=(Rscript "$root/pipelines/$script")
if [ "${TOOL:-r}" = py ]; then
  run="${run/bixverse_/bixverse_py_}"
  venv="$root/pyenv"; [ "$backend" = mlx ] && venv="$root/pyenv-mlx"
  venv="${PYENV:-$venv}"
  py=bixverse_pipeline.py; [ "$dataset" = parse_10m ] && py=bixverse_10m.py
  cmd=("$venv/bin/python" "$root/pipelines/$py")
fi
out="$root/results/$dataset/$run"
scratch="$root/scratch_native"
rm -rf "$out"; [ "${WARM:-0}" = 1 ] || rm -rf "$scratch"; mkdir -p "$out" "$scratch"

# cold read: empty the macOS file cache (COLD=0 skips it).
# Needs a sudoers entry: <user> ALL=(root) NOPASSWD: /usr/sbin/purge
if [ "${COLD:-1}" = 1 ]; then
  sudo -n /usr/sbin/purge || { echo "purge failed: add the sudoers entry or set COLD=0" >&2; exit 1; }
fi

BACKEND="$backend" BIX_CSC_GB="${BIX_CSC_GB:-8}" BIX_KNN="${BIX_KNN:-nndescent}" BIX_TSNE_KNN="${BIX_TSNE_KNN:-kmknn}" \
  R_LIBS="$root/rlib" RAYON_NUM_THREADS=8 OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 BENCH_DIR="$root" /usr/bin/time -l \
  "${cmd[@]}" "$root/data/$dataset" "$out" "$scratch" \
  > "$out/log.txt" 2>&1 &
pid=$!
echo "t,anon_bytes,file_bytes,swap_bytes" > "$out/mem.csv"
while kill -0 "$pid" 2> /dev/null; do
  rss=$(ps -o rss= -p "$(pgrep -P "$pid" -n 2>/dev/null || echo "$pid")" 2>/dev/null | tr -d ' ')
  echo "$(python3 -c 'import time; print(time.time())'),$(( ${rss:-0} * 1024 )),0,0" >> "$out/mem.csv"
  sleep 1
done
wait "$pid"; status=$?
echo "exit=$status" >> "$out/log.txt"
du -sk "$scratch" | cut -f1 > "$out/scratch_kb"
[ "${KEEP_SCRATCH:-0}" = 1 ] || [ "${WARM:-0}" = 1 ] || rm -rf "$scratch"
