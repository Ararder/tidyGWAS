#!/usr/bin/env bash
set -euo pipefail

# Portable Apptainer wrapper for developing, testing, and evaluating tidyGWAS.
# Host-specific paths belong in gitignored .env.local (or environment variables),
# never hardcoded in the repository.

REPO_ROOT="$(git rev-parse --show-toplevel 2>/dev/null || pwd)"
GIT_COMMON_DIR="$(git rev-parse --git-common-dir 2>/dev/null || true)"
MAIN_REPO_ROOT=""
if [[ -n "$GIT_COMMON_DIR" ]]; then
  MAIN_REPO_ROOT="$(cd "$GIT_COMMON_DIR/.." 2>/dev/null && pwd || true)"
fi

# Load gitignored .env.local from active worktree or main checkout without
# overriding explicitly exported caller environment variables.
load_env_file() {
  local env_file="$1"
  [[ -f "$env_file" ]] || return 0
  while IFS= read -r line || [[ -n "$line" ]]; do
    [[ -z "$line" || "$line" =~ ^[[:space:]]*# ]] && continue
    if [[ "$line" =~ ^[[:space:]]*([A-Za-z_][A-Za-z0-9_]*)=(.*)$ ]]; then
      local key="${BASH_REMATCH[1]}"
      local val="${BASH_REMATCH[2]}"
      val="${val%\"}"
      val="${val#\"}"
      val="${val%\'}"
      val="${val#\'}"
      if [[ -z "${!key+x}" ]]; then
        export "$key=$val"
      fi
    fi
  done < "$env_file"
}

load_env_file "$REPO_ROOT/.env.local"
if [[ -n "$MAIN_REPO_ROOT" && "$MAIN_REPO_ROOT" != "$REPO_ROOT" ]]; then
  load_env_file "$MAIN_REPO_ROOT/.env.local"
fi

TIDYGWAS_IMAGE="${TIDYGWAS_IMAGE:-docker://arvhar/tidygwas:latest}"
TIDYGWAS_SIF="${TIDYGWAS_SIF:-}"
TIDYGWAS_THREADS="${TIDYGWAS_THREADS:-8}"
TIDYGWAS_NICE="${TIDYGWAS_NICE:-10}"

usage() {
  cat <<USAGE
Usage: $0 <command> [args...]

Commands:
  test [filter]          Run devtools::test() (optionally filtered)
  document               Run devtools::document()
  check                  Run devtools::check(args = c("--no-manual"))
  eval [args...]         Run scripts/eval_pipeline.R inside the container
  refresh-sif [path]     Pull \$TIDYGWAS_IMAGE atomically to \$TIDYGWAS_SIF (or [path])
  rscript <file> [...]   Run an R script inside the container
  exec <cmd...>          Run an arbitrary command inside the container
  info                   Print resolved container/data paths and host load

Environment variables (can be set in gitignored .env.local):
  TIDYGWAS_SIF           Path to Apptainer .sif image
  TIDYGWAS_IMAGE         OCI URI (default: docker://arvhar/tidygwas:latest)
  TIDYGWAS_FULL_DBSNP    Path to full ~25 GB dbSNP155 directory
  TIDYGWAS_EVAL_DATA     Path to real-data evaluation sumstats directory
  TIDYGWAS_EVAL_OUT      Path to evaluation scorecard output directory
  TIDYGWAS_THREADS       Thread cap for OMP/OpenBLAS/Arrow/data.table (default: 8)
  TIDYGWAS_NICE          nice priority (default: 10)
  TIDYGWAS_EXTRA_BINDS   Optional comma-separated extra Apptainer bind paths
USAGE
}

require_apptainer() {
  command -v apptainer >/dev/null 2>&1 || {
    echo "Error: apptainer is not installed or not on PATH." >&2
    exit 1
  }
}

require_sif() {
  if [[ -z "$TIDYGWAS_SIF" ]]; then
    echo "Error: TIDYGWAS_SIF is not set. Set it in .env.local or environment." >&2
    exit 1
  fi
  if [[ ! -f "$TIDYGWAS_SIF" ]]; then
    echo "Error: SIF not found at $TIDYGWAS_SIF. Run '$0 refresh-sif' first." >&2
    exit 1
  fi
}

print_host_status() {
  echo "Host: $(hostname) | $(uptime | sed 's/^ *//')"
  if command -v free >/dev/null 2>&1; then
    free -h | awk 'NR==1 || NR==2 {print}'
  fi
}

run_apptainer() {
  require_apptainer
  require_sif

  local -a binds=("$REPO_ROOT:$REPO_ROOT")
  if [[ -n "$MAIN_REPO_ROOT" && "$MAIN_REPO_ROOT" != "$REPO_ROOT" ]]; then
    binds+=("$MAIN_REPO_ROOT:$MAIN_REPO_ROOT")
  fi

  local -a env_args=(
    --env "OMP_NUM_THREADS=$TIDYGWAS_THREADS"
    --env "OPENBLAS_NUM_THREADS=$TIDYGWAS_THREADS"
    --env "ARROW_NUM_THREADS=$TIDYGWAS_THREADS"
    --env "R_DATATABLE_NUM_THREADS=$TIDYGWAS_THREADS"
    --env "TIDYGWAS_THREADS=$TIDYGWAS_THREADS"
    --env "LC_ALL=C.UTF-8"
    --env "LANG=C.UTF-8"
  )

  for var in TIDYGWAS_FULL_DBSNP TIDYGWAS_EVAL_DATA TIDYGWAS_EVAL_OUT; do
    local val="${!var:-}"
    if [[ -n "$val" ]]; then
      if [[ -e "$val" ]]; then
        binds+=("$val:$val")
      else
        local parent_dir
        parent_dir="$(dirname "$val")"
        [[ -d "$parent_dir" ]] && binds+=("$parent_dir:$parent_dir")
      fi
      env_args+=(--env "$var=$val")
    fi
  done

  if [[ -n "${TIDYGWAS_EXTRA_BINDS:-}" ]]; then
    IFS=, read -r -a extra <<< "$TIDYGWAS_EXTRA_BINDS"
    for b in "${extra[@]}"; do
      [[ -n "$b" ]] && binds+=("$b")
    done
  fi

  local -a bind_args=()
  for b in "${binds[@]}"; do
    bind_args+=(--bind "$b")
  done

  nice -n "$TIDYGWAS_NICE" apptainer exec \
    --cleanenv \
    "${env_args[@]}" \
    "${bind_args[@]}" \
    --pwd "$REPO_ROOT" \
    "$TIDYGWAS_SIF" \
    "$@"
}

cmd="${1:-}"
if [[ -z "$cmd" || "$cmd" == "-h" || "$cmd" == "--help" ]]; then
  usage
  exit 0
fi
shift

case "$cmd" in
  info)
    print_host_status
    echo "REPO_ROOT:           $REPO_ROOT"
    echo "TIDYGWAS_IMAGE:      $TIDYGWAS_IMAGE"
    echo "TIDYGWAS_SIF:        ${TIDYGWAS_SIF:-<unset>}"
    [[ -n "$TIDYGWAS_SIF" && -f "$TIDYGWAS_SIF" ]] && ls -lh "$TIDYGWAS_SIF"
    echo "TIDYGWAS_FULL_DBSNP: ${TIDYGWAS_FULL_DBSNP:-<unset>} (exists: $([[ -n "${TIDYGWAS_FULL_DBSNP:-}" && -d "${TIDYGWAS_FULL_DBSNP:-}" ]] && echo yes || echo no))"
    echo "TIDYGWAS_EVAL_DATA:  ${TIDYGWAS_EVAL_DATA:-<unset>}"
    echo "TIDYGWAS_EVAL_OUT:   ${TIDYGWAS_EVAL_OUT:-<unset>}"
    echo "TIDYGWAS_THREADS:    $TIDYGWAS_THREADS (nice: $TIDYGWAS_NICE)"
    ;;
  refresh-sif)
    require_apptainer
    target="${1:-$TIDYGWAS_SIF}"
    if [[ -z "$target" ]]; then
      echo "Error: pass target path or set TIDYGWAS_SIF." >&2
      exit 1
    fi
    target_dir="$(dirname "$target")"
    mkdir -p "$target_dir"
    export APPTAINER_CACHEDIR="${APPTAINER_CACHEDIR:-$target_dir/.apptainer_cache}"
    export APPTAINER_TMPDIR="${APPTAINER_TMPDIR:-$target_dir/.apptainer_tmp}"
    mkdir -p "$APPTAINER_CACHEDIR" "$APPTAINER_TMPDIR"
    tmp_sif="${target}.tmp.$$"
    trap 'rm -f "$tmp_sif"' EXIT
    echo "Pulling $TIDYGWAS_IMAGE -> $target ..."
    nice -n "$TIDYGWAS_NICE" apptainer pull "$tmp_sif" "$TIDYGWAS_IMAGE"
    mv -f "$tmp_sif" "$target"
    trap - EXIT
    ls -lh "$target"
    ;;
  test)
    if [[ $# -gt 0 ]]; then
      filter="$1"
      run_apptainer Rscript -e "devtools::test(filter = '$filter')"
    else
      run_apptainer Rscript -e "devtools::test()"
    fi
    ;;
  document)
    run_apptainer Rscript -e "devtools::document()"
    ;;
  check)
    run_apptainer Rscript -e "devtools::check(args = c('--no-manual'))"
    ;;
  eval)
    print_host_status
    run_apptainer Rscript scripts/eval_pipeline.R "$@"
    ;;
  rscript)
    [[ $# -gt 0 ]] || { echo "Error: rscript requires a script path." >&2; exit 1; }
    run_apptainer Rscript "$@"
    ;;
  exec)
    [[ $# -gt 0 ]] || { echo "Error: exec requires a command." >&2; exit 1; }
    run_apptainer "$@"
    ;;
  *)
    echo "Error: unknown command '$cmd'" >&2
    usage >&2
    exit 1
    ;;
esac
