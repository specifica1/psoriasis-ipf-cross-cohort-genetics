#!/usr/bin/env bash
set -euo pipefail

REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)
fail() { printf '%s\n' "$*" >&2; exit 2; }
file() { [[ -s "$1" ]] || fail "Missing or empty file: $1"; }
directory() { [[ -d "$1" ]] || fail "Missing directory: $1"; }
tool() { command -v "$1" >/dev/null || fail "Executable not found: $1"; }
absolute() { case "$1" in /*) printf '%s\n' "$1";; *) printf '%s/%s\n' "$REPO" "$1";; esac; }
value() { [[ -n "${!1:-}" ]] || fail "Set $1 in the configuration"; printf '%s\n' "${!1}"; }
path() { local p; p=$(value "$1") || exit $?; absolute "$p"; }
input() { local p; p=$(path "$1") || exit $?; file "$p"; printf '%s\n' "$p"; }
bed_prefix() { file "$1.bed"; file "$1.bim"; file "$1.fam"; }
check_only() { if (( CHECK )); then printf 'Inputs checked.\n'; exit 0; fi; }
init() {
  local usage=$1; shift
  CHECK=0
  case "${1:-}" in
    -h|--help) printf '%s\n' "$usage"; exit 0;;
    --check) CHECK=1; shift;;
  esac
  [[ $# -ge 1 && $# -le 2 ]] || fail "$usage"
  local config
  config=$(absolute "$1"); file "$config"
  MODE=${2:-all}
  # A trusted local Bash settings file.
  source "$config"
  WORK=$(absolute "${WORK_DIR:-work}")
  THREADS=${THREADS:-4}
  [[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || fail "THREADS must be a positive integer"
  PY=${PYTHON:-python3}
  RS=${RSCRIPT:-Rscript}
  export REPO WORK THREADS
  cd "$REPO"
}
