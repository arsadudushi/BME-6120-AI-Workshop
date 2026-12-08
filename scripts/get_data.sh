#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
repo_path="${MOORE_REPO:-}"

has_inputs() {
  [[ -f "$1/Analysis_Scripts/pdac_genecount.csv.gz" &&
     -f "$1/Analysis_Scripts/pdac_meta.csv" &&
     -f "$1/Analysis_Scripts/updated_intrinsic.csv" &&
     -f "$1/Analysis_Scripts/Tissue_RNA_Atlas.csv.gz" ]]
}

if [[ -z "$repo_path" ]]; then
  for candidate in \
    "$repo_root/moore2025_extended_analysis/2024_ngolab_cfRNA" \
    "$repo_root/external/2024_ngolab_cfRNA"; do
    if has_inputs "$candidate"; then
      repo_path="$candidate"
      break
    fi
  done
fi

if [[ -z "$repo_path" ]]; then
  repo_path="$repo_root/external/2024_ngolab_cfRNA"
fi

if [[ ! -e "$repo_path" ]]; then
  mkdir -p "$(dirname "$repo_path")"
  git clone --depth 1 \
    https://github.com/ohsu-cedar-comp-hub/2024_ngolab_cfRNA.git \
    "$repo_path"
fi

if ! has_inputs "$repo_path"; then
  printf 'Required Moore analysis inputs are missing from %s\n' "$repo_path" >&2
  exit 1
fi

printf '%s\n' "$repo_path"
