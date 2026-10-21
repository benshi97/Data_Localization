#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REMOTE_HOST="${REMOTE_HOST:-archer_qmc3}"
REMOTE_ROOT="${REMOTE_ROOT:-/mnt/lustre/a2fs-work4/work/e973/e973/bshi_qmc3/Localization/26_08_25-Turbo_TM}"
DESTINATION_ROOT="${DESTINATION_ROOT:-${SCRIPT_DIR}}"

DRY_RUN=0
REQUESTED_DATASET=""
STAGING_ROOT=""
COPIED_FILES=0

ALL_DATASETS=(
    LDA_ccECP_ExpJ3_3e-5
    LDA_ccECP_PadeJ3_3e-5
    LDA_ccECP_ExpJ4_3e-5
    LDA_ccECP_ExpJ3_DTM
    LDA_ccECP_PadeJ3_DTM
    LDA_ccECP_ExpJ4_DTM
)

usage() {
    cat <<'EOF'
Usage: transfer_from_archer2.sh [--dataset NAME] [--dry-run]

Transfer the compact TurboRVB TM/DTM archive from ARCHER2. Only finalized
production calculations from the selected workflow are copied. Results are
flattened into one W4-17_* directory per system. One fort.10, pseudo.dat, and
datasfn_1.input are retained per system.

Datasets:
  LDA_ccECP_ExpJ3
  LDA_ccECP_ExpJ3_3e-5
  LDA_ccECP_ExpJ3_DTM
  LDA_ccECP_PadeJ3_DTM
  LDA_ccECP_ExpJ4_DTM
  LDA_ccECP_PadeJ3
  LDA_ccECP_PadeJ3_3e-5
  LDA_ccECP_ExpJ4
  LDA_ccECP_ExpJ4_3e-5

Options:
  --dataset NAME  Transfer only one dataset.
  --dry-run       Inspect and validate ARCHER2 without copying files locally.
  -h, --help      Show this help.

Environment overrides:
  REMOTE_HOST       SSH host alias (default: archer_qmc3)
  REMOTE_ROOT       Remote 26_08_25-Turbo_TM directory
  DESTINATION_ROOT  Local TurboRVB data directory
EOF
}

die() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

cleanup() {
    if [[ -n "${STAGING_ROOT}" && -d "${STAGING_ROOT}" ]]; then
        rm -rf -- "${STAGING_ROOT}"
    fi
}

remote_tree_for() {
    case "$1" in
        LDA_ccECP_ExpJ3)   printf '%s\n' 'qmc_results' ;;
        LDA_ccECP_ExpJ3_3e-5) printf '%s\n' 'qmc_results' ;;
        LDA_ccECP_ExpJ3_DTM) printf '%s\n' 'qmc_results' ;;
        LDA_ccECP_PadeJ3)  printf '%s\n' 'qmc_results_padeJ3' ;;
        LDA_ccECP_PadeJ3_3e-5) printf '%s\n' 'qmc_results_padeJ3' ;;
        LDA_ccECP_PadeJ3_DTM) printf '%s\n' 'qmc_results_padeJ3' ;;
        LDA_ccECP_ExpJ4)   printf '%s\n' 'qmc_results_J4' ;;
        LDA_ccECP_ExpJ4_3e-5) printf '%s\n' 'qmc_results_J4' ;;
        LDA_ccECP_ExpJ4_DTM) printf '%s\n' 'qmc_results_J4' ;;
        *) die "Unknown dataset: $1" ;;
    esac
}

workflow_for() {
    case "$1" in
        LDA_ccECP_ExpJ3_DTM|LDA_ccECP_PadeJ3_DTM|LDA_ccECP_ExpJ4_DTM)
            printf '%s\n' 'lrdmc-workflow-dlatm-3e-5'
            ;;
        LDA_ccECP_ExpJ3_3e-5|LDA_ccECP_PadeJ3_3e-5|LDA_ccECP_ExpJ4_3e-5)
            printf '%s\n' 'lrdmc-workflow-tmove-3e-5'
            ;;
        *)                    printf '%s\n' 'lrdmc-workflow-tmove' ;;
    esac
}

systems_for() {
    # Discover every available system rather than retaining a completion snapshot.
    printf '%s\n' 'ALL'
}

inspect_remote_dataset() {
    local remote_dataset_root="$1"
    local records_file="$2"
    local workflow="$3"
    local selected_systems="$4"

    ssh "${REMOTE_HOST}" bash -s -- \
        "${remote_dataset_root}" "${workflow}" "${selected_systems}" \
        > "${records_file}" <<'REMOTE_SCRIPT'
set -euo pipefail

dataset_root="$1"
workflow="$2"
selected_systems="$3"
cd "${dataset_root}"
previous_complete_system=''

while IFS= read -r result; do
    result="${result#./}"
    source_system="${result%%/*}"
    if [[ "${selected_systems}" != 'ALL' && \
          ",${selected_systems}," != *",${source_system},"* ]]; then
        continue
    fi
    run_dir="${result%/fort.21.1}"
    alat_dir="${run_dir##*/}"
    case "${alat_dir}" in
        alat_-0.1|alat_-0.15|alat_-0.2|alat_-0.25|alat_-0.3) ;;
        *) continue ;;
    esac
    status='incomplete'

    for output in "${run_dir}"/out_fn_[1-9]*; do
        if [[ -f "${output}" ]] && grep -Fq 'Before finalizeall' "${output}"; then
            status='complete'
            break
        fi
    done

    sample_bins="$(wc -l < "${result}" | tr -d ' ')"
    printf 'STATUS\t%s\t%s\t%s\n' "${status}" "${sample_bins}" "${result}"

    [[ "${status}" == 'complete' ]] || continue

    for required in fort.10 pseudo.dat; do
        [[ -s "${run_dir}/${required}" ]] || {
            printf 'Missing required file: %s/%s\n' "${run_dir}" "${required}" >&2
            exit 1
        }
    done

    printf 'SOURCE\t%s\n' "${result}"
    for source_file in \
        "${run_dir}/fort.10" \
        "${run_dir}/pseudo.dat"; do
        [[ -f "${source_file}" ]] || continue
        printf 'SOURCE\t%s\n' "${source_file}"
    done

    if [[ "${source_system}" != "${previous_complete_system}" ]]; then
        [[ -s "${run_dir}/datasfn_1.input" ]] || {
            printf 'Missing required file: %s/datasfn_1.input\n' "${run_dir}" >&2
            exit 1
        }
        printf 'SOURCE\t%s/datasfn_1.input\n' "${run_dir}"
        previous_complete_system="${source_system}"
    fi
done < <(
    find . -mindepth 4 -maxdepth 4 -type f \
        -path "./W4-17_*/${workflow}/alat_*/fort.21.1" \
        -print | LC_ALL=C sort
)
REMOTE_SCRIPT
}

report_inventory() {
    local dataset="$1"
    local records_file="$2"
    local found_count complete_count incomplete_count system_count

    found_count="$(awk -F '\t' '$1 == "STATUS" {count++} END {print count+0}' "${records_file}")"
    complete_count="$(awk -F '\t' '$1 == "STATUS" && $2 == "complete" {count++} END {print count+0}' "${records_file}")"
    incomplete_count="$(awk -F '\t' '$1 == "STATUS" && $2 == "incomplete" {count++} END {print count+0}' "${records_file}")"
    system_count="$(awk -F '\t' '$1 == "STATUS" && $2 == "complete" {split($4, p, "/"); print p[1]}' "${records_file}" | LC_ALL=C sort -u | wc -l | tr -d ' ')"

    (( found_count > 0 )) || die "${dataset}: no fort.21.1 files found"
    printf '[%s] Found %s finalized production results in %s systems; %s initialized results are incomplete.\n' \
        "${dataset}" "${complete_count}" "${system_count}" "${incomplete_count}"

    if [[ "${dataset}" == 'LDA_ccECP_ExpJ3' || \
            "${dataset}" == 'LDA_ccECP_PadeJ3' ]]; then
        [[ "${complete_count}" -eq 85 && "${system_count}" -eq 17 ]] || \
            die "${dataset}: expected 85 finalized results in 17 systems"
    fi

    if (( incomplete_count > 0 )); then
        printf '[%s] Skipping calculations without a finalized production run:\n' "${dataset}"
        awk -F '\t' '$1 == "STATUS" && $2 == "incomplete" {
            printf "  - %s (%s initial samples)\n", $4, $3
        }' "${records_file}"
    fi
}

copy_dataset() {
    local dataset="$1"
    local remote_tree remote_dataset_root workflow selected_systems records_file source_manifest
    local staged_dataset destination_dataset systems_file system_results
    local source_system reference_result reference_run source_result run_dir
    local alat_dir
    local complete_count

    remote_tree="$(remote_tree_for "${dataset}")"
    remote_dataset_root="${REMOTE_ROOT}/${remote_tree}"
    workflow="$(workflow_for "${dataset}")"
    selected_systems="$(systems_for "${dataset}")"
    records_file="${STAGING_ROOT}/${dataset}.records"
    source_manifest="${STAGING_ROOT}/${dataset}.sources"
    staged_dataset="${STAGING_ROOT}/${dataset}.stage"
    destination_dataset="${DESTINATION_ROOT}/${dataset}"
    systems_file="${STAGING_ROOT}/${dataset}.systems"

    printf '\n[%s] Inspecting %s:%s\n' "${dataset}" "${REMOTE_HOST}" "${remote_dataset_root}"
    inspect_remote_dataset \
        "${remote_dataset_root}" "${records_file}" "${workflow}" "${selected_systems}"
    report_inventory "${dataset}" "${records_file}"

    awk -F '\t' '$1 == "SOURCE" {print $2}' "${records_file}" | \
        LC_ALL=C sort -u > "${source_manifest}"
    complete_count="$(awk -F '\t' '$1 == "STATUS" && $2 == "complete" {count++} END {print count+0}' "${records_file}")"

    if (( complete_count == 0 )); then
        printf '[%s] Nothing to transfer.\n' "${dataset}"
        return
    fi

    if [[ "${DRY_RUN}" -eq 1 ]]; then
        mkdir -p "${staged_dataset}"
        rsync --recursive --times --dry-run --files-from="${source_manifest}" \
            "${REMOTE_HOST}:${remote_dataset_root}/" "${staged_dataset}/"
        printf '[%s] All files for finalized calculations are present.\n' "${dataset}"
        return
    fi

    mkdir -p "${staged_dataset}" "${destination_dataset}"
    rsync --recursive --times --files-from="${source_manifest}" \
        "${REMOTE_HOST}:${remote_dataset_root}/" "${staged_dataset}/"

    awk -F '\t' '$1 == "STATUS" && $2 == "complete" {
        split($4, p, "/"); print p[1]
    }' "${records_file}" | LC_ALL=C sort -u > "${systems_file}"

    {
        printf 'status\tsystem\talat\tsample_bins\tlocal_result\tsource_result\n'
        awk -F '\t' -v host="${REMOTE_HOST}" -v root="${remote_dataset_root}" '
            $1 == "STATUS" {
                split($4, p, "/")
                alat=p[3]
                sub(/^alat_/, "", alat)
                local_result="-"
                if ($2 == "complete") {
                    local_result=p[1] "/fort_alat_" alat ".21.1"
                }
                printf "%s\t%s\t%s\t%s\t%s\t%s:%s/%s\n", \
                    $2, p[1], alat, $3, local_result, host, root, $4
            }
        ' "${records_file}"
    } > "${STAGING_ROOT}/${dataset}.transfer_manifest.tsv"

    while IFS= read -r source_system; do
        [[ -n "${source_system}" ]] || continue
        system_results="${STAGING_ROOT}/${dataset}.${source_system}.results"
        awk -F '\t' -v prefix="${source_system}/" '
            $1 == "STATUS" && $2 == "complete" && index($4, prefix) == 1 {print $4}
        ' "${records_file}" | LC_ALL=C sort > "${system_results}"

        reference_result="$(sed -n '1p' "${system_results}")"
        [[ -n "${reference_result}" ]] || die "${dataset}/${source_system}: no finalized results"
        reference_run="${staged_dataset}/${reference_result%/fort.21.1}"
        mkdir -p "${destination_dataset}/${source_system}"

        while IFS= read -r source_result; do
            run_dir="${staged_dataset}/${source_result%/fort.21.1}"
            cmp -s "${reference_run}/fort.10" "${run_dir}/fort.10" || \
                die "${dataset}/${source_system}: fort.10 differs between lattice spacings"
            cmp -s "${reference_run}/pseudo.dat" "${run_dir}/pseudo.dat" || \
                die "${dataset}/${source_system}: pseudo.dat differs between lattice spacings"
        done < "${system_results}"

        cp -p "${reference_run}/fort.10" "${destination_dataset}/${source_system}/fort.10"
        cp -p "${reference_run}/pseudo.dat" "${destination_dataset}/${source_system}/pseudo.dat"
        cp -p "${reference_run}/datasfn_1.input" \
            "${destination_dataset}/${source_system}/datasfn_1.input"
        COPIED_FILES=$((COPIED_FILES + 3))

        while IFS= read -r source_result; do
            run_dir="${staged_dataset}/${source_result%/fort.21.1}"
            alat_dir="${run_dir##*/}"

            cp -p "${run_dir}/fort.21.1" \
                "${destination_dataset}/${source_system}/fort_${alat_dir}.21.1"
            COPIED_FILES=$((COPIED_FILES + 1))

        done < "${system_results}"
    done < "${systems_file}"

    cp -p "${STAGING_ROOT}/${dataset}.transfer_manifest.tsv" \
        "${destination_dataset}/transfer_manifest.tsv"
    COPIED_FILES=$((COPIED_FILES + 1))
    printf '[%s] Transfer complete.\n' "${dataset}"
}

while (( $# > 0 )); do
    case "$1" in
        --dataset)
            (( $# >= 2 )) || die '--dataset requires a name'
            REQUESTED_DATASET="$2"
            shift 2
            ;;
        --dry-run)
            DRY_RUN=1
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            die "Unknown argument: $1"
            ;;
    esac
done

if [[ -n "${REQUESTED_DATASET}" ]]; then
    remote_tree_for "${REQUESTED_DATASET}" >/dev/null
    DATASETS=("${REQUESTED_DATASET}")
else
    DATASETS=("${ALL_DATASETS[@]}")
fi

command -v ssh >/dev/null || die 'ssh is required'
command -v rsync >/dev/null || die 'rsync is required'

STAGING_ROOT="$(mktemp -d "${TMPDIR:-/tmp}/turborvb-transfer.XXXXXX")"
trap cleanup EXIT

for dataset in "${DATASETS[@]}"; do
    copy_dataset "${dataset}"
done

if [[ "${DRY_RUN}" -eq 1 ]]; then
    printf '\nDry run complete; no local data files were changed.\n'
else
    printf '\nCopied %s files into %s.\n' "${COPIED_FILES}" "${DESTINATION_ROOT}"
fi
