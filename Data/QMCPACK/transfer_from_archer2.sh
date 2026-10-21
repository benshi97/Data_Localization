#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REMOTE_HOST="${REMOTE_HOST:-archer_qmc3}"
REMOTE_ROOT="${REMOTE_ROOT:-/mnt/lustre/a2fs-work4/work/e973/e973/bshi_qmc3/Localization}"
DESTINATION_ROOT="${DESTINATION_ROOT:-${SCRIPT_DIR}}"

DRY_RUN=0
J2_ONLY=0
REQUESTED_DATASET=""
STAGING_ROOT=""
COPIED_FILES=0

ALL_DATASETS=(
    LDA_AE
    LDA_BFD
    LDA_ccECP
    LDA_eCEPP
    wB97MV_AE
    wB97MV_ccECP
)

usage() {
    cat <<'EOF'
Usage: transfer_from_archer2.sh [--dataset NAME] [--j2-only] [--dry-run]

Transfer the compact QMCPACK data archive from ARCHER2. By default, all six
datasets are transferred into the directory containing this script. The
LDA_ccECP transfer also includes the separate TM/J2 and DTM/J2 calculations.

Options:
  --dataset NAME  Transfer only one dataset.
  --j2-only       Transfer only the separate LDA/ccECP TM/J2 and DTM/J2 runs.
  --dry-run       Inspect ARCHER2 and report the transfer without copying files.
  -h, --help      Show this help.

Environment overrides:
  REMOTE_HOST       SSH host alias (default: archer_qmc3)
  REMOTE_ROOT       Remote Localization directory
  DESTINATION_ROOT  Local QMCPACK data directory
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

remote_job_for() {
    case "$1" in
        LDA_AE)        printf '%s\n' '26_08_20-LDA_AE' ;;
        LDA_BFD)       printf '%s\n' '26_09_01-LDA_BFD' ;;
        LDA_ccECP)     printf '%s\n' '26_08_19-LDA_ccECP' ;;
        LDA_eCEPP)     printf '%s\n' '26_08_24-LDA_eCEPP' ;;
        wB97MV_AE)     printf '%s\n' '26_08_23-wB97MV_AE' ;;
        wB97MV_ccECP)  printf '%s\n' '26_08_22-wB97MV_ccECP' ;;
        *) die "Unknown dataset: $1" ;;
    esac
}

methods_for() {
    case "$1" in
        LDA_AE|wB97MV_AE)
            printf '%s\n' 'AE'
            ;;
        LDA_BFD|LDA_ccECP|LDA_eCEPP|wB97MV_ccECP)
            printf '%s\n' 'LA TM DTM DLA'
            ;;
        *)
            die "Unknown dataset: $1"
            ;;
    esac
}

pseudopotential_pattern_for() {
    case "$1" in
        LDA_BFD)                    printf '%s\n' '*.BFD.xml' ;;
        LDA_ccECP|wB97MV_ccECP)     printf '%s\n' '*.ccECP.xml' ;;
        LDA_eCEPP)                  printf '%s\n' '*.Andrea_eCEPP.xml' ;;
        LDA_AE|wB97MV_AE)           printf '%s\n' '' ;;
        *) die "Unknown dataset: $1" ;;
    esac
}

expected_system_count_for() {
    case "$1" in
        LDA_AE|wB97MV_AE)           printf '%s\n' '16' ;;
        LDA_BFD|LDA_ccECP|LDA_eCEPP|wB97MV_ccECP)
                                     printf '%s\n' '17' ;;
        *) die "Unknown dataset: $1" ;;
    esac
}

is_all_electron() {
    case "$1" in
        LDA_AE|wB97MV_AE) return 0 ;;
        *) return 1 ;;
    esac
}

systems_from_inventory() {
    local inventory_file="$1"
    local entry system

    while IFS= read -r entry; do
        system="${entry%%/*}"
        case "${system}" in
            W4-17_*) printf '%s\n' "${system}" ;;
        esac
    done < "${inventory_file}" | LC_ALL=C sort -u
}

timesteps_from_inventory() {
    local inventory_file="$1"
    local source_system="$2"
    local method="$3"
    local prefix="${source_system}/${method}_py_dmc_J3_"
    local suffix="/dmc${method}.s001.scalar.dat"
    local entry timestep

    while IFS= read -r entry; do
        case "${entry}" in
            "${prefix}"*"${suffix}")
                timestep="${entry#${prefix}}"
                timestep="${timestep%${suffix}}"
                if [[ "${timestep}" =~ ^[0-9]+([.][0-9]+)?$ ]]; then
                    printf '%s\n' "${timestep}"
                fi
                ;;
        esac
    done < "${inventory_file}" | LC_ALL=C sort -g
}

tm_j2_timesteps_from_inventory() {
    local inventory_file="$1"
    local source_system="$2"
    local jastrow='J2'
    local prefix suffix entry timestep

    [[ "${source_system}" != 'W4-17_h' ]] || jastrow='J1'
    prefix="${source_system}/TM_py_dmc_${jastrow}_"
    suffix='/dmcTM.s001.scalar.dat'

    while IFS= read -r entry; do
        case "${entry}" in
            "${prefix}"*"${suffix}")
                timestep="${entry#${prefix}}"
                timestep="${timestep%${suffix}}"
                if [[ "${timestep}" =~ ^[0-9]+([.][0-9]+)?$ ]]; then
                    printf '%s\n' "${timestep}"
                fi
                ;;
        esac
    done < "${inventory_file}" | LC_ALL=C sort -g
}

dtm_j2_timesteps_from_inventory() {
    local inventory_file="$1"
    local source_system="$2"
    local prefix="${source_system}/DTM_py_dmc_J2_"
    local suffix='/dmcDTM.s001.scalar.dat'
    local entry timestep

    while IFS= read -r entry; do
        case "${entry}" in
            "${prefix}"*"${suffix}")
                timestep="${entry#${prefix}}"
                timestep="${timestep%${suffix}}"
                if [[ "${timestep}" =~ ^[0-9]+([.][0-9]+)?$ ]]; then
                    printf '%s\n' "${timestep}"
                fi
                ;;
        esac
    done < "${inventory_file}" | LC_ALL=C sort -g
}

rewrite_input_paths() {
    local source_file="$1"
    local destination_file="$2"

    sed \
        -e 's#href="../pySCF/c4q.orbs.h5"#href="scf.h5"#g' \
        -e 's#cuspInfo="../cusp/updet.cuspInfo.xml"#cuspInfo="updet.cuspInfo.xml"#g' \
        -e 's#cuspInfo="../cusp/downdet.cuspInfo.xml"#cuspInfo="downdet.cuspInfo.xml"#g' \
        "${source_file}" > "${destination_file}"
}

copy_referenced_pseudopotentials() {
    local input_file="$1"
    local staged_pseudopotentials="$2"
    local destination_system="$3"
    local href source_file
    local count=0

    while IFS= read -r href; do
        [[ -n "${href}" ]] || continue
        source_file="${staged_pseudopotentials}/${href}"
        [[ -s "${source_file}" ]] || die "Missing referenced pseudopotential: ${source_file}"
        cp -p "${source_file}" "${destination_system}/${href}"
        count=$((count + 1))
        COPIED_FILES=$((COPIED_FILES + 1))
    done < <(
        sed -n 's/.*<pseudo[^>]*href="\([^"]*\)".*/\1/p' "${input_file}" | LC_ALL=C sort -u
    )

    (( count > 0 )) || die "No pseudopotentials were referenced by ${input_file}"
}

transfer_dataset() {
    local dataset="$1"
    local remote_job methods_text pp_pattern expected_system_count
    local remote_job_root remote_runs
    local inventory_file pp_inventory_file source_manifest
    local staged_job destination_dataset
    local source_system local_system destination_system
    local method timestep smallest_timestep run_directory
    local source_input destination_input pp_reference_input
    local source_scalar destination_scalar scalar_relative series
    local system_count=0
    local methods=()
    local systems=()
    local timesteps=()

    remote_job="$(remote_job_for "${dataset}")"
    methods_text="$(methods_for "${dataset}")"
    pp_pattern="$(pseudopotential_pattern_for "${dataset}")"
    expected_system_count="$(expected_system_count_for "${dataset}")"
    remote_job_root="${REMOTE_ROOT}/${remote_job}"
    remote_runs="${remote_job_root}/runs"

    read -r -a methods <<< "${methods_text}"

    inventory_file="${STAGING_ROOT}/${dataset}.inventory"
    pp_inventory_file="${STAGING_ROOT}/${dataset}.pseudopotentials"
    source_manifest="${STAGING_ROOT}/${dataset}.files"
    staged_job="${STAGING_ROOT}/${dataset}.stage"
    destination_dataset="${DESTINATION_ROOT}/${dataset}"

    printf '\n[%s] Inspecting %s:%s\n' "${dataset}" "${REMOTE_HOST}" "${remote_runs}"
    ssh "${REMOTE_HOST}" \
        "cd '${remote_runs}' && find . -mindepth 3 -maxdepth 3 -type f \\( -name 'dmc*.s001.scalar.dat' -o -name 'dmc*.s002.scalar.dat' \\) -printf '%P\n' | LC_ALL=C sort" \
        > "${inventory_file}"

    while IFS= read -r source_system; do
        [[ -n "${source_system}" ]] && systems+=("${source_system}")
    done < <(systems_from_inventory "${inventory_file}")

    system_count="${#systems[@]}"
    [[ "${system_count}" -eq "${expected_system_count}" ]] || \
        die "${dataset}: expected ${expected_system_count} systems, found ${system_count}"

    : > "${source_manifest}"

    if [[ -n "${pp_pattern}" ]]; then
        ssh "${REMOTE_HOST}" \
            "cd '${remote_job_root}' && find pseudopotentials -mindepth 1 -maxdepth 1 -type f -name '${pp_pattern}' -printf '%p\n' | LC_ALL=C sort" \
            > "${pp_inventory_file}"
        [[ -s "${pp_inventory_file}" ]] || die "${dataset}: no pseudopotentials matched ${pp_pattern}"
        cat "${pp_inventory_file}" >> "${source_manifest}"
    else
        : > "${pp_inventory_file}"
    fi

    for source_system in "${systems[@]}"; do
        printf 'runs/%s/pySCF/scf.h5\n' "${source_system}" >> "${source_manifest}"

        if is_all_electron "${dataset}"; then
            printf 'runs/%s/cusp/updet.cuspInfo.xml\n' "${source_system}" >> "${source_manifest}"
            printf 'runs/%s/cusp/downdet.cuspInfo.xml\n' "${source_system}" >> "${source_manifest}"
        fi

        for method in "${methods[@]}"; do
            timesteps=()
            while IFS= read -r timestep; do
                [[ -n "${timestep}" ]] && timesteps+=("${timestep}")
            done < <(timesteps_from_inventory "${inventory_file}" "${source_system}" "${method}")

            (( ${#timesteps[@]} > 0 )) || \
                die "${dataset}/${source_system}: no complete ${method} DMC timestep directories found"

            smallest_timestep="${timesteps[0]}"
            run_directory="${method}_py_dmc_J3_${smallest_timestep}"
            printf 'runs/%s/%s/dmc%s.in.xml\n' \
                "${source_system}" "${run_directory}" "${method}" >> "${source_manifest}"

            for timestep in "${timesteps[@]}"; do
                run_directory="${method}_py_dmc_J3_${timestep}"
                printf 'runs/%s/%s/dmc%s.s001.scalar.dat\n' \
                    "${source_system}" "${run_directory}" "${method}" >> "${source_manifest}"
                scalar_relative="${source_system}/${run_directory}/dmc${method}.s002.scalar.dat"
                if grep -Fqx "${scalar_relative}" "${inventory_file}"; then
                    printf 'runs/%s\n' "${scalar_relative}" >> "${source_manifest}"
                fi
            done
        done
    done

    LC_ALL=C sort -u -o "${source_manifest}" "${source_manifest}"
    printf '[%s] Found %s systems and %s source files.\n' \
        "${dataset}" "${system_count}" "$(wc -l < "${source_manifest}" | tr -d ' ')"

    if [[ "${DRY_RUN}" -eq 1 ]]; then
        mkdir -p "${staged_job}"
        rsync --recursive --times --dry-run --files-from="${source_manifest}" \
            "${REMOTE_HOST}:${remote_job_root}/" "${staged_job}/"
        printf '[%s] All source files are present.\n' "${dataset}"
        return
    fi

    mkdir -p "${staged_job}" "${destination_dataset}"
    rsync --recursive --times --files-from="${source_manifest}" \
        "${REMOTE_HOST}:${remote_job_root}/" "${staged_job}/"

    for source_system in "${systems[@]}"; do
        local_system="${source_system}"
        destination_system="${destination_dataset}/${local_system}"
        mkdir -p "${destination_system}"

        cp -p "${staged_job}/runs/${source_system}/pySCF/scf.h5" \
            "${destination_system}/scf.h5"
        COPIED_FILES=$((COPIED_FILES + 1))

        if is_all_electron "${dataset}"; then
            cp -p "${staged_job}/runs/${source_system}/cusp/updet.cuspInfo.xml" \
                "${destination_system}/updet.cuspInfo.xml"
            cp -p "${staged_job}/runs/${source_system}/cusp/downdet.cuspInfo.xml" \
                "${destination_system}/downdet.cuspInfo.xml"
            COPIED_FILES=$((COPIED_FILES + 2))
        fi

        pp_reference_input=""
        for method in "${methods[@]}"; do
            timesteps=()
            while IFS= read -r timestep; do
                [[ -n "${timestep}" ]] && timesteps+=("${timestep}")
            done < <(timesteps_from_inventory "${inventory_file}" "${source_system}" "${method}")

            smallest_timestep="${timesteps[0]}"
            run_directory="${method}_py_dmc_J3_${smallest_timestep}"
            source_input="${staged_job}/runs/${source_system}/${run_directory}/dmc${method}.in.xml"
            destination_input="${destination_system}/dmc${method}.in.xml"
            rewrite_input_paths "${source_input}" "${destination_input}"
            [[ -s "${destination_input}" ]] || die "Empty copied input: ${destination_input}"
            COPIED_FILES=$((COPIED_FILES + 1))

            [[ -n "${pp_reference_input}" ]] || pp_reference_input="${destination_input}"

            for timestep in "${timesteps[@]}"; do
                run_directory="${method}_py_dmc_J3_${timestep}"
                for series in 001 002; do
                    source_scalar="${staged_job}/runs/${source_system}/${run_directory}/dmc${method}.s${series}.scalar.dat"
                    if [[ "${series}" == '001' || -f "${source_scalar}" ]]; then
                        destination_scalar="${destination_system}/dmc${method}_ts${timestep}.s${series}.scalar.dat"
                        cp -p "${source_scalar}" "${destination_scalar}"
                        [[ -s "${destination_scalar}" ]] || die "Empty copied scalar file: ${destination_scalar}"
                        COPIED_FILES=$((COPIED_FILES + 1))
                    fi
                done
            done
        done

        if [[ -n "${pp_pattern}" ]]; then
            copy_referenced_pseudopotentials \
                "${pp_reference_input}" "${staged_job}/pseudopotentials" "${destination_system}"
        fi
    done

    printf '[%s] Transfer and validation complete.\n' "${dataset}"
}

transfer_tm_j2() {
    local remote_job_root="${REMOTE_ROOT}/26_08_26-LDA_ccECP_TM_J2"
    local remote_runs="${REMOTE_ROOT}/26_08_26-LDA_ccECP_TM_J2/runs"
    local inventory_file="${STAGING_ROOT}/LDA_ccECP_TMJ2.inventory"
    local source_manifest="${STAGING_ROOT}/LDA_ccECP_TMJ2.files"
    local staged_job="${STAGING_ROOT}/LDA_ccECP_TMJ2.stage"
    local destination_dataset="${DESTINATION_ROOT}/LDA_ccECP"
    local source_system destination_system jastrow prefix run_directory
    local timestep smallest_timestep scalar_relative series
    local source_input destination_input source_scalar destination_scalar
    local systems=()
    local timesteps=()

    printf '\n[LDA_ccECP/TMJ2] Inspecting %s:%s\n' "${REMOTE_HOST}" "${remote_runs}"
    ssh "${REMOTE_HOST}" \
        "cd '${remote_runs}' && find . -mindepth 3 -maxdepth 3 -type f \\( -name 'dmcTM.s001.scalar.dat' -o -name 'dmcTM.s002.scalar.dat' \\) -printf '%P\n' | LC_ALL=C sort" \
        > "${inventory_file}"

    while IFS= read -r source_system; do
        [[ -n "${source_system}" ]] && systems+=("${source_system}")
    done < <(systems_from_inventory "${inventory_file}")
    [[ "${#systems[@]}" -eq 17 ]] || \
        die "LDA_ccECP/TMJ2: expected 17 systems, found ${#systems[@]}"

    : > "${source_manifest}"
    for source_system in "${systems[@]}"; do
        timesteps=()
        while IFS= read -r timestep; do
            [[ -n "${timestep}" ]] && timesteps+=("${timestep}")
        done < <(tm_j2_timesteps_from_inventory "${inventory_file}" "${source_system}")
        (( ${#timesteps[@]} > 0 )) || \
            die "LDA_ccECP/TMJ2/${source_system}: no completed DMC timesteps found"

        jastrow='J2'
        [[ "${source_system}" != 'W4-17_h' ]] || jastrow='J1'
        prefix="TM_py_dmc_${jastrow}_"
        smallest_timestep="${timesteps[0]}"
        run_directory="${prefix}${smallest_timestep}"
        printf 'runs/%s/%s/dmcTM.in.xml\n' \
            "${source_system}" "${run_directory}" >> "${source_manifest}"

        for timestep in "${timesteps[@]}"; do
            run_directory="${prefix}${timestep}"
            printf 'runs/%s/%s/dmcTM.s001.scalar.dat\n' \
                "${source_system}" "${run_directory}" >> "${source_manifest}"
            scalar_relative="${source_system}/${run_directory}/dmcTM.s002.scalar.dat"
            if grep -Fqx "${scalar_relative}" "${inventory_file}"; then
                printf 'runs/%s\n' "${scalar_relative}" >> "${source_manifest}"
            fi
        done
    done

    LC_ALL=C sort -u -o "${source_manifest}" "${source_manifest}"
    printf '[LDA_ccECP/TMJ2] Found 17 systems and %s source files.\n' \
        "$(wc -l < "${source_manifest}" | tr -d ' ')"

    if [[ "${DRY_RUN}" -eq 1 ]]; then
        mkdir -p "${staged_job}"
        rsync --recursive --times --dry-run --files-from="${source_manifest}" \
            "${REMOTE_HOST}:${remote_job_root}/" "${staged_job}/"
        printf '[LDA_ccECP/TMJ2] All source files are present.\n'
        return
    fi

    mkdir -p "${staged_job}"
    rsync --recursive --times --files-from="${source_manifest}" \
        "${REMOTE_HOST}:${remote_job_root}/" "${staged_job}/"

    for source_system in "${systems[@]}"; do
        destination_system="${destination_dataset}/${source_system}"
        [[ -d "${destination_system}" ]] || \
            die "Missing base LDA_ccECP destination: ${destination_system}"

        timesteps=()
        while IFS= read -r timestep; do
            [[ -n "${timestep}" ]] && timesteps+=("${timestep}")
        done < <(tm_j2_timesteps_from_inventory "${inventory_file}" "${source_system}")

        jastrow='J2'
        [[ "${source_system}" != 'W4-17_h' ]] || jastrow='J1'
        prefix="TM_py_dmc_${jastrow}_"
        smallest_timestep="${timesteps[0]}"
        run_directory="${prefix}${smallest_timestep}"
        source_input="${staged_job}/runs/${source_system}/${run_directory}/dmcTM.in.xml"
        destination_input="${destination_system}/dmcTMJ2.in.xml"
        rewrite_input_paths "${source_input}" "${destination_input}"
        [[ -s "${destination_input}" ]] || die "Empty copied input: ${destination_input}"
        COPIED_FILES=$((COPIED_FILES + 1))

        for timestep in "${timesteps[@]}"; do
            run_directory="${prefix}${timestep}"
            for series in 001 002; do
                source_scalar="${staged_job}/runs/${source_system}/${run_directory}/dmcTM.s${series}.scalar.dat"
                if [[ "${series}" == '001' || -f "${source_scalar}" ]]; then
                    destination_scalar="${destination_system}/dmcTMJ2_ts${timestep}.s${series}.scalar.dat"
                    cp -p "${source_scalar}" "${destination_scalar}"
                    [[ -s "${destination_scalar}" ]] || die "Empty copied scalar file: ${destination_scalar}"
                    COPIED_FILES=$((COPIED_FILES + 1))
                fi
            done
        done
    done

    printf '[LDA_ccECP/TMJ2] Transfer and validation complete.\n'
}

transfer_dtm_j2() {
    local remote_job_root="${REMOTE_ROOT}/26_08_26-LDA_ccECP_TM_J2"
    local remote_runs="${remote_job_root}/runs"
    local inventory_file="${STAGING_ROOT}/LDA_ccECP_DTMJ2.inventory"
    local source_manifest="${STAGING_ROOT}/LDA_ccECP_DTMJ2.files"
    local staged_job="${STAGING_ROOT}/LDA_ccECP_DTMJ2.stage"
    local destination_dataset="${DESTINATION_ROOT}/LDA_ccECP"
    local source_system destination_system timestep run_directory
    local source_input destination_input source_scalar destination_scalar series
    local systems=()
    local timesteps=()

    printf '\n[LDA_ccECP/DTMJ2] Inspecting %s:%s\n' "${REMOTE_HOST}" "${remote_runs}"
    ssh "${REMOTE_HOST}" \
        "cd '${remote_runs}' && find . -mindepth 3 -maxdepth 3 -type f \\( -name 'dmcDTM.s001.scalar.dat' -o -name 'dmcDTM.s002.scalar.dat' \\) -printf '%P\n' | LC_ALL=C sort" \
        > "${inventory_file}"

    while IFS= read -r source_system; do
        [[ -n "${source_system}" ]] && systems+=("${source_system}")
    done < <(systems_from_inventory "${inventory_file}")
    [[ "${systems[*]}" == 'W4-17_n W4-17_n2' ]] || \
        die "LDA_ccECP/DTMJ2: expected W4-17_n and W4-17_n2, found ${systems[*]}"

    : > "${source_manifest}"
    for source_system in "${systems[@]}"; do
        timesteps=()
        while IFS= read -r timestep; do
            [[ -n "${timestep}" ]] && timesteps+=("${timestep}")
        done < <(dtm_j2_timesteps_from_inventory "${inventory_file}" "${source_system}")
        (( ${#timesteps[@]} > 0 )) || \
            die "LDA_ccECP/DTMJ2/${source_system}: no completed DMC timesteps found"

        run_directory="DTM_py_dmc_J2_${timesteps[0]}"
        printf 'runs/%s/%s/dmcDTM.in.xml\n' \
            "${source_system}" "${run_directory}" >> "${source_manifest}"

        for timestep in "${timesteps[@]}"; do
            run_directory="DTM_py_dmc_J2_${timestep}"
            printf 'runs/%s/%s/dmcDTM.s001.scalar.dat\n' \
                "${source_system}" "${run_directory}" >> "${source_manifest}"
            if grep -Fqx "${source_system}/${run_directory}/dmcDTM.s002.scalar.dat" "${inventory_file}"; then
                printf 'runs/%s/%s/dmcDTM.s002.scalar.dat\n' \
                    "${source_system}" "${run_directory}" >> "${source_manifest}"
            fi
        done
    done

    LC_ALL=C sort -u -o "${source_manifest}" "${source_manifest}"
    if [[ "${DRY_RUN}" -eq 1 ]]; then
        mkdir -p "${staged_job}"
        rsync --recursive --times --dry-run --files-from="${source_manifest}" \
            "${REMOTE_HOST}:${remote_job_root}/" "${staged_job}/"
        printf '[LDA_ccECP/DTMJ2] All source files are present.\n'
        return
    fi

    mkdir -p "${staged_job}"
    rsync --recursive --times --files-from="${source_manifest}" \
        "${REMOTE_HOST}:${remote_job_root}/" "${staged_job}/"

    for source_system in "${systems[@]}"; do
        destination_system="${destination_dataset}/${source_system}"
        [[ -d "${destination_system}" ]] || \
            die "Missing base LDA_ccECP destination: ${destination_system}"

        timesteps=()
        while IFS= read -r timestep; do
            [[ -n "${timestep}" ]] && timesteps+=("${timestep}")
        done < <(dtm_j2_timesteps_from_inventory "${inventory_file}" "${source_system}")

        run_directory="DTM_py_dmc_J2_${timesteps[0]}"
        source_input="${staged_job}/runs/${source_system}/${run_directory}/dmcDTM.in.xml"
        destination_input="${destination_system}/dmcDTMJ2.in.xml"
        rewrite_input_paths "${source_input}" "${destination_input}"
        [[ -s "${destination_input}" ]] || die "Empty copied input: ${destination_input}"
        COPIED_FILES=$((COPIED_FILES + 1))

        for timestep in "${timesteps[@]}"; do
            run_directory="DTM_py_dmc_J2_${timestep}"
            for series in 001 002; do
                source_scalar="${staged_job}/runs/${source_system}/${run_directory}/dmcDTM.s${series}.scalar.dat"
                if [[ "${series}" == '001' || -f "${source_scalar}" ]]; then
                    destination_scalar="${destination_system}/dmcDTMJ2_ts${timestep}.s${series}.scalar.dat"
                    cp -p "${source_scalar}" "${destination_scalar}"
                    [[ -s "${destination_scalar}" ]] || die "Empty copied scalar file: ${destination_scalar}"
                    COPIED_FILES=$((COPIED_FILES + 1))
                fi
            done
        done
    done

    printf '[LDA_ccECP/DTMJ2] Transfer and validation complete.\n'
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
        --j2-only)
            J2_ONLY=1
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

if [[ "${J2_ONLY}" -eq 1 && -n "${REQUESTED_DATASET}" ]]; then
    die '--j2-only cannot be combined with --dataset'
elif [[ -n "${REQUESTED_DATASET}" ]]; then
    remote_job_for "${REQUESTED_DATASET}" > /dev/null
    DATASETS=("${REQUESTED_DATASET}")
else
    DATASETS=("${ALL_DATASETS[@]}")
fi

STAGING_ROOT="$(mktemp -d '/tmp/data-localization-transfer.XXXXXX')"
trap cleanup EXIT

if [[ "${J2_ONLY}" -eq 1 ]]; then
    transfer_tm_j2
    transfer_dtm_j2
else
    for dataset in "${DATASETS[@]}"; do
        transfer_dataset "${dataset}"
        if [[ "${dataset}" == 'LDA_ccECP' ]]; then
            transfer_tm_j2
            transfer_dtm_j2
        fi
    done
fi

if [[ "${DRY_RUN}" -eq 1 ]]; then
    printf '\nDry run complete; no files were copied.\n'
else
    printf '\nCopied and validated %s files under %s.\n' "${COPIED_FILES}" "${DESTINATION_ROOT}"
fi
