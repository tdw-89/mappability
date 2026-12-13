#!/bin/bash
#SBATCH -J check-containers
#SBATCH -p cpu
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 01:00:00
#SBATCH -o check_containers-%j.out
#SBATCH -e check_containers-%j.err
#
# Pull the unified pipeline container and assert the commands this pipeline runs.
# Both a Slurm batch script and an ordinary shell script:
#
#   sbatch containers/check_containers.sh      # Unity
#   ./containers/check_containers.sh           # anywhere with docker
#
#   --runtime docker|apptainer|singularity     default: auto-detect
#   CONTAINER_UNIMAP=...                       override image
#
# Keep the default below in step with params.container_unimap in nextflow.config.

set -uo pipefail

CONTAINER_UNIMAP="${CONTAINER_UNIMAP:-ghcr.io/tdw-89/unimap:0.3.0}"

RUNTIME=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --runtime) RUNTIME="$2"; shift 2 ;;
        -h|--help) sed -n '/^# Pull the unified/,/^# Keep the default/p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *)         echo "unknown argument: $1" >&2; exit 2 ;;
    esac
done
if [[ -z "${RUNTIME}" ]]; then
    if command -v apptainer > /dev/null 2>&1;     then RUNTIME=apptainer
    elif command -v singularity > /dev/null 2>&1; then RUNTIME=singularity
    elif command -v docker > /dev/null 2>&1;      then RUNTIME=docker
    else echo "error: found neither apptainer, singularity nor docker" >&2; exit 2
    fi
fi

run() {
    local image="$1"; shift
    case "${RUNTIME}" in
        docker) docker run --rm --platform linux/amd64 -u "$(id -u):$(id -g)" "${image}" bash -c "$*" ;;
        *)      "${RUNTIME}" exec "docker://${image}" bash -c "$*" ;;
    esac
}

PASS=0; FAIL=0
check() {
    local out
    if out=$(run "$2" "$3" 2>&1); then
        printf '  ok   %s\n' "$1"; PASS=$((PASS + 1))
    else
        printf '  FAIL %s\n' "$1"; printf '%s\n' "${out}" | tail -5 | sed 's/^/         /'; FAIL=$((FAIL + 1))
    fi
}

echo "runtime: ${RUNTIME}"
echo "${CONTAINER_UNIMAP}"
check "UniMap loads"                           "${CONTAINER_UNIMAP}" \
      'cd /tmp && julia --project="$UNIMAP_PROJECT" -m UniMap --version'
if [[ "${RUNTIME}" == docker ]]; then
    check "...from the shipped caches, compiling nothing" "${CONTAINER_UNIMAP}" \
          'cd /tmp && julia --project="$UNIMAP_PROJECT" -m UniMap --version > /dev/null && [ ! -d /tmp/julia_depot/compiled ]'
fi
check "UNIMAP_PROJECT is set and is a project" "${CONTAINER_UNIMAP}" '[ -f "$UNIMAP_PROJECT/Project.toml" ]'
check "unimap plan / align-batch / score"      "${CONTAINER_UNIMAP}" \
      'cd /tmp && julia --project="$UNIMAP_PROJECT" -m UniMap plan --help > /dev/null && julia --project="$UNIMAP_PROJECT" -m UniMap align-batch --help > /dev/null && julia --project="$UNIMAP_PROJECT" -m UniMap score --help | grep -q -- --tar-zarr'
check "bowtie2 and bowtie2-build"              "${CONTAINER_UNIMAP}" 'bowtie2 --version | head -1 && bowtie2-build --version | head -1'
check "samtools faidx"                         "${CONTAINER_UNIMAP}" 'samtools faidx 2>&1 | grep -q Usage'
check "awk, gzip, tar, cmp, git, sort, ps"     "${CONTAINER_UNIMAP}" 'for t in awk gzip tar cmp git sort ps; do command -v $t > /dev/null || exit 1; done'
check "env -S shebang for check_score.jl"      "${CONTAINER_UNIMAP}" 'env -S true'

echo
echo "${PASS} passed, ${FAIL} failed"
[[ ${FAIL} -eq 0 ]]
