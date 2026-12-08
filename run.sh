#!/usr/bin/env bash
# Build (optional) and launch the vault annotation service container.
#
#   ./run.sh            build the image if missing, then (re)start the container
#   ./run.sh --build    rebuild the image first
#   ./run.sh index kofam_stack bakta ...   build presence indexes inside the image, then exit
#
# Every path below can be overridden from the environment, e.g.
#   AQ_ROOT=/scratch/fliu/data/vault/annotation_quality PORT=8020 ./run.sh
set -euo pipefail
cd "$(dirname "$0")"

IMAGE="${IMAGE:-bioseed_vault_annotation_service:latest}"
NAME="${NAME:-bioseed_vault_annotation_service}"
PORT="${PORT:-8010}"
# docker network that can reach the celery broker; "host" uses the host's network and DNS
DOCKER_NETWORK="${DOCKER_NETWORK:-host}"
RUN_AS="${RUN_AS:-$(id -u):$(id -g)}"   # owner of the data dir; needs read access to the stacks

# ---- host paths -----------------------------------------------------------------------------
# read-only vault annotation stacks (HENRYLAB-221): proteins/, rast/, kofam_stack/, bakta/,
# interproscan/, signalp6_stack/, tmbed_stack/, membrane_stack/, psortb_stack/
AQ_ROOT="${AQ_ROOT:-/storage/fliu/data/vault/annotation_quality}"
# service-owned, writable: index/ (va-index) and overlay.sqlite (results, pending stack, jobs)
DATA_DIR="${DATA_DIR:-/storage/fliu/data/vault_annotation_service}"
# worker job folders, read to collect kofam/bakta/interproscan results (<tool>/run/<job>/)
BIOSEED_DIR="${BIOSEED_DIR:-/home/fliu/bioseed_tools}"
# FuncFinder scripts: result parsers (extract_kofam, extract_interproscan, memloc)
FUNCFINDER_SCRIPTS="${FUNCFINDER_SCRIPTS:-/home/fliu/FuncFinder/scripts}"

# ---- service settings (passed through when set; see README) ----------------------------------
VA_ENABLED_METHODS="${VA_ENABLED_METHODS:-kofam,bakta,interproscan}"
VA_BROKER_URL="${VA_BROKER_URL:-redis://bioseed_redis:6379/10}"
PASS_ENV=(VA_BATCH_THRESHOLD VA_MAX_WAIT_S VA_MAX_BATCH VA_QUEUES VA_TASKS VA_RUNNER VA_CORS_ORIGINS
          VA_POLL_INTERVAL_S VA_CELERY_THREADS)

for d in "$AQ_ROOT" "$BIOSEED_DIR" "$FUNCFINDER_SCRIPTS"; do
    [[ -d "$d" ]] || { echo "missing directory: $d" >&2; exit 1; }
done
mkdir -p "$DATA_DIR"

build=0
if [[ "${1:-}" == "--build" ]]; then build=1; shift; fi
if (( build )) || ! docker image inspect "$IMAGE" >/dev/null 2>&1; then
    docker build -t "$IMAGE" .
fi

args=(
    --user "$RUN_AS"
    --network "$DOCKER_NETWORK"
    -v "$AQ_ROOT:/data/annotation_quality:ro"
    -v "$DATA_DIR:/data/service:rw"
    -v "$BIOSEED_DIR:/data/bioseed_tools:ro"
    -v "$FUNCFINDER_SCRIPTS:/opt/funcfinder/scripts:ro"
    -e PORT="$PORT"
    -e VA_ENABLED_METHODS="$VA_ENABLED_METHODS"
    -e VA_BROKER_URL="$VA_BROKER_URL"
)
for v in "${PASS_ENV[@]}"; do
    [[ -n "${!v:-}" ]] && args+=(-e "$v=${!v}")
done

if [[ "${1:-}" == "index" ]]; then
    shift
    (( $# )) || { echo "usage: $0 index <stack> [<stack> ...]" >&2; exit 1; }
    exec docker run --rm "${args[@]}" "$IMAGE" va-index build "$@"
fi

[[ "$DOCKER_NETWORK" == "host" ]] || args+=(-p "$PORT:$PORT")
docker rm -f "$NAME" >/dev/null 2>&1 || true
docker run -d --name "$NAME" --restart unless-stopped "${args[@]}" "$IMAGE"
echo "started $NAME on port $PORT (enabled: $VA_ENABLED_METHODS); logs: docker logs -f $NAME"
