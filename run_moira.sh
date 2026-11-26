#!/usr/bin/env bash
# Run script of Moira: preflight checks, the run, then the end-of-run report, on
# one dataset, on this machine (Mac or Linux; no cluster scheduler). Needs bash 4.4+.
#
#   ./run_moira.sh <dataset.yaml> [options] [-- extra Snakemake arguments]
#
# See ./run_moira.sh --help. Snakemake runs in the current folder (its .snakemake/
# folder and the config's relative paths are taken from there).
if [ -z "${BASH_VERSINFO:-}" ] || [ "${BASH_VERSINFO[0]}" -lt 4 ] \
        || { [ "${BASH_VERSINFO[0]}" -eq 4 ] && [ "${BASH_VERSINFO[1]}" -lt 4 ]; }; then
    echo "ERROR: run_moira.sh needs bash 4.4 or later (this is ${BASH_VERSION:-not bash}); on macOS: brew install bash" >&2
    exit 1
fi
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LABEL_WIDTH=23
MEM_MARGIN_PERCENT=90
OS="$(uname -s)"
ENV_HINT="create the Snakemake environment: conda env create -f $REPO/workflow/envs/snakemake.yaml"

usage() {
    cat <<EOF
Usage: run_moira.sh <dataset.yaml> [options] [-- extra Snakemake arguments]

Checks this machine, then runs Moira on one dataset with the local profile
(profiles/local). config/local.yaml is added after the dataset config when it
exists. Everything printed is also written to <results>/<dataset>/logs/run_<time>.log.

Options:
  --dry-run        check the config and show the jobs to run, run nothing
  --target T       what to build (default: all; e.g. validate)
  --cores N        cores for Snakemake (default: all logical cores)
  --mem-mb N       memory for Snakemake in MB (default: ${MEM_MARGIN_PERCENT}% of the RAM)
  --create-envs    only build the workflow's conda environments, then stop
  --unlock         remove a leftover Snakemake lock (never one of a run still going)
  -h, --help       this help

Snakemake is taken from MOIRA_SNAKEMAKE, else the moira-snakemake conda
environment, else the PATH (version 9 or later). To ${ENV_HINT#create }
EOF
}

# Messages before the journal exists are kept and written to it once it is open.
JOURNAL="" EARLY=()
say() { echo "$*"; [[ -n "$JOURNAL" ]] || EARLY+=("$*"); }
die() { say "ERROR: $*" >&2; exit 1; }

field() {  # field <label> <value>: "Label ________ value", aligned
    local label="$1 "
    while (( ${#label} < LABEL_WIDTH )); do label+="_"; done
    echo "${label} $2"
}

section() {
    local rule="------------------------------------------------------------------------"
    printf '\n%s\n%s\n%s\n' "$rule" "$1" "$rule"
}

# ---- arguments ------------------------------------------------------------------------------
CONFIG="" DRY_RUN=false TARGET=all CORES="" MEM_MB="" CREATE_ENVS=false UNLOCK=false
EXTRA=()
while (( $# )); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --dry-run) DRY_RUN=true ;;
        --target) TARGET="${2:?--target needs a value}"; shift ;;
        --cores) CORES="${2:?--cores needs a value}"; shift ;;
        --mem-mb) MEM_MB="${2:?--mem-mb needs a value}"; shift ;;
        --create-envs) CREATE_ENVS=true ;;
        --unlock) UNLOCK=true ;;
        --) shift; EXTRA=("$@"); break ;;
        -*) die "unknown option $1 (see --help)" ;;
        *) [[ -z "$CONFIG" ]] || die "one dataset config only (got $CONFIG and $1)"; CONFIG="$1" ;;
    esac
    shift
done
[[ -n "$CONFIG" ]] || { usage >&2; exit 2; }
[[ "$DRY_RUN" == true && "$CREATE_ENVS" == true ]] && die "--dry-run and --create-envs do not go together"
for n in "$CORES" "$MEM_MB"; do
    [[ -z "$n" || "$n" =~ ^[1-9][0-9]*$ ]] || die "--cores and --mem-mb take a positive whole number (got $n)"
done
[[ -f "$CONFIG" && -r "$CONFIG" ]] || die "$CONFIG: no such file (or not readable)"
CONFIG="$(cd "$(dirname "$CONFIG")" && pwd)/$(basename "$CONFIG")"
CONFIGS=("$CONFIG")
LOCAL="$REPO/config/local.yaml"
if [[ -e "$LOCAL" ]]; then
    [[ -r "$LOCAL" ]] || die "$LOCAL: not readable"
    CONFIGS+=("$LOCAL")
fi

# ---- snakemake, python and the config's results folder ---------------------------------------
conda_exe() {
    if [[ -n "${CONDA_EXE:-}" && -x "${CONDA_EXE}" ]]; then echo "$CONDA_EXE"; else command -v conda || true; fi
}

find_snakemake() {
    if [[ -n "${MOIRA_SNAKEMAKE:-}" ]]; then echo "$MOIRA_SNAKEMAKE"; return; fi
    local conda base
    conda="$(conda_exe)"
    if [[ -n "$conda" ]]; then
        base="$(cd "$(dirname "$conda")/.." && pwd)"
        if [[ -x "$base/envs/moira-snakemake/bin/snakemake" ]]; then
            echo "$base/envs/moira-snakemake/bin/snakemake"; return
        fi
    fi
    command -v snakemake || true
}

SMK="$(find_snakemake)"

# No conda environment active for Snakemake. With one active (base, usually), conda puts
# each job's environment in its place in the PATH, behind whatever comes before it
# (pyenv or VS Code's interpreter, /usr/local/bin...), whose python, plink2 or bcftools
# then shadow the job's own versions. With none active, it puts the job's environment
# first. The PATH is left as it is, so `conda` stays callable.
unset CONDA_SHLVL CONDA_PREFIX CONDA_DEFAULT_ENV CONDA_PROMPT_MODIFIER
for v in $(compgen -v CONDA_PREFIX_); do unset "$v"; done

PY=""
[[ -n "$SMK" && -x "$(dirname "$SMK")/python" ]] && PY="$(dirname "$SMK")/python"
[[ -n "$PY" ]] || PY="$(command -v python3 || true)"
[[ -n "$PY" ]] || die "python3 not found (needed to read the config); $ENV_HINT"

# The results folder of the dataset, and the AI key variable when ai_report is
# enabled. The configs are merged as Snakemake merges them (later files update
# earlier ones, key by key).
FACTS="$("$PY" - "$REPO/workflow/lib" "${CONFIGS[@]}" <<'EOF'
import os, sys
try:
    import yaml
except ImportError:
    sys.exit(f"{sys.executable} has no PyYAML (the moira-snakemake environment has it)")

def merge(a, b):
    for k, v in b.items():
        a[k] = merge(a[k], v) if isinstance(v, dict) and isinstance(a.get(k), dict) else v
    return a

cfg = {}
for f in sys.argv[2:]:
    try:
        loaded = yaml.safe_load(open(f)) or {}
    except yaml.YAMLError as exc:
        sys.exit(f"{f} is not valid YAML: {exc}")
    if not isinstance(loaded, dict):
        sys.exit(f"{f} is not a YAML mapping")
    cfg = merge(cfg, loaded)
paths, dataset = cfg.get("paths") or {}, cfg.get("dataset") or {}
print(os.path.abspath(os.path.join(str(paths.get("results", "results")), str(dataset.get("name", "dataset")))))
provider = (cfg.get("ai") or {}).get("provider")
key = "-"
if "ai_report" in (cfg.get("analyses") or []) and provider:
    sys.path.insert(0, sys.argv[1])
    from moira.ai_providers import PROVIDERS
    key = PROVIDERS[provider].key_env if provider in PROVIDERS else "-"
print(key)
EOF
)" || die "could not read the config files (${CONFIGS[*]}); see the message above"
mapfile -t FACT_LINES <<<"$FACTS"
RESULTS="${FACT_LINES[0]}"
AI_KEY_ENV="${FACT_LINES[1]}"

# ---- journal: from here on, everything goes to the terminal and to the run's log -------------
LOG_DIR="$RESULTS/logs"
mkdir -p "$LOG_DIR"
JOURNAL="$LOG_DIR/run_$(date +%Y%m%d-%H%M%S).log"
(( ${#EARLY[@]} )) && printf '%s\n' "${EARLY[@]}" >> "$JOURNAL"
# tee ignores Ctrl-C, so the report of an interrupted run still reaches the journal
exec > >(tee -i -a "$JOURNAL") 2>&1

section "MOIRA"
field "Dataset config" "$CONFIG"
(( ${#CONFIGS[@]} > 1 )) && field "Machine config" "${CONFIGS[1]}"
field "Results" "$RESULTS"
field "Working folder" "$PWD"
field "Journal" "$JOURNAL"

# ---- preflight checks -----------------------------------------------------------------------
section "PREFLIGHT CHECKS"
[[ -n "$SMK" && -x "$SMK" ]] || die "snakemake not found; $ENV_HINT"
SMK_VERSION="$("$SMK" --version 2>/dev/null | head -1 || true)"
[[ "${SMK_VERSION%%.*}" =~ ^[0-9]+$ && "${SMK_VERSION%%.*}" -ge 9 ]] \
    || die "Snakemake 9 or later is needed, found ${SMK_VERSION:-nothing} ($SMK); $ENV_HINT"
echo "  snakemake ($SMK): $SMK_VERSION ... OK"

smk() { "$SMK" --snakefile "$REPO/workflow/Snakefile" --profile "$REPO/profiles/local" --configfile "${CONFIGS[@]}" "$@"; }

CONDA="$(conda_exe)"
[[ -n "$CONDA" ]] || die "conda not found: the local profile builds each tool family's environment with conda \
(install Miniforge, or set CONDA_EXE)"
echo "  conda ($CONDA): $("$CONDA" --version 2>/dev/null || echo "version unknown") ... OK"

if [[ -z "$CORES" ]]; then
    if [[ "$OS" == Darwin ]]; then CORES="$(sysctl -n hw.logicalcpu)"; else CORES="$(nproc)"; fi
fi
if [[ -z "$MEM_MB" ]]; then
    if [[ "$OS" == Darwin ]]; then total_mb=$(( $(sysctl -n hw.memsize) / 1048576 ))
    else total_mb=$(( $(awk '/^MemTotal:/ {print $2}' /proc/meminfo) / 1024 )); fi
    MEM_MB=$(( total_mb * MEM_MARGIN_PERCENT / 100 ))
fi
echo "  resources: $CORES cores, $MEM_MB MB"
# --cores (one value) between --resources and the arguments: --resources, like
# --configfile before it, takes several values and would read a target as one more
smk_res() { smk --resources "mem_mb=$MEM_MB" --cores "$CORES" "$@"; }

if ENV_LIST="$(smk --list-conda-envs 2>&1)"; then
    # environment <tab> container (often empty) <tab> location
    mapfile -t ENV_DIRS < <(awk -F'\t' '$1 ~ /\.yaml$/ && $3 != "" {print $3}' <<<"$ENV_LIST")
    ENV_BUILT=0
    for d in "${ENV_DIRS[@]}"; do [[ -d "$d" ]] && ENV_BUILT=$(( ENV_BUILT + 1 )); done
    if (( ENV_BUILT < ${#ENV_DIRS[@]} )); then
        echo "  conda environments: $ENV_BUILT of ${#ENV_DIRS[@]} built (the first run builds them: long)"
    else
        echo "  conda environments: $ENV_BUILT of ${#ENV_DIRS[@]} built"
    fi
else
    echo "  conda environments: could not be listed (the config check below says why)"
fi

if [[ "$AI_KEY_ENV" != "-" ]]; then
    if [[ -n "${!AI_KEY_ENV:-}" ]]; then echo "  ai_report: $AI_KEY_ENV is set"
    else echo "  ai_report: $AI_KEY_ENV is not set (the AI report will be skipped)"; fi
fi

if command -v dot >/dev/null 2>&1; then HAVE_DOT=true; echo "  graphviz (dot) ... OK"
else HAVE_DOT=false; echo "  graphviz (dot): not found (no rule graph in the report)"; fi

is_snakemake() {  # is_snakemake <pid>: the process runs Snakemake (not a command that only names it)
    local -a argv
    read -r -a argv <<<"$(ps -o command= -p "$1" 2>/dev/null || true)"
    (( ${#argv[@]} )) || return 1
    [[ "${argv[0]##*/}" == *snakemake ]] && return 0
    [[ "${argv[0]##*/}" =~ ^(python[0-9.]*|bash|sh|env)$ && "${argv[1]:-}" == *snakemake ]]
}

live_snakemake() {  # a Snakemake process works in this folder
    local here pid cwd
    here="$(pwd -P)"
    for pid in $(pgrep -f snakemake 2>/dev/null || true); do
        is_snakemake "$pid" || continue
        if [[ -d "/proc/$pid" ]]; then cwd="$(readlink "/proc/$pid/cwd" 2>/dev/null || true)"
        else cwd="$(lsof -a -p "$pid" -d cwd -Fn 2>/dev/null | sed -n 's/^n//p' | head -1 || true)"; fi
        [[ "$cwd" == "$here" ]] && return 0
    done
    return 1
}

LOCKS="$PWD/.snakemake/locks"
if [[ -d "$LOCKS" && -n "$(ls -A "$LOCKS" 2>/dev/null)" ]]; then
    if live_snakemake; then
        die "a Snakemake run is already working in this folder ($PWD); wait for it to end"
    elif [[ "$UNLOCK" == true ]]; then
        smk --unlock >/dev/null || die "the leftover lock could not be removed (snakemake --unlock failed)"
        echo "  lock: leftover lock removed"
    else
        die "leftover Snakemake lock in $LOCKS (a run that was interrupted); no Snakemake is running here,
       rerun with --unlock to remove it"
    fi
else
    echo "  lock: none"
fi

if [[ "$CREATE_ENVS" == true ]]; then
    section "CONDA ENVIRONMENTS"
    smk_res --conda-create-envs-only || die "building the conda environments failed (see above)"
    echo "Conda environments built."
    exit 0
fi

# ---- config check (dry run) -----------------------------------------------------------------
section "CONFIG CHECK (DRY RUN)"
DRY_RC=0
DRY_OUT="$(smk_res --dry-run "$TARGET" "${EXTRA[@]}" 2>&1)" || DRY_RC=$?
if (( DRY_RC != 0 )); then
    echo "The config check failed (Snakemake dry run, exit code $DRY_RC):"
    echo ""
    # from the first error line on (the banner before it says nothing useful)
    awk 'f || /Error|Exception|Invalid|error:/ {f=1} f' <<<"$DRY_OUT" | sed 's/^/  /'
    exit "$DRY_RC"
fi
if grep -q '^Job stats:' <<<"$DRY_OUT"; then
    awk '/^Job stats:/ {f=1} f && /^$/ {exit} f' <<<"$DRY_OUT" | sed 's/^/  /'
else
    echo "  Nothing to be done: every result is up to date."
fi
moira_warnings() { grep '^Moira warning:' "$@" | awk '!seen[$0]++' || true; }
moira_warnings <<<"$DRY_OUT" | sed 's/^/  /'
if [[ "$DRY_RUN" == true ]]; then
    echo ""
    echo "Dry run only: nothing was run."
    exit 0
fi

# ---- the run --------------------------------------------------------------------------------
section "SNAKEMAKE RUN"
START="$(date '+%Y-%m-%d %H:%M:%S')"
SECONDS=0
RUN=(smk_res "$TARGET" "${EXTRA[@]}")
if [[ "$OS" == Darwin ]] && command -v caffeinate >/dev/null 2>&1; then
    # the Mac does not sleep while the run's Snakemake (this script's child) is alive
    caffeinate -i -w $$ >/dev/null 2>&1 &
fi
RUN_LOG="$(mktemp "${TMPDIR:-/tmp}/moira-run.XXXXXX")"
trap 'rm -f "$RUN_LOG"' EXIT
INTERRUPTED=false
trap 'INTERRUPTED=true' INT  # Ctrl-C stops Snakemake (it gets the signal too), then the report is written
set +e
"${RUN[@]}" 2>&1 | tee -i "$RUN_LOG"
RC=${PIPESTATUS[0]}
set -e
trap - INT
ELAPSED=$SECONDS

# ---- end-of-run report ----------------------------------------------------------------------
section "END OF RUN"
field "Start" "$START"
field "End" "$(date '+%Y-%m-%d %H:%M:%S')"
field "Duration" "$(( ELAPSED / 3600 ))h $(( ELAPSED % 3600 / 60 ))min $(( ELAPSED % 60 ))s"
if [[ "$INTERRUPTED" == true ]]; then
    field "Outcome" "interrupted (Ctrl-C)"
    RC=130
elif (( RC == 0 )); then
    field "Outcome" "success"
else
    field "Outcome" "failure (exit code $RC)"
fi
FAILED="$(awk '/^Error in rule / {if (inblock) print "  " rule ": " log_
                                  rule=$4; sub(/:$/, "", rule); log_="(no log; see the Snakemake log)"; inblock=1; next}
               inblock && /^    log: / {log_=$0; sub(/^    log: /, "", log_); sub(/ \(check log.*$/, "", log_)}
               inblock && !/^    / {print "  " rule ": " log_; inblock=0}
               END {if (inblock) print "  " rule ": " log_}' "$RUN_LOG" | awk '!seen[$0]++')"
[[ -n "$FAILED" ]] && { echo "Failed jobs (rule: log):"; echo "$FAILED"; }
if (( RC != 0 )); then
    SMK_LOG="$(sed -n 's/^Complete log(s): //p' "$RUN_LOG" | tail -1)"
    [[ -n "$SMK_LOG" ]] && field "Snakemake log" "$SMK_LOG"
fi
[[ -f "$RESULTS/dashboard.html" ]] && field "Dashboard" "$RESULTS/dashboard.html"
[[ -f "$RESULTS/benchmark_summary.tsv" ]] && field "Benchmark summary" "$RESULTS/benchmark_summary.tsv"
[[ -f "$RESULTS/validation/report.tsv" ]] && field "Validation report" "$RESULTS/validation/report.tsv"
WARNINGS="$(moira_warnings "$RUN_LOG")"
if [[ -n "$WARNINGS" ]]; then echo "Warnings of the run:"; sed 's/^/  /' <<<"$WARNINGS"
else field "Warnings" "none"; fi
if [[ "$HAVE_DOT" == true && "$INTERRUPTED" == false ]]; then
    if smk --rulegraph "$TARGET" 2>/dev/null | dot -Tpdf > "$LOG_DIR/rulegraph.pdf"; then
        field "Rule graph" "$LOG_DIR/rulegraph.pdf"
    else
        rm -f "$LOG_DIR/rulegraph.pdf"
        echo "(the rule graph could not be drawn)"
    fi
fi
field "Journal" "$JOURNAL"
exit "$RC"
