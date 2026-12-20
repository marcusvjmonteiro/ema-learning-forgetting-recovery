#!/usr/bin/env bash
# Supervisor for one shard of the P2 pilot / calibration. Run detached:
#   FROZEN_HASH=<commit> setsid nohup bash run_shard.sh <label> <rep_from> <rep_to> <pilot|calibrate|mini> > shard_<label>.out 2>&1 &
# (mini = extra mode of this script only, for the end-to-end test: runs `Rscript run_pilot.R mini <from> <to>`.)
# v2 (2026-12-19): modes study2c/study2ccheck (branch study2c-shard-<label>) and rho0s2/rho0s2b/rho0check (branch rho0-shard-<label>).
# Study 2 (Amendment 4): modes study2 (registered run, `Rscript run_study2.R study2 <from> <to>`) and study2check
# (technical check, `Rscript run_study2.R check <from> <to>`); branch study2-shard-<label>.
# 1. aborts unless R/, stan/, run_pilot.R, analyze_pilot.R are identical to $FROZEN_HASH
# 2. loops `Rscript run_pilot.R <mode> <from> <to>` until every replication CSV exists (max 20 attempts without progress)
# 3. every 30 min and at the end: commit results/ + STATUS.json to branch pilot-shard-<label> (created from FROZEN_HASH) and push
# 4. STATUS.json (status running|done|failed, first error, versions, budget env)
# Optional: P2_SHARD_PUSH_EVERY (seconds, default 1800) - only the end-to-end test lowers it.
# Budget env (read by run_pilot.R): P2_WARMUP (default 1000), P2_SAMPLING (default 1000), P2_THREADS (default 1).
# run_study2.R reads only P2_THREADS; the Study 2 warmup and sampling are the registered ones (R/study2_config.R).
# Everything is inside main() so that edits to this file on disk cannot affect a running supervisor.
set -uo pipefail

main() {
  local label="${1:-}" from="${2:-}" to="${3:-}" mode="${4:-}"
  if [ -z "$label" ] || [ -z "$from" ] || [ -z "$to" ] || [ -z "$mode" ]; then
    echo "usage: FROZEN_HASH=<commit> run_shard.sh <label> <rep_from> <rep_to> <pilot|calibrate|mini|study2|study2check>" >&2; return 2; fi
  case "$mode" in pilot|calibrate|mini|study2|study2check|study2b|study2bcheck|study2c|study2ccheck|study2d|study2dcheck|rho0s2|rho0s2b|rho0check) ;; *) echo "bad mode (see header)" >&2; return 2;; esac
  [[ "$label" =~ ^[A-Za-z0-9._-]+$ ]] || { echo "label: letters, digits, . _ - only" >&2; return 2; }
  [[ "$from" =~ ^[0-9]+$ && "$to" =~ ^[0-9]+$ && "$from" -le "$to" ]] || { echo "bad rep range" >&2; return 2; }
  : "${FROZEN_HASH:?FROZEN_HASH must be set}"
  cd "$(dirname "${BASH_SOURCE[0]}")" || return 2

  local branch="pilot-shard-$label"
  local runner="run_pilot.R" rmode="$mode"
  local frozen_paths="R stan run_pilot.R analyze_pilot.R"
  case "$mode" in study2|study2check)
    branch="study2-shard-$label"; runner="run_study2.R"; [ "$mode" = "study2check" ] && rmode="check"
    frozen_paths="R stan run_study2.R analyze_study2.R estudo2/fisher_info_results.csv";;
    study2b|study2bcheck)
    branch="study2b-shard-$label"; runner="run_study2.R"; rmode="study2b"; [ "$mode" = "study2bcheck" ] && rmode="check2b"
    frozen_paths="R stan run_study2.R analyze_study2b.R estudo2/fisher_info_results.csv";;
    study2c|study2ccheck)
    branch="study2c-shard-$label"; runner="run_study2.R"; rmode="study2c"; [ "$mode" = "study2ccheck" ] && rmode="check2c"
    frozen_paths="R stan run_study2.R analyze_study2c.R planejador/V5_study2c";;
    study2d|study2dcheck)
    branch="study2d-shard-$label"; runner="run_study2.R"; rmode="study2d"; [ "$mode" = "study2dcheck" ] && rmode="check2d"
    frozen_paths="R stan run_study2.R analyze_study2d.R planejador/V2_sens_tau";;
    rho0s2|rho0s2b|rho0check)
    branch="rho0-shard-$label"; runner="run_study2.R"; rmode="$mode"; [ "$mode" = "rho0check" ] && rmode="checkrho0"
    frozen_paths="R stan run_study2.R analyze_refit_rho0.R";;
  esac
  local sampling="${P2_SAMPLING:-1000}"
  local outdir arms
  case "$mode" in
    pilot)     outdir="results/pilot";                    arms="arm1 arm2";;
    calibrate) outdir="results/calibration_${sampling}";  arms="arm2";;
    mini)      outdir="results/mini";                     arms="arm1 arm2";;
    study2)    outdir="results/study2";                   arms="fixed random twolag eventcont";;
    study2check) outdir="results/study2_check";           arms="fixed random twolag eventcont";;
    study2b)     outdir="results/study2b";                arms="fixed random";;
    study2bcheck) outdir="results/study2b_check";         arms="fixed random";;
    study2c)     outdir="results/study2c";                arms="fixed random eventcont";;
    study2ccheck) outdir="results/study2c_check";         arms="fixed random eventcont";;
    study2d)     outdir="results/study2d";                arms="fixed random";;
    study2dcheck) outdir="results/study2d_check";         arms="fixed random";;
    rho0s2)      outdir="results/rho0_study2";            arms="fixed random";;
    rho0s2b)     outdir="results/rho0_study2b";           arms="fixed random";;
    rho0check)   outdir="results/rho0_check";             arms="fixed random";;
  esac
  local narms; narms=$(wc -w <<<"$arms")
  local total=$(( (to - from + 1) * narms ))
  local logdir="results/shard_${label}"; local log="$logdir/run.log"
  local push_every="${P2_SHARD_PUSH_EVERY:-1800}"   # seconds between commits; 1800 = 30 min (override only for tests)
  local status="running" first_error="" attempts=0 noprog=0 last_push=0 push_note=""
  local rv cv; rv=$(Rscript -e 'cat(R.version.string)' 2>/dev/null || echo "R not found")
  cv=$(Rscript -e 'suppressPackageStartupMessages(library(cmdstanr)); cat(as.character(cmdstan_version()))' 2>/dev/null || echo "cmdstan not found")

  count_done() { local n=0 r a; for ((r=from; r<=to; r++)); do for a in $arms; do
      [ -f "$(printf '%s/%s_rep%03d.csv' "$outdir" "$a" "$r")" ] && n=$((n+1)); done; done; echo "$n"; }
  last_rep() { local last=0 r a; for ((r=from; r<=to; r++)); do for a in $arms; do
      [ -f "$(printf '%s/%s_rep%03d.csv' "$outdir" "$a" "$r")" ] && last=$r; done; done; echo "$last"; }
  jesc() { printf '%s' "$1" | head -c 600 | tr '\n\t\r' '   ' | sed -e 's/\\/\\\\/g' -e 's/"/\\"/g'; }

  write_status() {
    cat > STATUS.json <<JSON
{
  "label": "$label",
  "mode": "$mode",
  "rep_range": [$from, $to],
  "files_done": $(count_done),
  "files_total": $total,
  "last_rep": $(last_rep),
  "time_utc": "$(date -u +%FT%TZ)",
  "code_hash": "$(git rev-parse HEAD)",
  "frozen_hash": "$FROZEN_HASH",
  "R": "$(jesc "$rv")",
  "cmdstan": "$(jesc "$cv")",
  "nproc": $(nproc),
  "uname": "$(jesc "$(uname -srm)")",
  "P2_WARMUP": "${P2_WARMUP:-1000 (default)}",
  "P2_SAMPLING": "${P2_SAMPLING:-1000 (default)}",
  "P2_THREADS": "${P2_THREADS:-1 (default)}",
  "attempts": $attempts,
  "status": "$status",
  "first_error": "$(jesc "$first_error")",
  "push_note": "$(jesc "$push_note")"
}
JSON
  }

  commit_push() {   # only results/ (this shard's CSVs + log) and STATUS.json; results/ is git-ignored, hence add -f
    write_status
    mkdir -p "$outdir"
    git add -f -- STATUS.json "$log" >/dev/null 2>&1
    local f; for f in "$outdir"/*.csv; do [ -e "$f" ] && git add -f -- "$f" >/dev/null 2>&1; done
    if ! git diff --cached --quiet; then
      git -c user.name="${GIT_AUTHOR_NAME:-p2-shard}" -c user.email="${GIT_AUTHOR_EMAIL:-p2-shard@localhost}" \
        commit -q -m "shard $label: $(count_done)/$total files ($status)" >/dev/null 2>&1
    fi
    local k
    for k in 1 2 3 4; do
      if git push -q -u origin "$branch" 2>>"$log"; then push_note=""; last_push=$(date +%s); return 0; fi
      sleep $((k * 5))
    done
    push_note="push failed at $(date -u +%FT%TZ)"; echo "[run_shard] $push_note" | tee -a "$log"; last_push=$(date +%s); return 1
  }

  fail() { status="failed"; [ -z "$first_error" ] && first_error="$1"; echo "[run_shard] FAILED: $1" | tee -a "$log"; commit_push; }

  # (i) freeze check: working tree against the frozen commit, before touching anything
  # shellcheck disable=SC2086
  if ! git diff --quiet "$FROZEN_HASH" -- $frozen_paths; then
    echo "[run_shard] ABORT: $frozen_paths differ from FROZEN_HASH=$FROZEN_HASH" >&2
    git diff --stat "$FROZEN_HASH" -- $frozen_paths >&2
    return 3
  fi
  # shard branch: resume from the remote one if it exists (resumed machine), else create from FROZEN_HASH
  if git fetch -q origin "$branch" 2>/dev/null; then
    git checkout -q -B "$branch" FETCH_HEAD || { echo "cannot checkout $branch" >&2; return 4; }
    git merge-base --is-ancestor "$FROZEN_HASH" HEAD || { echo "remote $branch does not descend from FROZEN_HASH" >&2; return 4; }
  else
    git checkout -q -B "$branch" "$FROZEN_HASH" || { echo "cannot create $branch from FROZEN_HASH" >&2; return 4; }
  fi
  # shellcheck disable=SC2086
  git diff --quiet "$FROZEN_HASH" -- $frozen_paths || { echo "frozen code differs after checkout" >&2; return 3; }
  mkdir -p "$logdir" "$outdir"
  echo "[run_shard $(date -u +%FT%TZ)] label=$label mode=$mode reps=$from..$to total_files=$total branch=$branch frozen=$FROZEN_HASH" | tee -a "$log"

  local rpid=""
  trap 'echo "[run_shard] signal received" >> "$log"; [ -n "$rpid" ] && kill "$rpid" 2>/dev/null; fail "supervisor killed by signal"; exit 143' TERM INT HUP
  commit_push || true; last_push=$(date +%s)

  # (ii) loop until every CSV exists
  while [ "$(count_done)" -lt "$total" ]; do
    attempts=$((attempts + 1))
    local before; before=$(count_done)
    echo "[run_shard $(date -u +%FT%TZ)] attempt $attempts (done $before/$total)" | tee -a "$log"
    local off; off=$(stat -c %s "$log")                         # R output goes straight to the log (live); offset marks this attempt
    Rscript "$runner" "$rmode" "$from" "$to" >> "$log" 2>&1 &
    rpid=$!
    while kill -0 "$rpid" 2>/dev/null; do                       # (iii) every 30 min
      sleep 15
      if [ $(( $(date +%s) - last_push )) -ge "$push_every" ]; then commit_push || true; fi
    done
    wait "$rpid"; local rc=$?; rpid=""
    if [ -z "$first_error" ]; then
      first_error=$(tail -c +"$((off + 1))" "$log" | grep -m1 -A1 -E "ERROR:|^Error|Error in|Execution halted" | tr '\n' ' ' || true)
      [ -z "$first_error" ] && [ "$rc" -ne 0 ] && first_error="Rscript exited with status $rc"
    fi
    local after; after=$(count_done)
    echo "[run_shard $(date -u +%FT%TZ)] attempt $attempts exit=$rc done $after/$total" | tee -a "$log"
    if [ "$after" -gt "$before" ]; then noprog=0; else noprog=$((noprog + 1)); fi
    if [ "$noprog" -ge 20 ]; then fail "20 attempts without progress"; return 1; fi
    [ "$after" -lt "$total" ] && sleep 5
  done

  status="done"; commit_push
  echo "[run_shard $(date -u +%FT%TZ)] done $(count_done)/$total" | tee -a "$log"
  return 0
}

main "$@"
exit $?
