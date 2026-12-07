#!/usr/bin/env bash
# Commit+push periódico (~30 min) somente de diagnostico/ na branch diagnostico-piloto1.
cd "$(dirname "$0")/.."
while true; do
  sleep 1800
  [ "$(git rev-parse --abbrev-ref HEAD)" = "diagnostico-piloto1" ] || continue
  git add -f diagnostico/ && git commit -q -m "diagnostico (exploratorio): checkpoint de refits

Co-Authored-By: Claude Sonnet 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_01XtwPBmckJDkXR66s71mpiZ" && git push -q -u origin diagnostico-piloto1 || true
done
