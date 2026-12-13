#!/bin/bash
# SessionStart hook: printed into the session's context.
cd "${CLAUDE_PROJECT_DIR:-$(dirname "$0")/../..}" || exit 0
# docs/upstream_watch.md: a row per workaround we carry until upstream ships, with its "Next check" date in column 5
due=$(awk -F'|' -v today="$(date +%F)" '/^\|/ && $5 ~ /[0-9][0-9][0-9][0-9]-[0-9][0-9]-[0-9][0-9]/ { gsub(/ /, "", $5); if ($5 <= today) n++ } END { print n + 0 }' docs/upstream_watch.md 2>/dev/null)
[ "${due:-0}" -gt 0 ] && echo "upstream watch: $due check(s) due - docs/upstream_watch.md"
exit 0
