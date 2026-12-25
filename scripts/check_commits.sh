#!/usr/bin/env bash
# Check commits before pushing or merging: no AI attribution anywhere in them.
#
#   scripts/check_commits.sh                 # commits not yet on origin/main
#   scripts/check_commits.sh <range>         # e.g. origin/main (all of main)
#
# Fails if any commit in the range has
#   - an author or committer whose name or email mentions Claude or Anthropic
#   - a Co-Authored-By trailer naming Claude or Anthropic
#   - a Claude-Session trailer or a "Generated with/by Claude" line
# Exits 0 when the range is clean (or empty).

set -euo pipefail

range="${1:-origin/main..HEAD}"
bad=0

while IFS= read -r sha; do
  [ -z "$sha" ] && continue
  who=$(git log -1 --format='%an <%ae> / %cn <%ce>' "$sha")
  msg=$(git log -1 --format='%B' "$sha")
  subject=$(git log -1 --format='%h %s' "$sha")

  if grep -qiE 'claude|anthropic' <<<"$who"; then
    echo "FAIL $subject: author/committer is $who"; bad=1
  fi
  if grep -qiE '^co-authored-by:.*(claude|anthropic)' <<<"$msg"; then
    echo "FAIL $subject: has a Claude Co-Authored-By trailer"; bad=1
  fi
  if grep -qiE '^claude-session:|generated (with|by) .*claude' <<<"$msg"; then
    echo "FAIL $subject: has a Claude session or 'Generated with Claude' line"; bad=1
  fi
done < <(git rev-list $range)

n=$(git rev-list --count $range)
if [ "$bad" -ne 0 ]; then
  echo "Attribution check failed. Fix with: git rebase -i, or the filter in CLAUDE.md."
  exit 1
fi
echo "Attribution check passed ($n commit(s) in $range)."
