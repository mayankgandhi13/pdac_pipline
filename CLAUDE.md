# Repository rules

These rules apply to every change in this repository, by a person or an AI
assistant.

## Commits and authorship

- **Author and committer:** `Mayank Gandhi <80269327+mayankgandhi13@users.noreply.github.com>`.
  Do not use a personal or university email in commits.
- **No AI attribution.** No `Co-Authored-By:` line naming Claude or Anthropic, no
  `Claude-Session:` line, and no "Generated with Claude Code" line in commit
  messages. Claude must never appear as a contributor.
- **Commit straight to `main`.** Do not create feature branches or pull requests
  unless asked.
- **Sequential commits.** One commit per logical step (e.g. code change, then
  results, then docs), pushed in order; not one large commit.

## Check before every push or merge

Run, and only push or merge if it passes:

```bash
scripts/check_commits.sh                # commits not yet on origin/main
scripts/check_commits.sh origin/main    # all of main's history
.venv/bin/python -m pytest              # tests
```

If the attribution check fails on commits that are not yet pushed, rewrite them:

```bash
git filter-branch -f \
  --env-filter 'export GIT_AUTHOR_NAME="Mayank Gandhi" GIT_AUTHOR_EMAIL="80269327+mayankgandhi13@users.noreply.github.com" GIT_COMMITTER_NAME="$GIT_AUTHOR_NAME" GIT_COMMITTER_EMAIL="$GIT_AUTHOR_EMAIL"' \
  --msg-filter "sed -e '/^Co-Authored-By:/Id' -e '/^Claude-Session:/d' | git stripspace" \
  origin/main..HEAD
```

## Project conventions

- Raw and processed data live in `data/` and are never committed; get them with
  `scripts/download_data.py`.
- Results (figures and tables) are committed under `results/`. Re-run the
  pipeline that produces them instead of editing them by hand.
- When a figure changes, check it renders correctly before committing.
