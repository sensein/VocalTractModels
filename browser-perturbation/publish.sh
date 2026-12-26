#!/bin/sh
# Copies the files that the page needs to the branch gh-pages and pushes it.
# GitHub Pages must be set once: Settings, Pages, Deploy from a branch, gh-pages, / (root).
set -eu
here=$(cd "$(dirname "$0")" && pwd); root=$(git -C "$here" rev-parse --show-toplevel); rev=$(git -C "$root" rev-parse --short HEAD); out=$(mktemp -d)
git -C "$root" fetch -q origin gh-pages 2>/dev/null && git -C "$root" worktree add -q --detach "$out/w" FETCH_HEAD || { git -C "$root" worktree add -q --detach "$out/w" HEAD; git -C "$out/w" checkout -q --orphan gh-pages-new; }
cd "$out/w"; git rm -rqf . >/dev/null 2>&1 || true
cp -R "$here/index.html" "$here/check.html" "$here/style.css" "$here/app" "$here/dsp" "$here/worklet" "$here/NOTICE" .; cp "$root/LICENSE" .; mkdir -p test; cp "$here/test/synth.js" test/; touch .nojekyll
git add -A; git diff --cached --quiet && echo "No change" || { git commit -q -m "Publish the perturbation page from $rev${1:+

$1}"; git push -q origin HEAD:refs/heads/gh-pages; echo "Published $rev"; }
git -C "$root" worktree remove --force "$out/w"; git -C "$root" branch -q -D gh-pages-new 2>/dev/null || true
