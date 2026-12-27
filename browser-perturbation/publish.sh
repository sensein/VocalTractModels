#!/bin/sh
# Copies the files that the page needs to the branch gh-pages and pushes it.
# GitHub Pages must be set once: Settings, Pages, Deploy from a branch, gh-pages, / (root).
set -eu
here=$(cd "$(dirname "$0")" && pwd); root=$(git -C "$here" rev-parse --show-toplevel); rev=$(git -C "$root" rev-parse --short HEAD); out=$(mktemp -d)
git -C "$root" fetch -q origin gh-pages 2>/dev/null && git -C "$root" worktree add -q --detach "$out/w" FETCH_HEAD || { git -C "$root" worktree add -q --detach "$out/w" HEAD; git -C "$out/w" checkout -q --orphan gh-pages-new; }
cd "$out/w"; git rm -rqf --ignore-unmatch . ':(exclude)film-viewer' >/dev/null 2>&1 || true      # film-viewer/ belongs to another part of the project
cp -R "$here/index.html" "$here/check.html" "$here/style.css" "$here/app" "$here/dsp" "$here/worklet" "$here/NOTICE" .; cp "$root/LICENSE" .; mkdir -p test; cp "$here/test/synth.js" "$here/test/speaker.js" "$here/test/fake-audio.js" "$here/test/page-sim.js" test/; touch .nojekyll
# Each version gets its own addresses, so that a browser never mixes stored files of two versions.
sed -i.bak -E "s#(from |import\()'(\.[^']*\.js)'#\1'\2?v=$rev'#g; s#(new URL\('\.\./worklet/processor\.js)'#\1?v=$rev'#" app/*.js dsp/*.js worklet/*.js test/*.js; sed -i.bak -E "s#(src|href)=\"(app/main\.js|style\.css)\"#\1=\"\2?v=$rev\"#; s#'(\./app/check\.js)'#'\1?v=$rev'#" index.html check.html; find . -name '*.bak' -not -path './.git*' -exec rm {} +
git add -A; git diff --cached --quiet && echo "No change" || { git commit -q -m "Publish the perturbation page from $rev${1:+

$1}"; git push -q origin HEAD:refs/heads/gh-pages; echo "Published $rev"; }
git -C "$root" worktree remove --force "$out/w"; git -C "$root" branch -q -D gh-pages-new 2>/dev/null || true
