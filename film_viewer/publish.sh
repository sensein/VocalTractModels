#!/bin/sh
# Copies the page to the folder film-viewer/ of the branch gh-pages and pushes it. Other files on that branch stay as they are.
# The film is not copied. The public page loads it from the dataset named in js/media.js.
# An optional argument is added to the end of the commit message.
set -eu
here=$(cd "$(dirname "$0")" && pwd); root=$(git -C "$here" rev-parse --show-toplevel); rev=$(git -C "$root" rev-parse --short HEAD); tmp=$(mktemp -d); to=film-viewer
git -C "$root" diff --quiet HEAD -- "$here" || { echo "Commit the changes first"; exit 1; }
git -C "$root" fetch -q origin gh-pages; git -C "$root" worktree add -q --detach "$tmp/w" FETCH_HEAD; cd "$tmp/w"
git rm -rqf --ignore-unmatch "$to"; mkdir -p "$to"
git -C "$root" archive HEAD:film_viewer index.html style.css js data | tar -x -C "$to"
# Each version gets its own addresses, so that a browser never mixes stored files of two versions.
sed -i.bak -E "s#(src|href)=\"(js/[a-z]+\.js|style\.css)\"#\1=\"\2?v=$rev\"#" "$to/index.html"
sed -i.bak -E "s#'(data/[a-z]+\.json)'#'\1?v=$rev'#g" "$to/js/app.js"
sed -i.bak "s#'media/film.mp4', ##" "$to/js/media.js"
find "$to" -name '*.bak' -exec rm {} +
find "$to" -type f | grep -Ei '\.(mp4|mov|webm|wav|mp3|m4a|png|jpe?g|gif|webp)$' && { echo "Media files found, nothing published"; exit 1; }
git add -A "$to"
git diff --cached --quiet && echo "No change" || { git commit -q -m "Publish the film viewer from $rev${1:+

$1}"; git push -q origin HEAD:refs/heads/gh-pages; echo "Published $rev"; }
git -C "$root" worktree remove --force "$tmp/w"
