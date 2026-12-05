#!/bin/sh
# Fetch the exact commit into a new directory. An interrupted fetch can be retried.
set -eu
url=$1
rev=$2
dest=$3
if [ -e "$dest" ]; then
    if [ "$(git -C "$dest" rev-parse HEAD)" = "$rev" ]; then
        touch "$dest/.pin-$rev"
        exit 0
    fi
    echo "$dest has a different revision. Run make clean to rebuild with the new pins." >&2
    exit 1
fi
mkdir -p "$(dirname "$dest")"
tmp=$(mktemp -d "$dest.tmp.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
git -C "$tmp" init -q
git -C "$tmp" remote add origin "$url"
git -C "$tmp" fetch -q --depth=1 origin "$rev"
git -C "$tmp" checkout -q --detach FETCH_HEAD
test "$(git -C "$tmp" rev-parse HEAD)" = "$rev"
if [ "$#" -eq 4 ]; then
    git -C "$tmp" submodule update --init --recursive --depth=1
fi
touch "$tmp/.pin-$rev"
mv "$tmp" "$dest"
