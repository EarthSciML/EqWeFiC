#!/bin/sh
# Download files listed as "<sha256>  <path>" lines (# comments allowed) from <base url>/<path> into <dest>/<file
# name>, verifying each checksum. A file that is already present with the right checksum is kept, so an interrupted
# download can be retried.
#   fetch-data.sh <checksum list> <base url> <dest>
set -eu
list=$1
base=$2
dest=$3
mkdir -p "$dest"
grep -v '^#' "$list" | while read -r sum path; do
    file=$dest/$(basename "$path")
    if [ -f "$file" ] && printf '%s  %s\n' "$sum" "$file" | sha256sum --check --status; then
        continue
    fi
    curl -fsSL --retry 5 --retry-delay 10 -o "$file.part" "$base/$path"
    printf '%s  %s\n' "$sum" "$file.part" | sha256sum --check --quiet
    mv "$file.part" "$file"
done
