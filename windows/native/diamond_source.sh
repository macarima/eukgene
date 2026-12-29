#!/bin/bash
# Collects the complete source of diamond.exe, which GPL-3 asks us to publish at
# the same place as the program: DIAMOND and SQLite as build.sh pins them, and
# our patch and build scripts.
#
#   diamond_source.sh OUT.tar.xz
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd); OUT=$(realpath "$1"); T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
D=$T/diamond-source; mkdir -p "$D/diamond"
read -r REPO SHA <<< "$(sed -nE 's/^ *\[diamond\]="([^"]+)".*/\1/p' "$H/build.sh")"
URL=$(sed -n 's/^SQLITE_URL=//p' "$H/build.sh"); SUM=$(sed -n 's/^SQLITE_SHA=//p' "$H/build.sh")
curl -fsSL "https://github.com/$REPO/archive/$SHA.tar.gz" | tar xz -C "$D/diamond" --strip-components=1
[ ! -f "$D/diamond/.gitmodules" ] || { echo "DIAMOND has submodules now; add them here" >&2; exit 1; }
curl -fsSL "$URL" -o "$D/${URL##*/}"
echo "$SUM  $D/${URL##*/}" | sha256sum -c - >&2
git -C "$H" archive --prefix=windows/native/ HEAD . | tar x -C "$D"
cp "$H/../../licenses/DIAMOND-GPL-3.0.txt" "$D/LICENSE-DIAMOND-GPL-3.0.txt"
cat > "$D/README.txt" <<END
The source of diamond.exe in Eukgene Studio.

diamond/             https://github.com/$REPO at $SHA, unchanged
${URL##*/}  SQLite, which is linked into it (public domain)
windows/native/      our build scripts; shim/diamond.patch is our change

To build it on Ubuntu 24.04, install the packages named at the top of
windows/native/build.sh and run: windows/native/build.sh diamond
END
tar cJf "$OUT" -C "$T" diamond-source
