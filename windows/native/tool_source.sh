#!/bin/bash
# Collects the complete source of the programs whose licences ask us to publish
# it at the same place as the program: diamond.exe (GPL-3), with the SQLite in
# it, and augustus.exe and etraining.exe (Artistic-1.0). As build.sh pins them,
# and with our patches and build scripts.
#
#   tool_source.sh OUT.tar.xz
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd); OUT=$(realpath "$1"); T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
D=$T/tool-source
URL=$(sed -n 's/^SQLITE_URL=//p' "$H/build.sh"); SUM=$(sed -n 's/^SQLITE_SHA=//p' "$H/build.sh")
declare -A AT
for tool in diamond augustus; do
  read -r repo sha <<< "$(sed -nE "s/^ *\[$tool\]=\"([^\"]+)\".*/\1/p" "$H/build.sh")"
  AT[$tool]="https://github.com/$repo at $sha"
  mkdir -p "$D/$tool"
  curl -fsSL "https://github.com/$repo/archive/$sha.tar.gz" | tar xz -C "$D/$tool" --strip-components=1 --exclude='Augustus-*/examples/*' \
      --exclude='Augustus-*/docs/tutorial*' --exclude='Augustus-*/config/species/*/*_probs.pbl'
  [ ! -f "$D/$tool/.gitmodules" ] || { echo "$tool has submodules now; add them here" >&2; exit 1; }
done
curl -fsSL "$URL" -o "$D/${URL##*/}"
echo "$SUM  $D/${URL##*/}" | sha256sum -c - >&2
git -C "$H" archive --prefix=windows/native/ HEAD . | tar x -C "$D"
cp "$H/../../licenses/DIAMOND-GPL-3.0.txt" "$D/LICENSE-DIAMOND-GPL-3.0.txt"
cp "$H/../../licenses/AUGUSTUS.txt" "$D/LICENSE-AUGUSTUS.txt"
cat > "$D/README.txt" <<END
The source of diamond.exe, augustus.exe and etraining.exe in Eukgene Studio.

diamond/             ${AT[diamond]}, unchanged
${URL##*/}  SQLite, which is linked into diamond.exe (public domain)
augustus/            ${AT[augustus]}, unchanged but
                     without its examples, tutorials and trained species
windows/native/      our build scripts; shim/diamond.patch and
                     shim/augustus.patch are our changes

To build them on Ubuntu 24.04, install the packages named at the top of
windows/native/build.sh and run: windows/native/build.sh diamond augustus
END
export XZ_OPT=-T0
tar cJf "$OUT" -C "$T" tool-source
