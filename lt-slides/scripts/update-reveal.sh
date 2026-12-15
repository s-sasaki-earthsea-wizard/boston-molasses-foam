#!/usr/bin/env bash
# Vendor the runtime files of reveal.js from its npm release.
#
# The deck loads only reveal.js's built files: dist/ (core and themes) and
# plugin/ (markdown, highlight, notes, math, ...). The npm release ships both
# prebuilt, so nothing is built here. reveal.js's own build (gulp) does not
# even load on Node.js 26, where yargs 17 is read as an ES module.
#
# slides-jp/vendor/reveal.js/ is replaced as a whole, so files a new version
# drops do not linger. It holds dist/, plugin/ and LICENSE as they are in the
# release, plus the licenses of the two libraries the plugins bundle:
# highlight.js (highlight plugin) and marked (markdown and notes plugins).
# Every tarball is cached under .cache/reveal.js/ (git-ignored) and checked
# against the integrity the npm registry lists for it, pinned below; on a
# mismatch the script stops before touching the vendored files. A re-run
# gives byte-identical files, all of mode 644.
#
# To move to another version of reveal.js:
#   1. Set REVEAL_VERSION, and REVEAL_INTEGRITY from
#      `npm view reveal.js@<version> dist.integrity`.
#   2. Take the versions of highlight.js and marked from package-lock.json at
#      that tag (https://github.com/hakimel/reveal.js), and set them and their
#      integrities the same way.
#   3. Run `make update-reveal`, check every slide, and update NOTICE.
set -euo pipefail

cd "$(dirname "$0")/.."

REVEAL_VERSION="5.2.1"
REVEAL_INTEGRITY="sha512-r7//6mIM5p34hFiDMvYfXgyjXqGRta+/psd9YtytsgRlrpRzFv4RbH76TXd2qD+7ZPZEbpBDhdRhJaFgfQ7zNQ=="
HIGHLIGHT_VERSION="11.9.0"
HIGHLIGHT_INTEGRITY="sha512-fJ7cW7fQGCYAkgv4CPfwFHrfd/cLS4Hau96JuJ+ZTOWhjnhoeN1ub1tFmALm/+lW5z4WCAuAV9bm05AP0mS6Gw=="
MARKED_VERSION="4.3.0"
MARKED_INTEGRITY="sha512-PRsaiG84bK+AMvxziE/lCFss8juXjNaWzVbN5tXAm4XjeaS9NAHhop+PjQxz2A9h8Q4M/xGmzP8vqNwy6JeK0A=="

CACHE_DIR=".cache/reveal.js"
STAGING="$CACHE_DIR/staging"
OUT_DIR="slides-jp/vendor/reveal.js"

# Download <name>@<version> from the npm registry unless it is cached, check
# it against <integrity>, and print the path of the tarball.
fetch() {
  local name="$1" version="$2" integrity="$3"
  local tarball="$CACHE_DIR/$name-$version.tgz"
  if [[ ! -f "$tarball" ]]; then
    echo "fetch $name@$version" >&2
    curl -fsSL -o "$tarball.part" \
      "https://registry.npmjs.org/$name/-/$name-$version.tgz"
    mv "$tarball.part" "$tarball"
  fi
  local actual
  actual="sha512-$(openssl dgst -sha512 -binary "$tarball" | openssl base64 -A)"
  if [[ "$actual" != "$integrity" ]]; then
    echo "integrity mismatch for $tarball" >&2
    echo "  expected $integrity" >&2
    echo "  actual   $actual" >&2
    echo "delete the tarball to fetch it again" >&2
    return 1
  fi
  echo "$tarball"
}

mkdir -p "$CACHE_DIR"
reveal_tgz="$(fetch reveal.js "$REVEAL_VERSION" "$REVEAL_INTEGRITY")"
highlight_tgz="$(fetch highlight.js "$HIGHLIGHT_VERSION" "$HIGHLIGHT_INTEGRITY")"
marked_tgz="$(fetch marked "$MARKED_VERSION" "$MARKED_INTEGRITY")"

rm -rf "$STAGING"
trap 'rm -rf "$STAGING"' EXIT
mkdir -p "$STAGING/reveal.js" "$STAGING/highlight.js" "$STAGING/marked" "$STAGING/out"

tar -xzf "$reveal_tgz" -C "$STAGING/reveal.js" package/dist package/plugin package/LICENSE
tar -xzf "$highlight_tgz" -C "$STAGING/highlight.js" package/LICENSE
tar -xzf "$marked_tgz" -C "$STAGING/marked" package/LICENSE.md

mv "$STAGING/reveal.js/package/dist" "$STAGING/reveal.js/package/plugin" \
  "$STAGING/reveal.js/package/LICENSE" "$STAGING/out/"
mv "$STAGING/highlight.js/package/LICENSE" "$STAGING/out/LICENSE-highlight.js.txt"
mv "$STAGING/marked/package/LICENSE.md" "$STAGING/out/LICENSE-marked.md"

# The tarball marks some fonts and scripts executable; nothing here runs.
find "$STAGING/out" -type d -exec chmod 755 {} +
find "$STAGING/out" -type f -exec chmod 644 {} +

rm -rf "$OUT_DIR"
mkdir -p "$(dirname "$OUT_DIR")"
mv "$STAGING/out" "$OUT_DIR"
echo "wrote $OUT_DIR (reveal.js $REVEAL_VERSION, $(find "$OUT_DIR" -type f | wc -l | tr -d ' ') files)"
