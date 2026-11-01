#!/usr/bin/env bash
# Check that a commit is ready to be released as VERSION and write its notes.
#
#   prepare_release.sh VERSION REF NOTES_OUT
#
# Prints the full SHA to tag. Fails unless REF is on origin/main, its
# pyproject.toml, alienist/__init__.py and CHANGELOG.md all name VERSION, and no
# tag vVERSION exists yet. Notes come from docs/releases/vVERSION.md in the
# current checkout when present, else from VERSION's section of the changelog.
set -euo pipefail

version="${1:?version}"
ref="${2:?ref}"
notes_out="${3:?notes file}"

[[ "$version" =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]] || { echo "error: version must be X.Y.Z, got '$version'" >&2; exit 1; }

sha="$(git rev-parse --verify --quiet "origin/$ref^{commit}" || git rev-parse --verify --quiet "$ref^{commit}")" \
    || { echo "error: cannot resolve '$ref' to a commit" >&2; exit 1; }
git merge-base --is-ancestor "$sha" origin/main \
    || { echo "error: $sha is not on origin/main" >&2; exit 1; }

git show "$sha:pyproject.toml" | grep -qx "version = \"$version\"" \
    || { echo "error: pyproject.toml at $sha does not say version = \"$version\"" >&2; exit 1; }
git show "$sha:alienist/__init__.py" | grep -qx "__version__ = \"$version\"" \
    || { echo "error: alienist/__init__.py at $sha does not say __version__ = \"$version\"" >&2; exit 1; }
git show "$sha:CHANGELOG.md" | grep -q "^## \[$version\]" \
    || { echo "error: CHANGELOG.md at $sha has no '## [$version]' section" >&2; exit 1; }

if git rev-parse --verify --quiet "refs/tags/v$version" >/dev/null \
        || git ls-remote --exit-code --tags origin "refs/tags/v$version" >/dev/null 2>&1; then
    echo "error: tag v$version already exists" >&2; exit 1
fi

if [ -f "docs/releases/v$version.md" ]; then
    cp "docs/releases/v$version.md" "$notes_out"
else
    git show "$sha:CHANGELOG.md" | awk -v head="## [$version]" '
        index($0, head) == 1 { on = 1; next }
        on && /^## \[/       { exit }
        on                   { print }' > "$notes_out"
fi
[ -s "$notes_out" ] || { echo "error: empty release notes" >&2; exit 1; }

echo "$sha"
