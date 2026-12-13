#!/usr/bin/env bash
# Run finalg's CI jobs locally, on the code you have COMMITTED, in clean virtual
# environments, so that a failure that only shows up on GitHub shows up here first.
#
# Why: the tests run fine in your everyday environment, where gint and hyprat are
# installed, but CI's plain "test" job installs neither, so any use of them at import
# time (for example HyRing(...) inside a @pytest.mark.parametrize decorator) breaks
# test collection there and nowhere else.
#
# What it does
#   1. Takes a snapshot of HEAD (git archive), so files you forgot to `git add` are
#      missing from it, exactly as they would be on GitHub.  Uncommitted changes are
#      NOT tested; a warning says so.
#   2. "plain" job (CI job `test`): a new venv, `pip install -e .[test]`, `pytest tests/`.
#      Neither gint nor hyprat is installed.
#   3. "optional" job (CI job `test-optional-packages`): another venv with gint and
#      hyprat installed from GitHub (their current main branch), then the three
#      polynomial test files, with skip reasons shown (-rs).
#   Virtual environments are kept between runs (default ~/.cache/finalg-prepush) so
#   that only finalg itself is reinstalled; they are never shared with your own
#   environments.  Use --fresh to rebuild them.
#
# Usage:  tools/prepush_check.sh [--quick] [--all] [--fresh] [--no-optional] [--help]
#   (no option)   plain job on the oldest Python of CI's matrix and optional job on the
#                 newest of its matrix (now 3.10 and 3.13)          -- a few minutes
#   --quick       plain job on the default python3 only             -- about a minute
#   --all         the whole CI matrix (now plain 3.10-3.13; optional 3.10 and 3.13)
#   --fresh       delete and rebuild the virtual environments
#   --no-optional skip the optional-packages job
#
# As a git pre-push hook (runs the quick check before every `git push`):
#   printf '#!/usr/bin/env bash\nexec tools/prepush_check.sh --quick\n' > .git/hooks/pre-push
#   chmod +x .git/hooks/pre-push
# Skip it once with `git push --no-verify`.  Hooks are not part of the repository, so
# each clone needs this once.
#
# Python versions: with uv installed (brew install uv, or pipx install uv) every
# requested version is fetched on demand.  Without uv the script needs python3.10,
# python3.13, ... on the PATH; a version that is missing is replaced by the default
# python3, with a warning and a note in the summary, so the check still runs (the
# important part, an environment without gint and hyprat, does not depend on the
# version).
#
# Environment: FINALG_CI_CACHE=dir for the environments; FINALG_CI_NO_UV=1 to use
# python -m venv and pip even when uv is installed.
#
# The Python versions come from the matrices in .github/workflows/ci.yml (jobs `test`
# and `test-optional-packages`), so this script cannot drift away from CI; the lists
# below are only used if that file cannot be read.  By default the plain job runs on
# the oldest version of its matrix and the optional job on the newest of its own.

set -uo pipefail
export PIP_DISABLE_PIP_VERSION_CHECK=1      # No "a new release of pip is available" notices

PLAIN_ALL=(3.10 3.11 3.12 3.13)       # Fallbacks, used only if ci.yml cannot be read
OPTIONAL_ALL=(3.10 3.13)
OPTIONAL_PACKAGES=("git+https://github.com/alreich/gaussian-integers"
                   "git+https://github.com/alreich/hyper_rationals")
OPTIONAL_TESTS=(tests/test_poly.py tests/test_poly_text.py tests/test_poly_rings.py tests/test_poly_convert.py tests/test_poly_algebra.py)

repo=$(git rev-parse --show-toplevel 2>/dev/null) || { echo "run this inside the finalg repository" >&2; exit 2; }

matrix() {                 # matrix <job>: the python-version list of that job in ci.yml
  awk -v job="$1:" '
    /^  [A-Za-z0-9_-]+:/ { current = $1 }
    current == job && /python-version: *\[/ { sub(/.*\[/, ""); sub(/\].*/, ""); gsub(/[",]/, " "); print; exit }
  ' "$repo/.github/workflows/ci.yml" 2>/dev/null
}
from_ci=$(matrix test); [ -n "$from_ci" ] && read -r -a PLAIN_ALL <<< "$from_ci"
from_ci=$(matrix test-optional-packages); [ -n "$from_ci" ] && read -r -a OPTIONAL_ALL <<< "$from_ci"
plain=("${PLAIN_ALL[0]}")                                  # The oldest
optional=("${OPTIONAL_ALL[${#OPTIONAL_ALL[@]}-1]}")        # The newest
quick=0; fresh=0
for arg in "$@"; do
  case "$arg" in
    --quick) quick=1; plain=(default); optional=() ;;
    --all) plain=("${PLAIN_ALL[@]}"); optional=("${OPTIONAL_ALL[@]}") ;;
    --fresh) fresh=1 ;;
    --no-optional) optional=() ;;
    -h|--help) sed -n '2,/^set -uo/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "unknown option: $arg (try --help)" >&2; exit 2 ;;
  esac
done

cache=${FINALG_CI_CACHE:-$HOME/.cache/finalg-prepush}
work=$(mktemp -d "${TMPDIR:-/tmp}/finalg-prepush.XXXXXX")
trap 'rm -rf "$work"' EXIT
mkdir -p "$cache" "$work/src"

if [ -n "$(git -C "$repo" status --porcelain --untracked-files=no)" ]; then
  echo "warning: uncommitted changes are NOT tested; this checks the committed HEAD ($(git -C "$repo" rev-parse --short HEAD))"
fi
if [ -n "$(git -C "$repo" ls-files --others --exclude-standard)" ]; then
  echo "note: untracked files exist; they are not in the snapshot, as on GitHub"
fi
git -C "$repo" archive HEAD | tar -x -C "$work/src"

use_uv=0
if [ -z "${FINALG_CI_NO_UV:-}" ] && command -v uv >/dev/null 2>&1; then use_uv=1; fi

venv_python() {            # path of the python inside venv $1
  if [ -x "$1/bin/python" ]; then echo "$1/bin/python"; else echo "$1/Scripts/python.exe"; fi
}

make_env() {               # make_env <dir> <version or "default">; prints nothing on success
  local dir=$1 version=$2 interpreter
  [ "$fresh" = 1 ] && rm -rf "$dir"
  [ -d "$dir" ] && return 0
  if [ "$use_uv" = 1 ]; then
    if [ "$version" = default ]; then uv venv -q "$dir" || return 1
    else uv venv -q --python "$version" "$dir" || return 1; fi
  else
    if [ "$version" = default ]; then interpreter=python3; else interpreter=python$version; fi
    command -v "$interpreter" >/dev/null 2>&1 || { echo "no $interpreter on PATH (install it, or install uv)" >&2; return 1; }
    "$interpreter" -m venv "$dir" || return 1
  fi
}

pip_install() {            # pip_install <python> args...
  local py=$1; shift
  if [ "$use_uv" = 1 ]; then uv pip install -q --python "$py" "$@"; else "$py" -m pip install -q "$@"; fi
}

results=(); failed=0
run_job() {                # run_job <plain|optional> <version>
  local job=$1 version=$2 dir py label="$1 / python $2" status=ok note=""
  if [ "$use_uv" = 0 ] && [ "$version" != default ] && ! command -v "python$version" >/dev/null 2>&1; then
    note="python$version not found; ran on python3 $(python3 -c 'import sys; print("%d.%d.%d" % sys.version_info[:3])' 2>/dev/null)"
    echo "warning: $note (install uv to test every Python version)"
    version=default
  fi
  dir=$cache/$job-$version
  echo; echo "=== $label ==="
  if ! make_env "$dir" "$version"; then results+=("FAIL  $label (could not create the environment)"); failed=1; return; fi
  py=$(venv_python "$dir")
  # (Re)install finalg from the snapshot; the dependencies stay cached in the venv
  if ! pip_install "$py" -e "$work/src[test]"; then results+=("FAIL  $label (install failed)"); failed=1; return; fi
  if [ "$job" = optional ]; then
    # --reinstall so that the current main branch of each package is used
    if [ "$use_uv" = 1 ]; then
      uv pip install -q --python "$py" --reinstall "${OPTIONAL_PACKAGES[@]}" || status=install
    else
      "$py" -m pip install -q --force-reinstall --no-deps "${OPTIONAL_PACKAGES[@]}" || status=install
    fi
    [ "$status" = install ] && { results+=("FAIL  $label (installing gint/hyprat failed)"); failed=1; return; }
  fi
  # The snapshot is the working directory, so tests import the snapshot's finalg
  if [ "$job" = plain ]; then
    ( cd "$work/src" && "$py" -m pytest tests/ -q -p no:cacheprovider ) || status=tests
    # Make sure the plain environment is really plain
    "$py" -c "import importlib.util as u, sys; sys.exit(any(u.find_spec(m) for m in ('gint', 'hyprat')))" \
      || { echo "(the plain environment contains gint or hyprat; use --fresh)"; status=tests; }
  else
    ( cd "$work/src" && "$py" -m pytest "${OPTIONAL_TESTS[@]}" -q -rs -p no:cacheprovider ) || status=tests
  fi
  if [ "$status" != ok ]; then results+=("FAIL  $label${note:+  [$note]}"); failed=1
  elif [ -n "$note" ]; then results+=("ok*   $label  [$note]")
  else results+=("ok    $label"); fi
}

for v in "${plain[@]}"; do run_job plain "$v"; done
for v in "${optional[@]}"; do run_job optional "$v"; done

echo; echo "=== summary (HEAD $(git -C "$repo" rev-parse --short HEAD)) ==="
printf '%s\n' "${results[@]}"
case " ${results[*]} " in *"ok*"*) echo "(ok* = passed, but on another Python version than requested)" ;; esac
if [ "$failed" = 0 ]; then echo "all checks passed"; else echo "FAILED: fix before pushing (CI would fail)"; fi
exit "$failed"
