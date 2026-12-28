#!/usr/bin/env bash
set -euo pipefail

package=$(cd -- "$(dirname -- "$0")" && pwd)
if [[ $# -ne 1 ]]; then
    printf 'Usage: %s /path/to/prad2evviewer\n' "$0" >&2
    exit 2
fi
repo=$(realpath "$1")
build="$repo/build/analysis"
cd "$build"

# Link against the same headers and libraries as the real raw recon executable.
target=CMakeFiles/replay_recon.dir
includes=$(sed -n 's/^CXX_INCLUDES = //p' "$target/flags.make")
defines=$(sed -n 's/^CXX_DEFINES = //p' "$target/flags.make" | sed -E 's/-DDATABASE_DIR=[^ ]+ *//')
libraries=$(sed -E 's/^.* -o (("[^"]*")|([^ ]*)) +//' "$target/link.txt")
[[ -n "$includes" && -n "$libraries" ]]
read -ra include_args <<< "$includes"
read -ra define_args <<< "$defines"
read -ra link_args <<< "$libraries"

g++ -O3 -std=c++17 -fopenmp -pthread "${define_args[@]}" "${include_args[@]}" \
    "$package/main.cpp" "$package/Digitizer.cpp" "${link_args[@]}" -o "$package/.hycal_digitize.build"
printf '%s\n' "$repo" >"$package/viewer_repo.txt"
mv -f -- "$package/.hycal_digitize.build" "$package/hycal_digitize"
printf 'Built %s\n' "$package/hycal_digitize"
