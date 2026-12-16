#!/bin/sh
set -eu
cd "$(dirname "$0")"
if [ -z "${JULIA_EXE:-}" ]; then
  if command -v julia >/dev/null 2>&1; then
    JULIA_EXE=julia
  elif [ -x "$HOME/.juliaup/bin/julia" ]; then
    JULIA_EXE="$HOME/.juliaup/bin/julia"
  else
    echo "Install Julia 1.12 or later from https://julialang.org/install/ or set JULIA_EXE." >&2
    exit 1
  fi
fi
exec "$JULIA_EXE" --startup-file=no --project=. --threads=2,1 --gcthreads=1 launch.jl "$@"
