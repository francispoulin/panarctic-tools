#!/bin/bash
# Runs mwe_6291.jl on 2 ranks against one Oceananigans worktree, with that project's own mpiexec (MPI.mpiexec(), so
# the launcher always matches the MPI library the project uses).
#
#   bash run_mwe.sh /mnt/autofs/bow.math/scratch/fpoulin/software/oceananigans-6741
set -euo pipefail
worktree=$(realpath "$1")
here=$(dirname "$(realpath "$0")")
cd "$here"
echo "Oceananigans: $worktree ($(git -C "$worktree" log --oneline -1))"
julia --project="$worktree" -e '
    using MPI
    worktree = ARGS[1]
    run(`$(MPI.mpiexec()) -n 2 $(Base.julia_cmd()) --project=$worktree mwe_6291.jl`)
' "$worktree"
