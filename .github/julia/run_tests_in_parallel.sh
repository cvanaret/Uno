#!/usr/bin/env bash
# Copyright (c) 2018-2026 Charlie Vanaret
# Licensed under the MIT license. See LICENSE file in the project directory for details.

# Runs several of the Julia test scripts .github/julia/runtests_<name>.jl concurrently, one Julia process per CPU core.
#
# Usage: run_tests_in_parallel.sh <name>[:<argument>] ...
#   e.g. run_tests_in_parallel.sh uno_ipopt:MUMPS uno_ipopt:SSIDS uno_ipopt:HIPO
#
# The project .github/julia must already be instantiated and precompiled (with the local Uno_jll developed in it), so
# that the concurrent processes only load it.
#
# Each process (Julia and the uno_ampl processes it launches) gets its own core through OMP_PLACES: with OMP_PROC_BIND
# set (as required by SSIDS), libgomp binds the initial thread of every process to the first place, and processes
# started with the default places would all be bound to core 0. The OpenMP threads of a process share its core.
# At most one test runs per core: the others wait for a free core.
#
# The log of each test is printed when it completes. The script fails if any test fails.

set -uo pipefail

if [ "$#" -eq 0 ]; then
  echo "usage: $0 <name>[:<argument>] ..." >&2
  exit 2
fi

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
project="${script_dir}"
julia="${JULIA:-julia}"
cores="${UNO_TEST_CORES:-$(getconf _NPROCESSORS_ONLN)}"
log_dir="$(mktemp -d)"
trap 'rm -rf "${log_dir}"' EXIT

declare -a free_cores=()
for (( core = 0; core < cores; core++ )); do
  free_cores+=("${core}")
done
declare -A core_of_pid=() name_of_pid=() log_of_pid=() start_of_pid=()
failed=()
summary=()

# starts the test $1 (<name>[:<argument>]) on the first free core
launch() {
  local run=$1 name=${1%%:*} argument="" core log
  if [[ ${run} == *:* ]]; then
    argument=${run#*:}
  fi
  local test_file="${script_dir}/runtests_${name}.jl"
  if [ ! -f "${test_file}" ]; then
    echo "::error::${test_file} not found"
    failed+=("${run}")
    return
  fi
  core=${free_cores[0]}
  free_cores=("${free_cores[@]:1}")
  log="${log_dir}/${run//[^A-Za-z0-9_]/_}.log"
  echo "Starting ${run} on core ${core}"
  # the test scripts read their argument (e.g. the linear solver) from ARGS
  OMP_PLACES="{${core}}" "${julia}" --color=yes --project="${project}" -e '
    test_file, argument = ARGS
    empty!(ARGS)
    isempty(argument) || push!(ARGS, argument)
    include(test_file)' "${test_file}" "${argument}" > "${log}" 2>&1 &
  local pid=$!
  core_of_pid[${pid}]=${core}
  name_of_pid[${pid}]=${run}
  log_of_pid[${pid}]=${log}
  start_of_pid[${pid}]=${SECONDS}
}

# waits for the next test to complete, prints its log and frees its core
reap() {
  local pid status
  wait -n -p pid
  status=$?
  local run=${name_of_pid[${pid}]} duration=$(( SECONDS - start_of_pid[${pid}] ))
  free_cores+=("${core_of_pid[${pid}]}")
  echo "::group::${run} ($( [ "${status}" -eq 0 ] && echo passed || echo "FAILED with exit code ${status}" ), ${duration} s)"
  cat "${log_of_pid[${pid}]}"
  echo "::endgroup::"
  if [ "${status}" -ne 0 ]; then
    echo "::error::${run} failed (exit code ${status})"
    failed+=("${run}")
  fi
  summary+=("| ${run} | $( [ "${status}" -eq 0 ] && echo passed || echo "**failed**" ) | ${duration} s |")
  unset "core_of_pid[${pid}]" "name_of_pid[${pid}]" "log_of_pid[${pid}]" "start_of_pid[${pid}]"
}

for run in "$@"; do
  while [ "${#free_cores[@]}" -eq 0 ]; do
    reap
  done
  launch "${run}"
done
while [ "${#core_of_pid[@]}" -gt 0 ]; do
  reap
done

if [ -n "${GITHUB_STEP_SUMMARY:-}" ]; then
  {
    echo "| Test | Status | Duration |"
    echo "| :--- | :--- | ---: |"
    printf '%s\n' "${summary[@]}"
  } >> "${GITHUB_STEP_SUMMARY}"
fi

if [ "${#failed[@]}" -gt 0 ]; then
  echo "Failed: ${failed[*]}"
  exit 1
fi
echo "All tests passed: $*"
