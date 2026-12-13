#!/usr/bin/env bash
set -euo pipefail

# Phase 2 Reproducibility & Golden-Output Regression Runner
# Usage:
#   bash scripts/reproduce_all.sh --generate-golden   # Rebuild, run all modules at CI_N, write tests/golden_checksums.sha256
#   bash scripts/reproduce_all.sh --verify            # Rebuild, run all modules at CI_N, verify against tests/golden_checksums.sha256
#   bash scripts/reproduce_all.sh                     # Defaults to --verify

MODE="${1:---verify}"
GOLDEN_FILE="tests/golden_checksums.sha256"
CI_N=10000

echo "========================================================"
echo "  Collatz Analyzer — Reproducibility & Golden Checksum  "
echo "========================================================"
echo "Date (UTC) : $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
echo "Git Commit : $(git rev-parse --short HEAD 2>/dev/null || echo 'unknown')"
echo "OS         : $(uname -srm)"
echo "CPU        : $(lscpu 2>/dev/null | awk -F: '/Model name/{gsub(/^ +/,"",$2); print $2; exit}' || echo 'unknown')"
echo "Cores      : $(nproc 2>/dev/null || echo 'unknown')"
echo "Compiler   : $(g++ --version | head -n 1)"
echo "Mode       : ${MODE} (CI_N=${CI_N})"
echo "========================================================"

# 1. Clean Release build with -Wall -Wextra -Wpedantic
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j

# 2. Run C++ unit test suite & 1M naive Python reference cross-check
./build/collatz_test
python3 scripts/verify_core_1m.py ./build/collatz_test

# 3. Run deterministic small-N golden suite across modules
run_timed() {
    local label="$1"
    shift
    local t0 t1
    t0=$(date +%s%3N)
    "$@" > /dev/null
    t1=$(date +%s%3N)
    printf "  [OK] %-36s (%4d ms)\n" "$label" "$((t1 - t0))"
}

echo ""
echo "--- Running Deterministic Golden Suite (N=${CI_N}) ---"
run_timed "tree 18"                  ./build/collatz tree 18
run_timed "oddtoodd ${CI_N}"         ./build/collatz oddtoodd "${CI_N}"
run_timed "residue ${CI_N} 64"       ./build/collatz residue "${CI_N}" 64
run_timed "binary ${CI_N} 64"        ./build/collatz binary "${CI_N}" 64
run_timed "near_cex ${CI_N}"         ./build/collatz near_cex "${CI_N}"
run_timed "drift_spectrum ${CI_N} 64" ./build/collatz drift_spectrum "${CI_N}" 64
run_timed "drift_convergence ${CI_N}" ./build/collatz drift_convergence "${CI_N}"
run_timed "theorem_check 20"         ./build/collatz theorem_check 20
run_timed "sieve_verify 14 50000000" ./build/collatz sieve_verify 14 50000000
run_timed "record_sieve 100000 14 2" ./build/collatz record_sieve 100000 14 2
run_timed "glide_sieve 100000 14 2"  ./build/collatz glide_sieve 100000 14 2
run_timed "generalized_phase 5000"   ./build/collatz generalized_phase 5000
run_timed "transfer_spectrum 50000"  ./build/collatz transfer_spectrum 50000
run_timed "coalescence 50000 12"     ./build/collatz coalescence 50000 12
run_timed "crt_adic 50000"           ./build/collatz crt_adic 50000
run_timed "cycle_diophantine"        ./build/collatz cycle_diophantine

# Deterministic CSV outputs (excluding timing columns)
GOLDEN_CSVS=(
    "data/csv/reverse_tree_18.csv"
    "data/csv/odd_to_odd_${CI_N}.csv"
    "data/csv/residue_mod_64_limit_${CI_N}.csv"
    "data/csv/binary_patterns_mod_64_limit_${CI_N}.csv"
    "data/csv/drift_spectrum_mod_64_limit_${CI_N}.csv"
    "data/csv/drift_convergence_limit_${CI_N}.csv"
    "data/csv/theorem_check_k_20.csv"
    "data/csv/terras_2adic_density_k120.csv"
    "data/csv/global_peak_ratio_records_100000.csv"
    "data/csv/global_glide_records_100000.csv"
    "data/csv/generalized_phase_transitions_5000.csv"
    "data/csv/three_adic_stationary_measure.csv"
    "data/csv/coalescence_density_k12.csv"
    "data/csv/crt_2_3_adic_coupling.csv"
    "data/csv/diophantine_1cycles_3n_plus_d.csv"
)

echo ""
if [[ "${MODE}" == "--generate-golden" ]]; then
    sha256sum "${GOLDEN_CSVS[@]}" > "${GOLDEN_FILE}"
    echo "Wrote golden SHA-256 checksums for ${#GOLDEN_CSVS[@]} CSVs to ${GOLDEN_FILE}."
else
    echo "--- Verifying Golden CSV Checksums (${GOLDEN_FILE}) ---"
    sha256sum -c "${GOLDEN_FILE}"
    echo "All ${#GOLDEN_CSVS[@]} golden CSV checksums matched!"
fi
