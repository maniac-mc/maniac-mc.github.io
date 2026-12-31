#!/bin/bash
# Check how pair_coeff lines are read: two neutral atoms, 4 Angstrom apart.
# Reference energies: 4*eps*((sigma/r)^12 - (sigma/r)^6)
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
source ../../lib.sh

scratch="$(mktemp -d)"
trap 'rm -rf "$scratch"' EXIT
log="$scratch/log"

# run_maniac <parameter lines>
run_maniac() {
    printf '%s\n' "$1" > "$scratch/parameters.inc"
    "$MANIAC_BUILD_DIR/maniac" -i input.maniac -d topology.data \
        -p "$scratch/parameters.inc" -o "$scratch/" > "$log" 2>&1
}

# expect_energy <name> <reference> <parameter lines>
expect_energy() {
    if run_maniac "$3" && assert_toteng_within "$log" "$2" 1e-5; then
        echo "✅ [PASS] $1"
    else
        echo "❌ [FAIL] $1"
        exit 1
    fi
}

# expect_abort <name> <message> <parameter lines>
expect_abort() {
    if ! run_maniac "$3" && grep -q "$2" "$log"; then
        echo "✅ [PASS] $1"
    else
        echo "❌ [FAIL] $1"
        exit 1
    fi
}

# parameters
self1="pair_coeff 1 1 0.1 2.0"
self2="pair_coeff 2 2 0.4 4.0"

# Mixed values are epsilon = 0.2 and sigma = 3.0
expect_energy "missing cross pair is mixed" -0.117042 "$self1
$self2"

expect_energy "given cross pair is kept" -0.011210 "$self1
$self2
pair_coeff 1 2 0.05 2.5"

# check keeping explicit zero values of sigma and epsilon
expect_energy "explicit zero is kept" 0.0 "$self1
$self2
pair_coeff 1 2 0.0 0.0"

# reversed order is acceptable as well
expect_energy "explicit zero is kept (reversed order)" 0.0 "$self1
$self2
pair_coeff 2 1 0.0 0.0"

# both self-parameters must be defined first
expect_abort "missing type is refused" "Missing pair_coeff for atom type 2" "$self1
pair_coeff 1 2 0.05 2.5"

# Missplet raises an error
expect_abort "misspelt keyword is refused" "Missing pair_coeff for atom type 1" "pair_coef 1 1 0.1
2.0
$self2"

# Missplet for mixed part
expect_energy "misspelt cross pair is mixed" -0.117042 "$self1
$self2
pair_coef 1 2 0.05 2.5"

if ! grep -q "Unknown keyword in parameter file: pair_coef" "$log"; then
    echo "❌ [FAIL] misspelt cross pair gives no warning"
    exit 1
fi

