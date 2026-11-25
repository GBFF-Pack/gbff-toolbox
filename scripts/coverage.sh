#!/usr/bin/env bash
# Combined test coverage for gbff-toolbox.
#
# Measures the Rust code as exercised by BOTH test suites -- `cargo test`
# and the Python tests, which call into the compiled extension -- plus the
# Python wrapper code itself.
#
# Requirements (one-time):
#   rustup component add llvm-tools-preview
#   cargo install cargo-llvm-cov
#   an activated virtual environment with `pip install -r requirements-dev.txt`
#
# Output:
#   coverage-rust.lcov    Rust line coverage (lcov format)
#   coverage-python.xml   Python line coverage (Cobertura XML)
#   a summary of both on the terminal
set -euo pipefail
cd "$(dirname "$0")/.."

if [ -z "${VIRTUAL_ENV:-}" ]; then
    echo "Activate a virtual environment first (maturin installs into it)." >&2
    exit 1
fi

# Instrument every Rust build that follows (cargo test and maturin alike).
source <(cargo llvm-cov show-env --export-prefix)
cargo llvm-cov clean --workspace

cargo test --no-default-features --all-targets
maturin develop
pytest tests/python -q --cov=gbff_toolbox --cov-report=term --cov-report=xml:coverage-python.xml

cargo llvm-cov report --lcov --output-path coverage-rust.lcov
cargo llvm-cov report --summary-only
