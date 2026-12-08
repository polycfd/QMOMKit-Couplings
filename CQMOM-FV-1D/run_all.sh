#!/bin/sh
# Runs the case crossing with every configuration file and plots the results, after building into build/ with
# cmake -S . -B build -DQMOMKIT_DIR=/path/to/qmomkit/install and cmake --build build. The output is written into build/output/<case>/ and the plots
# into build/output/figures/.

set -e
cd "$(dirname "$0")/build"
rm -rf output

for configuration in ../configurations/*.qmom; do ./cqmomTransport1D --case crossing --configuration "$configuration"; done
python3 ../plot_cqmom.py output crossing
