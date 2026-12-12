#!/bin/sh
set -eu
role=$1
sh scripts/process.sh "$role"
sh ../scripts/runtime.sh scripts/expand.py "$role"
sh ../scripts/runtime.sh scripts/metrics.py "Big$role"
sh ../scripts/runtime.sh scripts/verify.py "Big$role"
sh ../scripts/runtime.sh scripts/compare_fits.py "$role"
sh ../scripts/runtime.sh scripts/area.py "$role" "Big$role"
