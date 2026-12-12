#!/bin/sh
set -eu
runbio() { sh ../scripts/runtime.sh "scripts/$1.py" "$2"; }
role=$1
if [ "$#" = 2 ]; then
 sh ../scripts/runtime.sh scripts/lockdata.py "$role" "$2"
fi
runbio score "$role"
runbio metrics "$role"
runbio verify "$role"
