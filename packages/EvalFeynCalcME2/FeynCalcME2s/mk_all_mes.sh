#!/bin/bash
# Regenerate the FeynCalc Born matrix elements nunuWW/ and PeWnu/ (unitary gauge).
# Requires FeynCalc with FeynArts (the shipped files were made with FeynCalc 9.3.1, FeynArts 3.11).
set -e
DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
for SCRIPT in mk_nunuWW_amplitude.m mk_PeWnu_amplitude.m; do
  echo "${SCRIPT}"
  wolframscript -script "${DIR}/${SCRIPT}"
done
