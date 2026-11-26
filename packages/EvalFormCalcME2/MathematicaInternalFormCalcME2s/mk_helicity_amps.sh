#!/bin/bash
# Generate the helicity amplitudes helicityAmplitudes/{nunuWWP,PeWnuP}.m (|M_1|^2 of the
# integrations and the trajectories).
# Requires FeynArts, FormCalc (including tools/VecSet.m, see WWPMC_FORMCALC_TOOLS) and wolframscript.
set -e
DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
for PROCESS in nunuWWP PeWnuP; do
  wolframscript -script "${DIR}/mk_${PROCESS}_asHelicityAmp.m"
done
