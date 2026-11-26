#!/bin/bash
# Generate (FeynArts/FormCalc) and compile the C code for the real-emission matrix elements
# |M_1|^2 of nu nu~ -> W+ W- gamma and gamma e- -> W- nu gamma (unitary gauge).
# The resulting executables <proc>/CalcFeynAmp are called by EvalFormCalcME2`compiledFormCalcME2
# (cross-checks of the compiled helicity amplitudes used in the integrations).
#
# Requirements: wolframscript with FeynArts + FormCalc, gfortran/gcc/g++, GNU make, perl,
# LoopTools (set WWPMC_LOOPTOOLS_LIB to the directory containing libooptools.a).
# Tested with Mathematica 13, FormCalc 9.10, FeynArts 3.11/3.12, LoopTools 2.16.
set -e
BDIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" >/dev/null 2>&1 && pwd )"

for PROCDIR in nunuWWP PeWnuP; do
  echo "${BDIR}/${PROCDIR}"
  ln -sf "${BDIR}/Master_Makefile" "${BDIR}/${PROCDIR}/Makefile"
  make -C "${BDIR}/${PROCDIR}"
done
