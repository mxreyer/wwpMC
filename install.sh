#!/bin/bash
# Make the wwpMC Mathematica packages available to Mathematica (incl. parallel subkernels)
# by symlinking packages/* into $UserBaseDirectory/Applications.
set -e
BDIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" >/dev/null 2>&1 && pwd )"
case "$(uname -s)" in
  Linux)  APPS="${HOME}/.Mathematica/Applications" ;;
  Darwin) APPS="${HOME}/Library/Mathematica/Applications" ;;
  *) echo "unknown system"; exit 1 ;;
esac
mkdir -p "${APPS}"
for PKG in WwpmcHelpers ExplLorentzAlgebra PhaseSpace EvalFeynCalcME2 EvalFormCalcME2 DipoleIngredients; do
  if [ -e "${APPS}/${PKG}" ] && [ ! -L "${APPS}/${PKG}" ]; then
    echo "${APPS}/${PKG} exists and is not a symlink - skipping"; continue
  fi
  ln -sfn "${BDIR}/packages/${PKG}" "${APPS}/${PKG}"
  echo "linked ${PKG}"
done
