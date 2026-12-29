#!/bin/bash
# Make the wwpMC Mathematica packages available to Mathematica (incl. parallel subkernels)
# by symlinking packages/* into $UserBaseDirectory/Applications.
set -e
BDIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" >/dev/null 2>&1 && pwd )"
# Ask Mathematica for $UserBaseDirectory, since its default depends on the version.
USERBASE="$(wolframscript -code '$UserBaseDirectory' 2>/dev/null | tr -d '"\r' | grep '^/' | tail -n 1)" || true
if [ -z "${USERBASE}" ]; then
  echo "could not determine \$UserBaseDirectory, check that this command prints a directory:" >&2
  echo "  wolframscript -code '\$UserBaseDirectory'" >&2
  exit 1
fi
APPS="${USERBASE}/Applications"
echo "installing to ${APPS}"
mkdir -p "${APPS}"
for PKG in WwpmcHelpers ExplLorentzAlgebra PhaseSpace EvalFeynCalcME2 EvalFormCalcME2 DipoleIngredients; do
  if [ -e "${APPS}/${PKG}" ] && [ ! -L "${APPS}/${PKG}" ]; then
    echo "${APPS}/${PKG} exists and is not a symlink - skipping"; continue
  fi
  ln -sfn "${BDIR}/packages/${PKG}" "${APPS}/${PKG}"
  echo "linked ${PKG}"
done
