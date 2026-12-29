#!/bin/bash
# Remove the symlinks created by install.sh.
# Ask Mathematica for $UserBaseDirectory, since its default depends on the version.
USERBASE="$(wolframscript -code '$UserBaseDirectory' 2>/dev/null | tr -d '"\r' | grep '^/' | tail -n 1)" || true
# Also clean the default locations, which earlier versions of install.sh used.
for APPS in "${USERBASE:+${USERBASE}/Applications}" "${HOME}/.Mathematica/Applications" \
            "${HOME}/Library/Mathematica/Applications"; do
  [ -n "${APPS}" ] || continue
  for PKG in WwpmcHelpers ExplLorentzAlgebra PhaseSpace EvalFeynCalcME2 EvalFormCalcME2 DipoleIngredients; do
    [ -L "${APPS}/${PKG}" ] && rm "${APPS}/${PKG}" && echo "removed ${APPS}/${PKG}"
  done
done
exit 0
