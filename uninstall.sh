#!/bin/bash
# Remove the symlinks created by install.sh.
case "$(uname -s)" in
  Linux)  APPS="${HOME}/.Mathematica/Applications" ;;
  Darwin) APPS="${HOME}/Library/Mathematica/Applications" ;;
  *) echo "unknown system"; exit 1 ;;
esac
for PKG in WwpmcHelpers ExplLorentzAlgebra PhaseSpace EvalFeynCalcME2 EvalFormCalcME2 DipoleIngredients; do
  [ -L "${APPS}/${PKG}" ] && rm "${APPS}/${PKG}" && echo "removed ${PKG}"
done
exit 0
