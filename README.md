# wwpMC

[![arXiv](https://img.shields.io/badge/arXiv-2612.24392-b31b1b.svg)](https://arxiv.org/abs/2612.24392)

> Refactored from my hand-written private implementation using [Claude
> Code](https://claude.com/claude-code).
> Tested to reproduce the published numbers (compare
> `reference-results-paper/` vs `reference-results-repo/`).

`wwpMC` is a Mathematica Monte Carlo code that computes dipole-subtracted real-emission
cross sections and integrated dipole terms for electroweak $2\to2$ processes with an additional
photon. It implements the dipole subtraction terms for photon emission off W bosons
(final-final and final-initial) proposed in

> S. Dittmaier, M. Reyer, *Dipole subtraction for photon radiation off W bosons,*
> [arXiv:2612.24392](https://arxiv.org/abs/2612.24392),

together with the fermion dipoles of [hep-ph/9904440](https://arxiv.org/abs/hep-ph/9904440)
that serve as surrogates and for the initial-state electron. It reproduces all `wwpMC`
results of the paper for

* $\nu_\mathrm{e} \bar\nu_\mathrm{e} \to \mathrm{W}^+ \mathrm{W}^- \gamma$ (FF W-boson dipoles, Sect. 5.2, Table 1, Figs. 1, 3),
* $\gamma \mathrm{e}^- \to \mathrm{W}^- \nu_\mathrm{e} \gamma$ (FI W-boson dipole + IF fermion dipole, Sect. 5.3, Table 2, Figs. 5, 6).

## Requirements

| for | software (versions used for the paper) |
|---|---|
| everything | Mathematica 13 (`wolframscript`), [FeynCalc](https://feyncalc.github.io) 9.3.1 with FeynArts 3.11 |
| MC integration | [Cuba](https://feynarts.de/cuba) 4.2.2 (MathLink executable `Vegas`) |
| real-emission matrix elements | [FeynArts](https://feynarts.de) 3.11, [FormCalc](https://feynarts.de/formcalc) 9.10 |
| FormCalc C code (optional cross-checks) | [LoopTools](https://feynarts.de/looptools) 2.16, gcc/g++/gfortran, GNU make |
| plots / tables | python3, numpy, matplotlib |

Paths to external tools are taken from environment variables (defaults in brackets):

```sh
export WWPMC_CUBA_VEGAS=/path/to/Cuba-4.2.2/bin/Vegas     # [~/local/Cuba-4.2.2/bin/Vegas]
export WWPMC_LOOPTOOLS_LIB=/path/to/LoopTools/<arch>/lib   # [~/local/LoopTools/lib]
export WWPMC_FORMCALC_TOOLS=/path/to/FormCalc/tools        # [~/local/FormCalc/tools]
```

## Installation

1. Make sure that Mathematica finds FeynCalc, FeynArts and FormCalc. If FeynArts and FormCalc are
   not on the search path yet, add the directories containing `FeynArts.m` and `FormCalc.m` to
   `$Path` in `$UserBaseDirectory/Kernel/init.m` (`wolframscript -code '$UserBaseDirectory'`
   prints the location):
   ```mathematica
   $Path = Join[{"/path/to/FeynArts", "/path/to/FormCalc"}, $Path];
   ```
2. Make the Mathematica packages in `packages/` known to Mathematica (symlinks into
   `$UserBaseDirectory/Applications`, also used by the parallel kernels; requires `wolframscript`):
   ```sh
   ./install.sh
   ```
3. Generate the FormCalc helicity amplitudes of the real-emission matrix elements $\vert\mathcal M_1\vert^2$. The
   setups compile them in machine precision for the MC integrations (`realME2`) and evaluate
   them in high precision for the trajectories (`realME2Helicity`):
   ```sh
   packages/EvalFormCalcME2/MathematicaInternalFormCalcME2s/mk_helicity_amps.sh
   ```
4. *(optional, cross-checks)* Build the FormCalc C code of $\vert\mathcal M_1\vert^2$ (`realME2CalcFeynAmp`):
   ```sh
   packages/EvalFormCalcME2/CompiledFormCalcME2s/compile_all.sh
   ```

The FeynCalc Born matrix elements $\vert\mathcal M_0\vert^2$ (with one W polarization vector kept open, as needed
for $T_0^\mu T_0^{\nu\ast}$, unitary gauge) are shipped in `packages/EvalFeynCalcME2/FeynCalcME2s/{nunuWW,PeWnu}`;
they can be regenerated with `packages/EvalFeynCalcME2/FeynCalcME2s/mk_all_mes.sh`.

## Reproducing the paper

All Mathematica scripts can be run from the repository root with `wolframscript` or opened and
evaluated in the front end. The integration drivers are steered by variables defined before
loading them: `subtraction` (`"wBoson"`: W-boson dipoles, `"fermion"`: fermion surrogate
dipoles), `nVegasIntegration` ($10^7$ by default, $10^6$ for the runs behind the "cloud" plots
of Figure 3 and Figure 6), `nVegasWarmup`, `nVegasEventgen`, `useMultithreading` and `nKernels`.

```sh
# example: one entry of Table 1
wolframscript -code 'subtraction="fermion"; Get["integration/integrate_nunuWW_RS.m"]'
```

| paper | script | settings |
|---|---|---|
| Table 1, $\sigma^\mathrm{RS}$ | `integration/integrate_nunuWW_RS.m` | `subtraction` $\in$ {`"wBoson"`, `"fermion"`} |
| Table 1, $\sigma_\mathrm{fin}^\mathrm{I}$ | `integration/integrate_nunuWW_I.m` | same |
| Table 2, $\sigma^\mathrm{RS}$ | `integration/integrate_PeWnu_RS.m` | same |
| Table 2, $\sigma_\mathrm{fin}^\mathrm{I,endp}$ | `integration/integrate_PeWnu_I.m` | same |
| Table 2, $\sigma^\mathrm{I,conv}$ | `integration/integrate_PeWnu_KP.m` | same |
| Tables 1, 2, $\sigma_\mathrm{fin}^\mathrm{R}$ | `python3 integration/combine-RSI.py [--points 1M]` | sums the above |
| Fig. 1 | `trajectories/nunuWWP_trajectories.m`, then `python3 plotting/plot_figures.py traj` | |
| Fig. 5 | `trajectories/PeWnuP_trajectories.m`, then `python3 plotting/plot_figures.py traj` | |
| Fig. 3 | `integration/integrate_nunuWW_RS.m`, then `python3 plotting/plot_figures.py clouds` | both `subtraction`, `nVegasIntegration=10^6` |
| Fig. 6 (wwpMC) | `integration/integrate_PeWnu_RS.m`, then `python3 plotting/plot_figures.py clouds` | both `subtraction`, `nVegasIntegration=10^6` |

The drivers run a warmup ($10^5$ points) and the integration; the RS drivers continue with $10^5$
further points whose $\vert\mathcal M_1\vert^2/\vert\mathcal M_\mathrm{sub}\vert^2$ values are written to `plotting/data/` for the cloud
plots. Results and Vegas state files go to `integration/output/<process>_<part>/`; an
interrupted integration continues from its state file. Use `--usetex` for LaTeX-typeset plots
and `--format pgf` for the format used in the paper.

The results of the published runs (obtained with this repo) are contained in `reference-results-paper/`:

```sh
python3 integration/combine-RSI.py --dir reference-results-paper               # 10^7 points
python3 integration/combine-RSI.py --dir reference-results-paper --points 1M   # 10^6 points
```

The Sherpa results and the $\sigma_\mathrm{fin}^\mathrm{R}$ comparison figures (Figs. 2, 4, 7 and the Sherpa panels of
Fig. 6) are not part of this repository.

## Where to find what

| paper | code |
|---|---|
| parameters, $G_\mu$ scheme | `setup/Common.m` (`smParameters`), `setup/{nunuWWP,PeWnuP}.m` (`smInputs`) |
| cuts | `setup/{nunuWWP,PeWnuP}.m` (`cut`), `PhaseSpace.m` (`beamAngleCut`, `pseudoRapidityCut`) |
| dipole variables $y$, $z$, $x$, mappings $\tilde\Phi_0$ (FF, FI, IF) | `DipoleIngredients/DipoleKinematics.m` (`dipoleVariableRules`) |
| Sudakov decomposition, $n^\mu$, $k_\perp$, $\tilde g_\mathrm{L}$ | `DipoleKinematics.m` (`dipoleNSud`, `dipoleKTSud`, `dipoleGL`) |
| $g_{W j,\mu\nu}^\mathrm{(sub)}$, $g_{W a,\mu\nu}^\mathrm{(sub)}$ | `DipoleIngredients/SplittingFunctions.m` (`wBosonDipoleFF`, `wBosonDipoleFI`) |
| surrogate fermion dipoles (FF, FI), IF fermion dipole | `SplittingFunctions.m` (`fermionDipoleFF`, `fermionDipoleFI`, `fermionDipoleIF`) |
| one dipole term $\vert\mathcal M_{\mathrm{sub},ij}\vert^2$ | `DipoleIngredients/DipoleTerms.m` (`getDipoleTerm`) |
| $\vert\mathcal M_1\vert^2-\vert\mathcal M_\mathrm{sub}\vert^2$ | `DipoleTerms.m` (`getRS`), `integration/integrate_*_RS.m` |
| integrated dipoles in dimensional regularization (App. A) | `DipoleIngredients/IntegratedDipoles/*.m`, `IntegratedDipoleTerms.m` (`getIntDipoleTerm`) |
| $x$-convolution kernels $\mathcal{G}(P_{ia}^2,x)$ | `IntegratedDipoles/*-plusDist.m`, `IntegratedDipoleTerms.m` (`getPlusDistTerm`) |
| $x$ convolution at fixed $P_{ia}^2$ | `PhaseSpace.m` (`vegasIntegrateConvolution`, `mkReducedBornFI`), `integration/integrate_PeWnu_KP.m` |
| Goldstone-boson Born matrix elements | Ward identity $\varepsilon \to p/M_\mathrm{W}$, `setup/Common.m` (`goldstoneME2`) |
| 3-body phase-space parametrizations (App. B) | `PhaseSpace.m` (`mk3BodyPSPoint`, `vegasIntegrate3Body`) |
| phase-space trajectories | `trajectories/Trajectories.m`, `PhaseSpace.m` (`psPointsFromParams`) |

## Conventions

Integrated dipoles are given in
dimensional regularization for the soft singularity, and only their finite parts ($\mu = \sqrt{s}$)
enter $\sigma_\mathrm{fin}^\mathrm{I}$. The Born matrix elements in the dipole terms are evaluated in unitary gauge.

## Layout

```
packages/                  Mathematica packages (linked by install.sh)
  WwpmcHelpers/              file locations, numeric tests
  ExplLorentzAlgebra/        explicit four-vector algebra
  PhaseSpace/                phase-space points and parametrizations, Vegas integrations, cuts
  EvalFeynCalcME2/           evaluation of the FeynCalc |M_0|^2; FeynCalcME2s/: Born MEs and generators
  EvalFormCalcME2/           evaluation of the FormCalc |M_1|^2 (helicity amplitudes; C code for cross-checks)
  DipoleIngredients/         differential and integrated dipole terms
setup/                     processes: parameters, matrix elements, cuts, dipoles
integration/               MC integration drivers, combine-RSI.py
trajectories/              phase-space trajectories into the soft and collinear regions
plotting/                  plot_figures.py (data/ and plots/ are created by the scripts)
reference-results-paper/   Vegas results of the published runs (obtained with precursor of this repo)
reference-results-repo/    Vegas results of the runs with this repo
```

## License

`wwpMC` is released under the [MIT License](LICENSE). The external tools it uses (FeynCalc,
FeynArts, FormCalc, LoopTools, Cuba, Mathematica) are not part of this repository and come
with their own licenses. If you use `wwpMC` in scientific work, please cite the paper above.
