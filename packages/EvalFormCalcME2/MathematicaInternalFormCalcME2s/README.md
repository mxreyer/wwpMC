# Mathematica-internal helicity amplitudes

Real-emission matrix elements $\vert\mathcal M_1\vert^2$, generated with FeynArts and FormCalc in Feynman gauge
(requires `install.sh` to have been run):

```sh
./mk_helicity_amps.sh
```

* `HelicityAmplitudes.m` builds the amplitudes of a $2\to3$ process,
* `mk_<process>_asHelicityAmp.m` defines the process,
* `helicityAmplitudes/<process>.m` (generated) holds the association helicities $\to$ amplitude.

The generated functions do not depend on FormCalc. They are evaluated in high precision by
`EvalFormCalcME2`mkHelicityME2Function` (trajectories) and compiled in machine precision by
`EvalFormCalcME2`mkCompiledHelicityME2Function` (MC integrations).
