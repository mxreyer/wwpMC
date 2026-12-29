# FormCalc C code of the real-emission matrix elements (cross-checks)

The integrations use the compiled helicity amplitudes of `../MathematicaInternalFormCalcME2s`.
The FormCalc C code built here is an independent implementation of the same $\vert\mathcal M_1\vert^2$ and is
kept for cross-checks (`realME2CalcFeynAmp` in `setup/{nunuWWP,PeWnuP}.m`).

`<process>/feynAmp.wl` generates the FormCalc C code of the unpolarized squared real-emission
matrix element of `<process>` (`nunuWWP`, `PeWnuP`) in unitary gauge;
`<process>/CalcFeynAmp.cpp` evaluates it for a phase-space point given on the
command line:

    CalcFeynAmp m_W m_Z m_H m_e alpha p1^0 p1^1 p1^2 p1^3 ... p5^3

It is called by `EvalFormCalcME2`compiledFormCalcME2`.

Build everything with `compile_all.sh` (requirements listed there). `Master_Makefile` is linked
into the process directories as `Makefile`, and `model_sm.h` replaces the FormCalc model file
`SM.ch`.
