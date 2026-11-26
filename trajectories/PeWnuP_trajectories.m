(* ::Package:: *)

(*Data of Fig. 5: trajectories into the W- photon collinear and the soft region of
  gamma e- -> W- nu_e gamma for the W-boson and the fermion FI dipoles (each with the IF
  electron dipole). Requires the helicity amplitudes of MathematicaInternalFormCalcME2s.*)

Needs["WwpmcHelpers`"];
Get[FileNameJoin[{thisFileDir[],"..","setup","PeWnuP.m"}]];
Get[FileNameJoin[{thisFileDir[],"Trajectories.m"}]];

writeTrajectories[{3,5},{dipoles["wBoson"],dipoles["fermion"]},"PeWnuP"];
