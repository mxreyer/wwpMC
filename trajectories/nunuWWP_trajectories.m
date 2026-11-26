(* ::Package:: *)

(*Data of Fig. 1: trajectories into the W- photon collinear and the soft region of
  nu_e nu_e~ -> W+ W- gamma for the W-boson and the fermion FF dipoles.
  Requires the helicity amplitudes of MathematicaInternalFormCalcME2s.*)

Needs["WwpmcHelpers`"];
Get[FileNameJoin[{thisFileDir[],"..","setup","nunuWWP.m"}]];
Get[FileNameJoin[{thisFileDir[],"Trajectories.m"}]];

writeTrajectories[{3,5},{dipoles["wBoson"],dipoles["fermion"]},"nunuWWP"];
