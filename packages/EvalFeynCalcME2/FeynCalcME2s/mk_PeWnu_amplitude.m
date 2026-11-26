(* ::Package:: *)

(*Born matrix elements of gamma e- -> W- nu_e (3: W-) in PeWnu/ampSquared<pol>.m;
  pol: S summed, U open polarization vector. Usage: wolframscript -script <this file>*)

Needs["WwpmcHelpers`"];
Get[FileNameJoin[{thisFileDir[],"BornME2Generation.m"}]];

amp = squaredAmplitude[{V[1],F[2,{1}],V[3],F[1,{1}]}];
photonSum = {{1},photonPolarizationSum[#1,#2,#3,n1]&};
wSum = {{3},massivePolarizationSum[#1,#2,#3,SMP["m_W"]]&};
Do[
	writeBornME2[amp,me2[[2]],{0,SMP["m_e"],SMP["m_W"],0},
		FileNameJoin[{thisFileDir[],"PeWnu","ampSquared"<>me2[[1]]<>".m"}]],
	{me2,{{"SSSS",{photonSum,wSum}},{"SSUS",{photonSum}}}}];
