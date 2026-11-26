(* ::Package:: *)

(*sigma_RS of nu_e nu_e~ -> W+ W- gamma (paper Table 1) and the data of the cloud plot (Fig. 3).
  Settings that may be defined before loading this file: subtraction ("wBoson" or "fermion"),
  nVegasWarmup, nVegasIntegration, nVegasEventgen, useMultithreading, nKernels.*)

Needs["WwpmcHelpers`"];
If[!ValueQ[subtraction], subtraction = "wBoson"];
If[!ValueQ[nVegasWarmup], nVegasWarmup = 10^5];
If[!ValueQ[nVegasIntegration], nVegasIntegration = 10^7];
If[!ValueQ[nVegasEventgen], nVegasEventgen = 10^5];
If[!ValueQ[useMultithreading], useMultithreading = True];
If[!ValueQ[nKernels], nKernels = Automatic];

Get[FileNameJoin[{thisFileDir[],"..","setup","nunuWWP.m"}]];
Get[FileNameJoin[{thisFileDir[],"VegasRuns.m"}]];

(*momenta p1,p2,p3 of the phase-space parametrization: W-, W+, photon*)
psPermutation = FindPermutation[{1,2,3,4,5},{1,2,3,4,5}];
rsDipoles = dipoles[subtraction];
rsIntegrand[psPoint_?numericMatrixQ] := getRS[Permute[psPoint,psPermutation],realMasses,smParams,
	rsDipoles,realME2,"cutBorn"->cut,"cutReal"->cut]["rs"];
rsIntegrandLogged[psPoint_?numericMatrixQ] := getRS[Permute[psPoint,psPermutation],realMasses,
	smParams,rsDipoles,realME2,"cutBorn"->cut,"cutReal"->cut,"log"->True]["rs"];
integrate[f_][nPoints_,stateFile_,gridNo_] := vegasIntegrate3Body[f,sqrtS,
	Sequence@@Permute[realMasses,psPermutation][[3;;5]],Sequence@@vegasSettings[nPoints,stateFile,gridNo]];

If[useMultithreading, setupParallelKernels[nKernels,{rsIntegrand,rsIntegrandLogged}]];

label = runLabel[subtraction,nVegasIntegration];
runVegas[integrate[rsIntegrand],"nunuWW_RS",label,nVegasWarmup,nVegasIntegration];
If[!FileExistsQ[outputFile["nunuWW_RS",label,"eventgen","m"]],
	exportCloudData[
		runEventGeneration[integrate[rsIntegrandLogged],"nunuWW_RS",label,nVegasIntegration,nVegasEventgen],
		FileNameJoin[{thisFileDir[],"..","plotting","data","nunuWWP_clouds_"<>label}]]];
