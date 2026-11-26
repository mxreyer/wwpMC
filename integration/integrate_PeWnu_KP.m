(* ::Package:: *)

(*sigma_I,conv of gamma e- -> W- nu_e gamma (paper Table 2): x convolution (plus distribution)
  of the integrated FI and IF dipoles, integrated over x, P_ia^2 and an azimuth with P_ia^2 held
  fixed between the x-dependent and the x=1 term. Settings that may be defined before loading
  this file: subtraction ("wBoson" or "fermion"), nVegasWarmup, nVegasIntegration,
  useMultithreading, nKernels.*)

Needs["WwpmcHelpers`"];
If[!ValueQ[subtraction], subtraction = "wBoson"];
If[!ValueQ[nVegasWarmup], nVegasWarmup = 10^5];
If[!ValueQ[nVegasIntegration], nVegasIntegration = 10^7];
If[!ValueQ[useMultithreading], useMultithreading = True];
If[!ValueQ[nKernels], nKernels = Automatic];

Get[FileNameJoin[{thisFileDir[],"..","setup","PeWnuP.m"}]];
Get[FileNameJoin[{thisFileDir[],"VegasRuns.m"}]];

kpDipoles = intDipoles[subtraction];
kpIntegrand[part_][x_,psPoint_] := getPlusDistSum[x,part,psPoint,bornMasses,kpDipoles,smParams];
(*W- (3) emitter, e- (2) spectator*)
integrate[nPoints_,stateFile_,gridNo_] := vegasIntegrateConvolution[kpIntegrand["1"],kpIntegrand["x"],
	sqrtS,bornMasses[[3]],bornMasses[[4]],2,3,cut,Sequence@@vegasSettings[nPoints,stateFile,gridNo]];

If[useMultithreading, setupParallelKernels[nKernels,{kpIntegrand}]];

runVegas[integrate,"PeWnu_KP",runLabel[subtraction,nVegasIntegration],nVegasWarmup,nVegasIntegration];
