(* ::Package:: *)

(*sigma_I,fin of nu_e nu_e~ -> W+ W- gamma (paper Table 1): finite part of the integrated FF
  dipoles in dimensional regularization at mu = sqrt(s). Settings that may be defined before
  loading this file: subtraction ("wBoson" or "fermion"), nVegasWarmup, nVegasIntegration,
  useMultithreading, nKernels.*)

Needs["WwpmcHelpers`"];
If[!ValueQ[subtraction], subtraction = "wBoson"];
If[!ValueQ[nVegasWarmup], nVegasWarmup = 10^5];
If[!ValueQ[nVegasIntegration], nVegasIntegration = 10^7];
If[!ValueQ[useMultithreading], useMultithreading = True];
If[!ValueQ[nKernels], nKernels = Automatic];

Get[FileNameJoin[{thisFileDir[],"..","setup","nunuWWP.m"}]];
Get[FileNameJoin[{thisFileDir[],"VegasRuns.m"}]];

iDipoles = intDipoles[subtraction];
(*s_34 = s - 2 mW^2 is the same at every Born phase-space point, so the integrated dipole
  coefficients are computed once (per kernel) and cached*)
iIntegrand[psPoint_?numericMatrixQ] :=
	getIntDipoleSum[psPoint,bornMasses,iDipoles,smParams,muDimReg,"cut"->cut,
		"cacheCoefficient"->True]["finite"];
integrate[nPoints_,stateFile_,gridNo_] := vegasIntegrate2Body[iIntegrand,sqrtS,
	bornMasses[[3]],bornMasses[[4]],Sequence@@vegasSettings[nPoints,stateFile,gridNo]];

If[useMultithreading, setupParallelKernels[nKernels,{iIntegrand}]];

runVegas[integrate,"nunuWW_I",runLabel[subtraction,nVegasIntegration],nVegasWarmup,nVegasIntegration];
