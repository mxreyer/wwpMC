(* ::Package:: *)

(*sigma_I,endp,fin of gamma e- -> W- nu_e gamma (paper Table 2): finite part of the endpoint
  contributions of the integrated FI and IF dipoles in dimensional regularization at
  mu = sqrt(s). The x convolution is computed by integrate_PeWnu_KP.m. Settings that may be
  defined before loading this file: subtraction ("wBoson" or "fermion"), nVegasWarmup,
  nVegasIntegration, useMultithreading, nKernels.*)

Needs["WwpmcHelpers`"];
If[!ValueQ[subtraction], subtraction = "wBoson"];
If[!ValueQ[nVegasWarmup], nVegasWarmup = 10^5];
If[!ValueQ[nVegasIntegration], nVegasIntegration = 10^7];
If[!ValueQ[useMultithreading], useMultithreading = True];
If[!ValueQ[nKernels], nKernels = Automatic];

Get[FileNameJoin[{thisFileDir[],"..","setup","PeWnuP.m"}]];
Get[FileNameJoin[{thisFileDir[],"VegasRuns.m"}]];

iDipoles = intDipoles[subtraction];
iIntegrand[psPoint_?numericMatrixQ] :=
	getIntDipoleSum[psPoint,bornMasses,iDipoles,smParams,muDimReg,"cut"->cut]["finite"];
integrate[nPoints_,stateFile_,gridNo_] := vegasIntegrate2Body[iIntegrand,sqrtS,
	bornMasses[[3]],bornMasses[[4]],Sequence@@vegasSettings[nPoints,stateFile,gridNo]];

If[useMultithreading, setupParallelKernels[nKernels,{iIntegrand}]];

runVegas[integrate,"PeWnu_I",runLabel[subtraction,nVegasIntegration],nVegasWarmup,nVegasIntegration];
