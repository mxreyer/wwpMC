(* ::Package:: *)

(*Vegas runs of the integration drivers. Results and Vegas state files are written to
  integration/output/<process>/<label>_<stage>.{m,state}. An existing state file of the
  integration stage is continued instead of starting a new warmup.*)

Needs["WwpmcHelpers`"];
Needs["PhaseSpace`"];
Needs["DipoleIngredients`"];

vegasRunsDir = thisFileDir[];

runLabel[dipoles_,nPoints_] := dipoles<>"_"<>
	If[Divisible[nPoints,10^6],ToString[nPoints/10^6]<>"M",ToString[nPoints]];

vegasSettings[nPoints_,stateFile_,gridNo_] := {
	PrecisionGoal->10,MaxPoints->nPoints,Cuba`StateFile->stateFile,Cuba`RetainStateFile->True,
	Cuba`GridNo->gridNo,Cuba`PseudoRandomSeed->3951};

setupParallelKernels[nKernels_,definitions_] := (
	If[$KernelCount==0,If[nKernels===Automatic,LaunchKernels[],LaunchKernels[nKernels]]];
	(*Vegas wraps the integrand in a symbol of the context Cuba`Vegas`. Without distributing it, the
	  subkernels return the integrand unevaluated and all points are evaluated on the main kernel.*)
	Cuba`MapSample = ParallelMap[##,DistributedContexts->{"Global`","Cuba`Vegas`"}]&;
	DistributeDefinitions@@definitions;
	Print["Vegas integrand evaluated on ",$KernelCount," parallel kernels."]);

outputFile[process_,label_,stage_,ext_] :=
	FileNameJoin[{vegasRunsDir,"output",process,label<>"_"<>stage<>"."<>ext}];

(*integrate[nPoints,stateFile,gridNo] runs Vegas; gridNo 1 passes the warmup grid on*)
runVegas[integrate_,process_,label_,nWarmup_,nIntegration_] :=
Module[{file,result},
	file[stage_,ext_] := outputFile[process,label,stage,ext];
	Quiet[CreateDirectory[DirectoryName[file["integration","m"]],CreateIntermediateDirectories->True]];
	Which[
		!FileExistsQ[file["integration","state"]],
			Print["Warmup run with ",nWarmup," points"];
			Put[integrate[nWarmup,file["warmup","state"],1],file["warmup","m"]];
			Print["Integration run with ",nIntegration," points"];
			Put[integrate[nIntegration,file["integration","state"],1],file["integration","m"]],
		!FileExistsQ[file["integration","m"]],
			Print["Continue the integration run from ",file["integration","state"]];
			Put[integrate[nIntegration,file["integration","state"],0],file["integration","m"]]];
	result = Get[file["integration","m"]];
	Print[label,": (",result[[1,1]]," +- ",result[[1,2]],") pb"];
	result
	];

(*Continues the integration run with nEvents further points and logs them (getRS with
  "log"->True). Gives the log of all events, collected from all kernels.*)
runEventGeneration[integrate_,process_,label_,nIntegration_,nEvents_] :=
Module[{stateFile,result},
	stateFile = outputFile[process,label,"eventgen","state"];
	CopyFile[outputFile[process,label,"integration","state"],stateFile,OverwriteTarget->True];
	resetRSLog[];
	If[$KernelCount>0, ParallelEvaluate[resetRSLog[]]];
	Print["Event generation with ",nEvents," points"];
	result = integrate[nIntegration+nEvents,stateFile,0];
	Put[result,outputFile[process,label,"eventgen","m"]];
	Join[getRSLog[],If[$KernelCount>0,Flatten[ParallelEvaluate[getRSLog[]],1],{}]]
	];

(*CSV files of the cloud plots: alpha, theta and soft variable of each dipole, real, dipole sum
  and their ratio for all events with non-vanishing real or dipole contribution*)
exportCloudData[log_,dir_] :=
Module[{events},
	events = Select[log,(#["real"]!=0||#["dipoleSum"]!=0)&];
	Quiet[CreateDirectory[dir,CreateIntermediateDirectories->True]];
	Do[Export[FileNameJoin[{dir,key<>ToString[i]<>".csv"}],N[events[[;;,Key[key],i]]]],
		{key,{"alpha","theta","softVar"}},{i,Length[events[[1,"alpha"]]]}];
	Do[Export[FileNameJoin[{dir,key<>".csv"}],N[events[[;;,Key[key]]]]],
		{key,{"ros","dipoleSum","real"}}];
	Print["Wrote ",Length[events]," events to ",dir]
	];
