(* ::Package:: *)

With[{dir=DirectoryName[$InputFileName]},
	Get[FileNameJoin[{dir,#}]]&/@{
		"DipoleKinematics.m",
		"SplittingFunctions.m",
		"DipoleTerms.m",
		"IntegratedDipoleTerms.m"}];
