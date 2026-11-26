(* ::Package:: *)

BeginPackage["WwpmcHelpers`"]

thisFileDir::usage =
	"thisFileDir[] returns the directory of the file containing the call (works for Get, "<>
	"wolframscript and notebooks evaluated in the front end).";
numericMatrixQ::usage = "numericMatrixQ[e] tests whether e is a matrix of numeric quantities.";

Begin["`Private`"]

thisFileDir[] := DirectoryName[$InputFileName /. "" :> NotebookFileName[]]

numericMatrixQ = MatrixQ[#, NumericQ]&;

End[]

EndPackage[]
