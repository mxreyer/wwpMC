(* ::Package:: *)

(*Evaluation of the FormCalc real-emission matrix elements |M_1|^2, either via the compiled
  C code (CompiledFormCalcME2s) or via the Mathematica-internal helicity amplitudes
  (MathematicaInternalFormCalcME2s).*)

BeginPackage["EvalFormCalcME2`",{"WwpmcHelpers`"}]

compiledFormCalcME2::usage =
	"compiledFormCalcME2[psPoint,fcParams,process] evaluates |M_1|^2 with the executable "<>
	"CompiledFormCalcME2s/<process>/CalcFeynAmp.";
mkHelicityME2Function::usage =
	"mkHelicityME2Function[process,fcParams] loads the helicity amplitudes "<>
	"MathematicaInternalFormCalcME2s/helicityAmplitudes/<process>.m and gives the function "<>
	"psPoint -> |M_1|^2.";
mkCompiledHelicityME2Function::usage =
	"mkCompiledHelicityME2Function[process,fcParams] gives the function psPoint -> |M_1|^2 of the "<>
	"helicity amplitudes compiled in machine precision. Non-finite results are replaced by 0.";

{fcAlfa,fcAlfa2,fcEL,fcCW,fcCW2,fcSW,fcSW2,fcMZ,fcMZ2,fcME,fcME2,fcMW,fcMW2,fcMH,fcMH2};

Begin["`Private`"]

packageDir = DirectoryName[$InputFileName];

(*the executable runs in a persistent shell, the end of its output is marked by "extprogdone"*)
shell = StartProcess[$SystemShell];

runInShell[command_String] :=
Module[{out=""},
	WriteLine[shell,command<>"; echo extprogdone"];
	While[!StringEndsQ[StringTrim[out],"extprogdone"], out = out<>ReadString[shell,EndOfBuffer]];
	StringDrop[StringTrim[out],-StringLength["extprogdone"]]
	];

compiledFormCalcME2[psPoint_?numericMatrixQ,fcParams_,process_] :=
Module[{executable,args,out},
	executable = FileNameJoin[{packageDir,"CompiledFormCalcME2s",process,"CalcFeynAmp"}];
	If[!FileExistsQ[executable],
		Print["compiledFormCalcME2: ",executable," not found (see CompiledFormCalcME2s/README.md)."];
		Return[$Failed]];
	args = Join[{fcMW,fcMZ,fcMH,fcME,fcAlfa}/.fcParams,Flatten[psPoint]];
	out = runInShell[executable<>" "<>StringRiffle[SetPrecision[args,$MachinePrecision]]];
	If[StringContainsQ[out,"nan"],
		Print["compiledFormCalcME2: evaluation yields nan, return 0."]; 0,
		SetPrecision[ToExpression[StringReplace[StringSplit[out][[-1]],"e"->"*10^"]],16]]
	];

helicityArguments[psPoint_] := Module[{p,e},
	p = Norm/@psPoint[[;;,2;;4]];
	e = psPoint[[;;,2;;4]]/p;
	Flatten[MapThread[{#1,#2}&,{p,e}]]
	];

mkHelicityME2Function[process_,fcParams_] :=
Module[{amplitudes},
	amplitudes = Get[FileNameJoin[{packageDir,"MathematicaInternalFormCalcME2s","helicityAmplitudes",
		process<>".m"}]]/.fcParams;
	Function[psPoint,Plus@@((#*Conjugate[#])&/@
		((amplitudes[#]@@helicityArguments[psPoint])&/@Keys[amplitudes]))]
	];

(*The amplitudes evaluated for symbolic arguments give |M_1|^2 as one expression, which is
  compiled (Compile eliminates common subexpressions). The phases are complex, also along z.*)
mkCompiledHelicityME2Function[process_,fcParams_] :=
Module[{amplitudes,args,me2},
	amplitudes = Get[FileNameJoin[{packageDir,"MathematicaInternalFormCalcME2s","helicityAmplitudes",
		process<>".m"}]]/.N[Normal[fcParams]];
	args = Array[Unique["arg"]&,Length[First[First[amplitudes]]]];
	me2 = Total[Re[#*Conjugate[#]]&/@((#@@args)&/@Values[amplitudes])]/.
		HoldPattern[If[c_,1,z_]]:>If[c,1.+0.I,z];
	With[{compiled=Compile[Evaluate[{#,_Real}&/@args],Evaluate[me2],
			RuntimeOptions->{"Speed","RuntimeErrorHandler"->Function[Indeterminate]}]},
		Function[psPoint,With[{res=Quiet[compiled@@N[helicityArguments[psPoint]],CompiledFunction::cfne]},
			If[NumericQ[res],res,
				Print["mkCompiledHelicityME2Function: evaluation yields ",res,", return 0."]; 0.]]]]
	];

End[]

EndPackage[]
