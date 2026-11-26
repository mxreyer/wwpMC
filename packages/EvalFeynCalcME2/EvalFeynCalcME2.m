(* ::Package:: *)

(*Numerical evaluation of the FeynCalc Born matrix elements |M_0|^2 in FeynCalcME2s.*)

BeginPackage["EvalFeynCalcME2`",{"FeynCalc`","ExplLorentzAlgebra`"}]

expandME2::usage =
	"expandME2[e] expands the scalar products and Levi-Civita contractions of the FeynCalc "<>
	"expression e.";
mkME2Function::usage =
	"mkME2Function[me2] abbreviates the invariants and powers of the FeynCalc expression me2 and "<>
	"gives {function, arguments}, where the function takes the explicit values of the arguments.";
evalME2::usage =
	"evalME2[{function,arguments},momRules,polRules,smParams] evaluates a matrix element made by "<>
	"mkME2Function for explicit momenta, polarization vectors and parameters (SMP rules).";
me2Tensor::usage =
	"me2Tensor[{eps,epsConj},me2,momRules,smParams] gives the 4x4 tensor T^mu T^nu* obtained by "<>
	"inserting basis vectors for the open polarization vectors eps, epsConj of me2.";

Begin["`Private`"]

expandME2 = ExpandScalarProduct[EpsEvaluate[#]]&;

evalInvariants[e_,momRules_,polRules_] :=
Module[{res},
	res = e/.Pair[Momentum[q1_],Momentum[q2_]] :>
		lorentzProduct[Evaluate[q1/.momRules/.polRules],Evaluate[q2/.momRules/.polRules]];
	res = res/.Eps[Momentum[q1_],Momentum[q2_],Momentum[q3_],Momentum[q4_]] :>
		epsContract[q1/.momRules/.polRules,q2/.momRules/.polRules,
			q3/.momRules/.polRules,q4/.momRules/.polRules];
	res/.momRules/.polRules
	];

(*the abbreviation symbols live in this private context*)
privateSymbol[name_String] := Symbol["EvalFeynCalcME2`Private`"<>name]

abbreviations[e_,head_,name_] := With[{parts=DeleteDuplicates@Cases[e,head,Infinity]},
	AssociationThread[parts,privateSymbol[name<>ToString[#]]&/@Range[Length[parts]]]]

inverse[a_Association] := Association[Reverse/@Normal[a]]

mkME2Function[me2_] :=
Module[{epsRules,spRules,smpRules,powRules,abbreviated,powArgs},
	epsRules = abbreviations[me2,_Eps,"sep"];
	spRules = abbreviations[me2,_Pair,"ssp"];
	smpRules = Association[#->(#/.SMP[x_String]:>privateSymbol[StringReplace[x,"_"->""]])&/@
		DeleteDuplicates@Cases[me2,_SMP,Infinity]];
	abbreviated = me2/.epsRules/.spRules/.smpRules;
	powRules = abbreviations[abbreviated,_Power,"pow"];
	abbreviated = abbreviated/.powRules;
	powArgs = Keys[powRules]/.inverse[spRules]/.inverse[epsRules]/.inverse[smpRules];
	{Function[Evaluate[Join[Values[epsRules],Values[spRules],Values[smpRules],Values[powRules]]],
		Evaluate[abbreviated]],
	 Join[Keys[epsRules],Keys[spRules],Keys[smpRules],powArgs]}
	];

evalME2[{function_Function,args_},momRules_,polRules_,smParams_] :=
	function@@Map[(evalInvariants[#,momRules,polRules]/.smParams)&,args]

me2Tensor[{eps_,epsConj_},me2_,momRules_,smParams_] :=
Module[{indices,lower},
	indices = Array[List,{4,4}];
	lower = Map[If[#[[1]]>=#[[2]],
		evalME2[me2,momRules,{eps->UnitVector[4,#[[1]]],epsConj->UnitVector[4,#[[2]]]},smParams],
		0]&,indices,{2}];
	lower+Conjugate[Map[If[#[[1]]<#[[2]],lower[[#[[2]],#[[1]]]],0]&,indices,{2}]]
	];

End[]

EndPackage[]
