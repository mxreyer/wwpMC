(* ::Package:: *)

(*Mathematica functions for the helicity amplitudes of a 2->3 process in Feynman gauge with
  FeynArts and FormCalc. The amplitude for the helicities h is a function of the momenta
  p_i e_i (|p_i| times unit vector) and is written to helicityAmplitudes/<name>.m as the
  association h -> function. Expects name, process, masses and helicities.*)

Needs["FeynArts`"];
Needs["FormCalc`"];
$FAVerbose = False;
AppendTo[$Path,If[StringQ[Environment["WWPMC_FORMCALC_TOOLS"]],Environment["WWPMC_FORMCALC_TOOLS"],
	FileNameJoin[{$HomeDirectory,"local","FormCalc","tools"}]]];
Needs["VecSet`"];

nParticles = 2+Length[process[[2]]];
SetOptions[InsertFields,Model->"SM"];
born = CalcFeynAmp[CreateFeynAmp[
	InsertFields[CreateTopologies[0,2->nParticles-2],process,InsertionLevel->{Classes}],
	GaugeRules->(_GaugeXi->1)],Invariants->False];
bornAbbreviated = Abbreviate[born,6,Preprocess->OnSize[100,Simplify,500,DenCollect]];
OptimizeAbbr[Abbr[]];
OptimizeAbbr[Subexpr[]];
bornAbbreviated = bornAbbreviated/.Amp[_][x_]->x;
denRule = Den[x_,y_]->1/(x-y);

direction[i_] := Symbol["e"<>ToString[i]<>ToString[#]]&/@Range[3];
momentumArgs = Flatten[{Symbol["p"<>ToString[#]],direction[#]}&/@Range[nParticles]];
Do[VecSet[i,masses[[i]],Symbol["p"<>ToString[i]],direction[i]],{i,nParticles}];

(*phases exp(+-i phi_i) of the momentum directions, set to 1 along the z axis*)
expPlus = Symbol["expplusIphi"<>ToString[#]]&/@Range[nParticles];
expMinus = Symbol["expminIphi"<>ToString[#]]&/@Range[nParticles];
expPlusExplicit = (direction[#][[1]]+I direction[#][[2]])/Sqrt[direction[#][[1]]^2+direction[#][[2]]^2]&/@
	Range[nParticles];
expMinusExplicit = Assuming[Element[Alternatives@@momentumArgs,Reals],Simplify[Conjugate[expPlusExplicit]]];
toPhases[e_] := e//.Thread[expPlusExplicit->expPlus]//.Thread[expMinusExplicit->expMinus]
setPhases = Hold[#1=#2]&@@{expPlus,
	MapThread[If[#1^2+#2^2==0,1,#3]&,{direction[#][[1]]&/@Range[nParticles],
		direction[#][[2]]&/@Range[nParticles],expPlusExplicit}]};
setConjugatePhases = Hold[#1=#2]&@@{expMinus,Conjugate[expPlus]};

amplitudeFunction[h_] :=
Module[{body,block},
	body = Hold[CompoundExpression[#1,#2,#3,Hold[amp//.subexpr//.abbr]]]&@@{
		Hold[abbr=#]&[toPhases[ToComponents[Abbr[]/.denRule,h]]],
		Hold[subexpr=#]&[toPhases[ToComponents[Subexpr[]/.denRule,h]]],
		Hold[amp=#]&[toPhases[ToComponents[bornAbbreviated/.denRule,h]]]};
	block = Hold[Block[#1,#2;#3;#4]]&@@{
		Join[expPlus,expMinus,{abbr,subexpr,amp}],setPhases,setConjugatePhases,body};
	ReleaseHold[ReleaseHold[ReleaseHold[Function[Evaluate[momentumArgs],#]&[block]]]]
	];

Quiet[CreateDirectory[FileNameJoin[{DirectoryName[$InputFileName],"helicityAmplitudes"}]]];
Put[AssociationMap[amplitudeFunction,helicities]/.{
		Alfa->fcAlfa,Alfa2->fcAlfa2,EL->fcEL,CW->fcCW,SW->fcSW,CW2->fcCW2,SW2->fcSW2,MZ->fcMZ,
		MZ2->fcMZ2,ME->fcME,ME2->fcME2,MW->fcMW,MW2->fcMW2,MH->fcMH,MH2->fcMH2},
	FileNameJoin[{DirectoryName[$InputFileName],"helicityAmplitudes",name<>".m"}]];
