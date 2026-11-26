(* ::Package:: *)

(*Packages, numerical settings and electroweak parameters shared by the process setups. The
  caller may predefine precision (working precision of the matrix elements and dipoles) and
  sqrtS (centre-of-mass energy in GeV).*)

Needs["FeynCalc`"];
Needs["WwpmcHelpers`"];
Needs["PhaseSpace`"];
Needs["EvalFeynCalcME2`"];
Needs["EvalFormCalcME2`"];
Needs["DipoleIngredients`"];
ParallelNeeds/@{"FeynCalc`","WwpmcHelpers`","PhaseSpace`","EvalFeynCalcME2`","EvalFormCalcME2`",
	"DipoleIngredients`"};

If[!ValueQ[precision], precision = 50];
If[!ValueQ[sqrtS], sqrtS = 100000];
(*G_mu scheme: cos(theta_W) = M_W/M_Z, alpha = sqrt(2)/Pi G_mu M_W^2 sin^2(theta_W)*)
smParameters[inputs_] :=
Module[{cw,sw,alpha},
	cw = inputs["m_W"]/inputs["m_Z"];
	sw = Sqrt[1-(cw)^2];
	alpha = Sqrt[2]/Pi*inputs["Gmu"]*inputs["m_W"]^2*sw^2;
	Normal[Join[<|"e"->Sqrt[4 Pi alpha],"cos_W"->cw,"sin_W"->sw,"alpha"->alpha|>,inputs]]/.
		(key_String->value_):>(SMP[key]->value)
	];

formCalcParameters[inputs_] :=
Module[{params},
	params = Association[Select[smParameters[inputs]/.{
		SMP["alpha"]->fcAlfa,SMP["e"]->fcEL,SMP["cos_W"]->fcCW,SMP["sin_W"]->fcSW,
		SMP["m_W"]->fcMW,SMP["m_Z"]->fcMZ,SMP["m_H"]->fcMH,SMP["m_e"]->fcME},
		Head[First[#]]=!=SMP&]];
	Join[params,Association[#[[2]]->params[#[[1]]]^2&/@{
		{fcAlfa,fcAlfa2},{fcCW,fcCW2},{fcSW,fcSW2},{fcMW,fcMW2},{fcMZ,fcMZ2},{fcME,fcME2},{fcMH,fcMH2}}]]
	];

(*angular cut on the W bosons, 10 deg < theta(W,beam) < 170 deg (paper Sects. 5.2, 5.3)*)
thetaMin = degToRad[10.];
thetaMax = degToRad[170.];

bornME2Dir = FileNameJoin[{thisFileDir[],"..","packages","EvalFeynCalcME2","FeynCalcME2s"}];

(*Goldstone-boson matrix element from the W-boson one with eps -> p/M_W (Ward identity)*)
goldstoneME2[{function_,args_},{eps_,epsConj_},p_] :=
	{function,args/.{eps->p/SMP["m_W"],epsConj->p/SMP["m_W"]}}
