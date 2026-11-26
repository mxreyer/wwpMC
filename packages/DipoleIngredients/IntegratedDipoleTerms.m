(* ::Package:: *)

(*Integrated dipole terms on the Born phase space (App. A of the paper): the endpoint part in
  dimensional regularization (getIntDipoleTerm) and the x convolution of the plus distribution
  of FI and IF dipoles (getPlusDistTerm). The analytic expressions in IntegratedDipoles/ use the
  emitter j, the spectator k, s_jk = 2 p_j p_k and the CSDT normalization.
  An integrated dipole is an association with the keys
    "bornME2", "spinAverage"  as for the differential dipoles (DipoleTerms.m)
    "jk"                      emitter and spectator
    "charges"                 their relative charges
    "id"                      key of integratedDipoles and plusDistKernels
    "regulatorMass"           (optional) mass of a light emitter.*)

BeginPackage["DipoleIngredients`",{"FeynCalc`","EvalFeynCalcME2`","ExplLorentzAlgebra`","PhaseSpace`"}]

getIntDipoleTerm::usage =
	"getIntDipoleTerm[psPoint,masses,intDipole,smParams,mu] gives the coefficients \"pole2\", "<>
	"\"pole1\" and \"finite\" of 1/eps^2, 1/eps and eps^0 of an integrated dipole term at the "<>
	"scale mu.";
getIntDipoleSum::usage =
	"getIntDipoleSum[psPoint,masses,intDipoles,smParams,mu] sums getIntDipoleTerm.";
getPlusDistTerm::usage =
	"getPlusDistTerm[x,\"x\"|\"1\",psPoint,masses,intDipole,smParams] gives the x-dependent "<>
	"part (divided by x) or the x=1 subtraction term of the plus-distribution integrand.";
getPlusDistSum::usage =
	"getPlusDistSum[x,\"x\"|\"1\",psPoint,masses,intDipoles,smParams] sums getPlusDistTerm.";

Begin["`Private`"]

integratedDipoleFile[name_] :=
	Get[FileNameJoin[{DirectoryName[$InputFileName],"IntegratedDipoles",name<>".m"}]]

integratedDipoles = AssociationMap[integratedDipoleFile,
	{"fermionFF","wBosonFF","goldstoneFF","fermionFI","wBosonFI","goldstoneFI","fermionIF"}];

plusDistKernels = AssociationMap[integratedDipoleFile[#<>"-plusDist"]&,
	{"fermionFI","wBosonFI","goldstoneFI","fermionIF"}];

integratedDipoleVariables[psPoint_,masses_,intDipole_,type_] :=
Module[{j,k,vars},
	{j,k} = intDipole["jk"];
	vars = <|
		mk -> masses[[k]],
		mj -> Lookup[intDipole,"regulatorMass",masses[[j]]],
		mk2 -> mk^2,
		mj2 -> mj^2,
		sjk -> 2*lorentzProduct[psPoint[[j]],psPoint[[k]]],
		qjk2 -> If[type==="FF",sjk+mj^2+mk^2,-sjk+mj^2+mk^2],
		qjk -> Sqrt[qjk2],
		vjk -> Sqrt[kallenLambda[qjk2,mj2,mk2]]/sjk,
		rhoj2 -> ((1-vjk)*sjk+2*mj^2)/((1+vjk)*sjk+2*mj^2),
		rhok2 -> ((1-vjk)*sjk+2*mk^2)/((1+vjk)*sjk+2*mk^2),
		rho2 -> rhoj2*rhok2,
		rhoj -> Sqrt[rhoj2],
		rhok -> Sqrt[rhok2],
		rho -> Sqrt[rho2]|>;
	vars//.vars
	];

prefactor[intDipole_,type_,smParams_] :=
	With[{charges=intDipole["charges"]},
		charges[[1]]*charges[[2]]/charges[[1]]^2*(-SMP["e"]^2/8/Pi^2/.smParams)*
		intDipole["spinAverage"]*If[type==="FF",+1,-1]]

bornME2[psPoint_,intDipole_,smParams_] :=
	Re[evalME2[intDipole["bornME2"],Join[momentumRules[psPoint],gaugeVectorRules[psPoint]],{},smParams]]

Options[getIntDipoleTerm] = {"cut"->(True&)};
getIntDipoleTerm[psPoint_,masses_,intDipole_,smParams_,mu_,OptionsPattern[]] :=
Module[{type,vars,expr,factor,born,pole2,pole1,finite,logScale},
	type = dipoleType@@intDipole["jk"];
	vars = Append[integratedDipoleVariables[psPoint,masses,intDipole,type],\[Mu]Scale->mu];
	If[!OptionValue["cut"][psPoint], Return[<|"pole2"->0,"pole1"->0,"finite"->0|>]];
	expr = integratedDipoles[intDipole["id"]]/.If[type==="FF",{},{sja->sjk,qja2->qjk2}];
	factor = prefactor[intDipole,type,smParams];
	born = bornME2[psPoint,intDipole,smParams];
	{pole2,pole1,finite} = (factor*(SeriesCoefficient[expr,{\[Epsilon],0,#}]//.vars)*born)&/@{-2,-1,0};
	logScale = Log[mu^2/Abs[sjk]]/.vars;
	<|"pole2"->pole2,
	  "pole1"->pole1+pole2*logScale,
	  "finite"->finite+(pole1*logScale+pole2*(1/2)*logScale^2)|>
	];

Options[getIntDipoleSum] = Options[getIntDipoleTerm];
getIntDipoleSum[psPoint_,masses_,intDipoles_,smParams_,mu_,opts:OptionsPattern[]] :=
	Plus@@(getIntDipoleTerm[psPoint,masses,#,smParams,mu,opts]&/@intDipoles)

getPlusDistTerm[xValue_,part_,psPoint_,masses_,intDipole_,smParams_] :=
Module[{type,term},
	type = dipoleType@@intDipole["jk"];
	term = prefactor[intDipole,type,smParams]*
		(plusDistKernels[intDipole["id"]]/.{sja->sjk,qja2->qjk2}/.x->xValue/.
			integratedDipoleVariables[psPoint,masses,intDipole,type])*
		bornME2[psPoint,intDipole,smParams];
	Switch[part,"1",term,"x",term/xValue]
	];

getPlusDistSum[x_,part_,psPoint_,masses_,intDipoles_,smParams_] :=
	Plus@@(getPlusDistTerm[x,part,psPoint,masses,#,smParams]&/@intDipoles)

End[]

EndPackage[]
