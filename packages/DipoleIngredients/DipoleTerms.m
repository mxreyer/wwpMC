(* ::Package:: *)

(*Differential dipole terms |M_sub,ij|^2 and the real-subtracted integrand |M_1|^2-|M_sub|^2.
  A dipole is an association with the keys
    "bornME2"             Born matrix element made by mkME2Function
    "spinAverage"         spin average of the initial state
    "polarizationVectors" {eps,epsConj} of the emitting W boson (tensorial dipoles) or None
    "ijk"                 emitter, photon, spectator
    "mij"                 mass of the emitter before the emission
    "splittingFunction"   dipole splitting function (see SplittingFunctions.m).*)

BeginPackage["DipoleIngredients`",{"FeynCalc`","EvalFeynCalcME2`","PhaseSpace`","WwpmcHelpers`"}]

getDipoleTerm::usage =
	"getDipoleTerm[psPoint,masses,dipole,smParams] gives the dipole term on the real-emission "<>
	"phase-space point and the dipole variables \"alpha\" (y_ij, 1-x_ia or z_ai), \"softVar\" "<>
	"(z_j, z_j or 1-x_ai) and \"theta\" (angle between emitter and photon).";
getDipoleSum::usage =
	"getDipoleSum[psPoint,masses,dipoles,smParams] gives the results of getDipoleTerm for all "<>
	"dipoles and their sum \"dipoleSum\".";
getRS::usage =
	"getRS[psPoint,masses,smParams,dipoles,realME2] gives the results of getDipoleSum, the "<>
	"real matrix element \"real\", \"rs\" = real-dipoleSum and \"ros\" = real/dipoleSum.";
resetRSLog::usage = "resetRSLog[] clears the log of getRS calls with \"log\"->True.";
getRSLog::usage = "getRSLog[] gives the log of getRS calls with \"log\"->True.";
transposeAssociations::usage =
	"transposeAssociations[{a1,a2,...}] turns a list of associations with equal keys into an "<>
	"association of lists (transposing nested lists).";

Begin["`Private`"]

dipoleType[i_,k_] := Which[i>2&&k<=2,"FI", i>2&&k>2,"FF", i<=2&&k>2,"IF"]

Options[getDipoleTerm] = {"cut"->(True&)};
getDipoleTerm[psPoint_,masses_,dipole_,smParams_,OptionsPattern[]] :=
(*mu, nu are not localized so that insertDipoleVariables reuses the function of the dipole tensor*)
Module[{i,j,k,type,values,result,bornMomenta,momRules,splitting,bornME2,kinematicFactor,
	prefactor},
	{i,j,k} = dipole["ijk"];
	type = dipoleType[i,k];
	values = explicitDipoleVariables[psPoint,type,{i,j,k},Append[masses[[{i,j,k}]],dipole["mij"]]];
	result = <|
		"alpha" -> Switch[type,"FF",values[dipoleYijk],"FI",1-values[dipoleXijk],"IF",values[dipoleZi]],
		"softVar" -> Switch[type,"FF"|"FI",values[dipoleZj],"IF",1-values[dipoleXijk]],
		"theta" -> angleBetween[i,j,psPoint]|>;
	bornMomenta = underlyingBornMomenta[psPoint,{i,j,k},values];
	If[!OptionValue["cut"][bornMomenta],
		Return[Join[result,<|"bornME2"->0,"prefactor"->0,"splitting"->0,"dipoleTerm"->0|>]]];
	momRules = Join[momentumRules[bornMomenta],gaugeVectorRules[bornMomenta]];
	If[dipole["polarizationVectors"]===None,
		splitting = insertDipoleVariables[dipole["splittingFunction"],type,values];
		bornME2 = evalME2[dipole["bornME2"],momRules,{},smParams],
		(*T^mu T^nu* contracted with the dipole tensor*)
		splitting = 1;
		bornME2 = Total[
			me2Tensor[dipole["polarizationVectors"],dipole["bornME2"],momRules,smParams]*
			(insertDipoleVariables[dipole["splittingFunction"][mu,nu],type,values]/.smParams),
			2]];
	bornME2 = Re[bornME2];
	kinematicFactor = Switch[type,
		"FF", 1/(insertDipoleVariables[
			Pair[Momentum[dipolePi+dipolePj],Momentum[dipolePi+dipolePj]]-dipoleMij^2,type,values]),
		"FI", 1/(insertDipoleVariables[
			Pair[Momentum[dipolePi+dipolePj],Momentum[dipolePi+dipolePj]]-dipoleMij^2,type,values])/
			values[dipoleXijk],
		"IF", -1/(insertDipoleVariables[
			Pair[Momentum[dipolePi-dipolePj],Momentum[dipolePi-dipolePj]]-dipoleMij^2,type,values])/
			values[dipoleXijk]];
	prefactor = splitting*kinematicFactor*(2*SMP["e"]^2/.smParams)*dipole["spinAverage"];
	Join[result,<|"bornME2"->bornME2,"prefactor"->prefactor,"splitting"->splitting,
		"dipoleTerm"->bornME2*prefactor|>]
	];

transposeIfNested[e_?(ListQ[#]&&Depth[#]>2&)] := Transpose[e]
transposeIfNested[e_] := e

transposeAssociations[list_] := AssociationMap[transposeIfNested[Lookup[list,#]]&,Keys[First[list]]]

Options[getDipoleSum] = Options[getDipoleTerm];
getDipoleSum[psPoint_,masses_,dipoles_,smParams_,opts:OptionsPattern[]] :=
Module[{terms},
	terms = transposeAssociations[getDipoleTerm[psPoint,masses,#,smParams,opts]&/@dipoles];
	Append[terms,"dipoleSum"->Plus@@terms["dipoleTerm"]]
	];

rsLog = {};
resetRSLog[] := (rsLog = {});
getRSLog[] := rsLog;

Options[getRS] = {"cutBorn"->(True&),"cutReal"->(True&),"log"->False};
getRS[psPoint_?numericMatrixQ,masses_,smParams_,dipoles_,realME2_,OptionsPattern[]] :=
Module[{sum,real,res},
	sum = getDipoleSum[psPoint,masses,dipoles,smParams,"cut"->OptionValue["cutBorn"]];
	real = If[OptionValue["cutReal"][psPoint],realME2[psPoint],0];
	res = Join[sum,<|"real"->real,"rs"->real-sum["dipoleSum"],
		"ros"->If[Abs[sum["dipoleSum"]]>10^-100,real/sum["dipoleSum"],ComplexInfinity]|>];
	If[OptionValue["log"],AppendTo[rsLog,res]];
	res
	];

End[]

EndPackage[]
