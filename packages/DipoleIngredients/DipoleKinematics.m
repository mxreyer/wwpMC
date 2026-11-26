(* ::Package:: *)

(*Dipole variables, momentum mappings and Sudakov decomposition of FF, FI and IF dipoles
  (i: emitter, j: emitted photon, k: spectator; for IF dipoles i is the initial-state emitter).
  Each variable is given by a rule in terms of the momenta and of the variables before it.*)

BeginPackage["DipoleIngredients`",{"FeynCalc`","ExplLorentzAlgebra`","PhaseSpace`"}]

Begin["`Private`"]

basicDipoleVariables = {dipolePi,dipolePj,dipolePk,dipoleMi,dipoleMj,dipoleMk,dipoleMij};

pijSquared = Pair[Momentum[dipolePi]+Momentum[dipolePj],Momentum[dipolePi]+Momentum[dipolePj]];

gmunuRule = dipoleGmunu[LorentzIndex[\[Mu]_],LorentzIndex[\[Nu]_]] -> minkowskiMetric;
piPjRule = dipolePiPj -> Pair[Momentum[dipolePi],Momentum[dipolePj]];
piPkRule = dipolePiPk -> Pair[Momentum[dipolePi],Momentum[dipolePk]];
pjPkRule = dipolePjPk -> Pair[Momentum[dipolePj],Momentum[dipolePk]];
q2Rule = dipoleQ2 -> Pair[Momentum[dipoleQ],Momentum[dipoleQ]];
qbar2Rule = dipoleQbar2 -> (dipoleQ2-dipoleMi^2-dipoleMj^2-dipoleMk^2);
lambdaIKRule = dipoleLambdaIK -> kallenLambda[dipoleQ2,dipoleMi^2,dipoleMk^2];
lambdaIJKRule = dipoleLambdaIJK -> kallenLambda[dipoleQ2,dipoleMij^2,dipoleMk^2];
ziRule = dipoleZi -> dipolePiPk/(dipolePiPk+dipolePjPk);
zjRule = dipoleZj -> 1-dipoleZi;

(*Sudakov decomposition p_i = z p~ + k_perp + ... with light-like gauge vector n*)
pbNSudRule = dipolePbNSud ->
	Pair[Momentum[dipolePi],Momentum[dipoleNSud]]+Pair[Momentum[dipolePj],Momentum[dipoleNSud]];
pbSudRule = FV[dipolePbSud,l_] ->
	FV[dipolePi,l]+FV[dipolePj,l]-
	((dipoleMi^2-dipoleMij^2+dipoleMj^2)/2+dipolePiPj)*FV[dipoleNSud,l]/dipolePbNSud;
kT2SudRule = dipoleKT2Sud ->
	dipoleMi^2(dipoleZSud-1)^2+dipoleMj^2*dipoleZSud^2+2*dipoleZSud*(dipoleZSud-1)*dipolePiPj;
kTSudRule = FV[dipoleKTSud,l_] ->
	FV[dipolePi,l]-dipoleZSud FV[dipolePbSud,l]+
	(dipoleKT2Sud-dipoleMi^2+dipoleMij^2 dipoleZSud^2)/2/dipoleZSud/dipolePbNSud*FV[dipoleNSud,l];
(*longitudinal polarization vector of p~_i and the corresponding projector g~_L*)
epsLRule = FV[dipoleEpsL,l_] ->
	FV[dipolePtij,l]/dipoleMij-dipoleMij dipoleNSud/Pair[Momentum[dipolePtij],Momentum[dipoleNSud]];
gLRule = dipoleGL[LorentzIndex[\[Mu]_],LorentzIndex[\[Nu]_]] ->
	FV[dipolePtij,\[Mu]]FV[dipolePtij,\[Nu]]/dipoleMij^2-FV[dipoleEpsL,\[Mu]]FV[dipoleEpsL,\[Nu]];

dipoleVariableRules["FF"] = <|
	dipoleGmunu -> gmunuRule,
	dipolePiPj -> piPjRule,
	dipolePiPk -> piPkRule,
	dipolePjPk -> pjPkRule,
	dipoleYijk -> (dipoleYijk -> dipolePiPj/(dipolePiPk+dipolePiPj+dipolePjPk)),
	dipoleZi -> ziRule,
	dipoleZj -> zjRule,
	dipoleQ -> (FV[dipoleQ,l_] -> FV[dipolePi,l]+FV[dipolePj,l]+FV[dipolePk,l]),
	dipoleQ2 -> q2Rule,
	dipoleQbar2 -> qbar2Rule,
	dipoleLambdaIK -> lambdaIKRule,
	dipoleLambdaIJK -> lambdaIJKRule,
	dipoleRik -> (dipoleRik -> Sqrt[(2 dipoleMk^2+dipoleQbar2 (1-dipoleYijk))^2-4 dipoleQ2 dipoleMk^2]/
		Sqrt[dipoleLambdaIK]),
	dipolePtk -> (FV[dipolePtk,\[Mu]_] ->
		Sqrt[kallenLambda[dipoleQ2,dipoleMij^2,dipoleMk^2]]/
		Sqrt[kallenLambda[pijSquared,dipoleQ2,dipoleMk^2]]*
		(FV[dipolePk,\[Mu]]-FV[dipoleQ,\[Mu]] Pair[Momentum[dipoleQ],Momentum[dipolePk]]/dipoleQ2)+
		(dipoleQ2+dipoleMk^2-dipoleMij^2)/2/dipoleQ2 FV[dipoleQ,\[Mu]]),
	dipolePtij -> (FV[dipolePtij,l_] -> FV[dipoleQ,l]-FV[dipolePtk,l]),
	dipoleNSud -> (FV[dipoleNSud,l_] ->
		FV[dipolePtk,l]*(Sqrt[dipoleLambdaIJK]+dipoleQ2+dipoleMij^2-dipoleMk^2)/
			Sqrt[dipoleLambdaIJK]/Sqrt[dipoleQ2]+
		FV[dipolePtij,l]*(Sqrt[dipoleLambdaIJK]-dipoleQ2+dipoleMij^2-dipoleMk^2)/
			Sqrt[dipoleLambdaIJK]/Sqrt[dipoleQ2]),
	dipolePbNSud -> pbNSudRule,
	dipoleZSud -> (dipoleZSud -> Pair[Momentum[dipolePi],Momentum[dipoleNSud]]/dipolePbNSud),
	dipolePbSud -> pbSudRule,
	dipoleKT2Sud -> kT2SudRule,
	dipoleKTSud -> kTSudRule,
	dipoleEpsL -> epsLRule,
	dipoleGL -> gLRule|>;

dipoleVariableRules["FI"] = <|
	dipoleGmunu -> gmunuRule,
	dipolePiPj -> piPjRule,
	dipolePiPk -> piPkRule,
	dipolePjPk -> pjPkRule,
	dipoleXijk -> (dipoleXijk ->
		(dipolePiPk+dipolePjPk-dipolePiPj+1/2(dipoleMij^2-dipoleMi^2-dipoleMj^2))/
		(dipolePiPk+dipolePjPk)),
	dipoleZi -> ziRule,
	dipoleZj -> zjRule,
	dipoleQ -> (FV[dipoleQ,l_] -> FV[dipolePi,l]+FV[dipolePj,l]-FV[dipolePk,l]),
	dipoleQ2 -> q2Rule,
	dipoleLambdaIK -> lambdaIKRule,
	dipolePtij -> (FV[dipolePtij,l_] ->
		Sqrt[dipoleLambdaIK]/Sqrt[kallenLambda[pijSquared,dipoleQ2,dipoleMk^2]]*
		(FV[dipolePk,l]-Pair[Momentum[dipoleQ],Momentum[dipolePk]]/dipoleQ2*FV[dipoleQ,l])+
		(dipoleQ2-dipoleMk^2+dipoleMi^2)/2/dipoleQ2*FV[dipoleQ,l]),
	dipolePtk -> (FV[dipolePtk,l_] -> FV[dipolePtij,l]-FV[dipoleQ,l]),
	dipoleNSud -> (FV[dipoleNSud,l_] -> FV[dipolePtk,l]*2*Sqrt[-dipoleQ2]/(dipoleQ2-dipoleMi^2)),
	dipolePbNSud -> pbNSudRule,
	dipoleZSud -> (dipoleZSud -> 2*dipolePiPk/(pijSquared-dipoleQ2)),
	dipolePbSud -> pbSudRule,
	dipoleKT2Sud -> kT2SudRule,
	dipoleKTSud -> kTSudRule,
	dipoleEpsL -> epsLRule,
	dipoleGL -> gLRule|>;

dipoleVariableRules["IF"] = <|
	dipolePiPj -> piPjRule,
	dipolePiPk -> piPkRule,
	dipolePjPk -> pjPkRule,
	dipoleXijk -> (dipoleXijk -> (dipolePiPj+dipolePiPk-dipolePjPk)/(dipolePiPj+dipolePiPk)),
	dipoleZi -> (dipoleZi -> dipolePiPj/(dipolePiPj+dipolePiPk)),
	dipoleZj -> zjRule,
	dipoleQ -> (FV[dipoleQ,l_] -> FV[dipolePj,l]+FV[dipolePk,l]-FV[dipolePi,l]),
	dipoleQ2 -> q2Rule,
	dipoleQbar2 -> qbar2Rule,
	dipoleLambdaIK -> lambdaIKRule,
	dipoleLambdaIJK -> lambdaIJKRule,
	dipolePtij -> (FV[dipolePtij,l_] ->
		Sqrt[dipoleLambdaIJK]/Sqrt[kallenLambda[
			Pair[Momentum[dipolePk]+Momentum[dipolePj],Momentum[dipolePk]+Momentum[dipolePj]],
			dipoleQ2,dipoleMi^2]]*
		(FV[dipolePi,l]-Pair[Momentum[dipoleQ],Momentum[dipolePi]]/dipoleQ2*FV[dipoleQ,l])-
		(dipoleQ2+dipoleMij^2-dipoleMk^2)/2/dipoleQ2*FV[dipoleQ,l]),
	dipolePtk -> (FV[dipolePtk,l_] -> FV[dipoleQ,l]+FV[dipolePtij,l])|>;

explicitLorentzRules = {
	Pair[Momentum[x_],Momentum[y_]] :> lorentzProduct[x,y],
	t_[Momentum[x_],Momentum[y_]] :> raiseIndex[x] . t . raiseIndex[y] /; t=!=Pair,
	t_[LorentzIndex[_],Momentum[x_]] :> t . raiseIndex[x] /; t=!=Pair,
	t_[LorentzIndex[_],LorentzIndex[_]] :> t /; t=!=Pair,
	MT[_,_] :> dipoleGmunu,
	FV[x_,l1_]FV[y_,l2_] :> TensorProduct[x,y] /; Order[l1,l2]==1,
	FV[x_,l1_]FV[y_,l2_] :> TensorProduct[y,x] /; Order[l1,l2]==-1,
	FV[x_,_] :> x};

dipoleVariableFunction[formula_,type_] :=
Module[{variables=Join[Keys[dipoleVariableRules[type]],basicDipoleVariables]},
	Function[{values},
		Evaluate[Expand[ExpandScalarProduct[formula,FeynCalcInternal->True]]/.
			explicitLorentzRules/.explicitLorentzRules/.
			z_?(MemberQ[variables,#]&) -> values[z]]]
	];

dipoleVariableFunctions = AssociationMap[
	Function[type,dipoleVariableFunction[Values[#],type]&/@dipoleVariableRules[type]],
	{"FF","FI","IF"}];

explicitDipoleVariables[psPoint_,type_,{i_,j_,k_},{mi_,mj_,mk_,mij_}] :=
Module[{values},
	values = <|dipolePi->psPoint[[i]],dipolePj->psPoint[[j]],dipolePk->psPoint[[k]],
		dipoleMi->mi,dipoleMj->mj,dipoleMk->mk,dipoleMij->mij|>;
	KeyValueMap[(values[#1]=#2[values])&,dipoleVariableFunctions[type]];
	values
	];

(*the function is made once per expression and type*)
insertDipoleVariables[e_,type_,values_] := cachedDipoleVariableFunction[e,type][values]
cachedDipoleVariableFunction[e_,type_] := cachedDipoleVariableFunction[e,type] =
	dipoleVariableFunction[e,type]

underlyingBornMomenta[psPoint_,{i_,j_,k_},values_] :=
	Delete[ReplacePart[psPoint,{i->values[dipolePtij],k->values[dipolePtk]}],j]

End[]

EndPackage[]
