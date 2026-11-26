(* ::Package:: *)

(*Squared tree amplitudes of 2->2 processes in unitary gauge with FeynArts and FeynCalc.
  Polarization sums are inserted for selected vector bosons; the polarization vectors of the
  others stay open as eps<i>, eps<i>ast (e.g. eps3 for particle 3).*)

$LoadFeynArts = True;
Needs["FeynCalc`"];
Needs["EvalFeynCalcME2`"];
$FAVerbose = 0;

(*W, Z, A are the gauge-parameter labels of the FeynArts SM*)
squaredAmplitude[{f1_,f2_,f3_,f4_}] :=
Module[{diagrams,amp,ampL,ampR},
	diagrams = InsertFields[CreateTopologies[0,2->2],{f1,f2}->{f3,f4},InsertionLevel->{Classes},
		Model->{"SM","UnitarySM"},GenericModel->{"Lorentz","UnitaryLorentz"}];
	amp = FCFAConvert[
		CreateFeynAmp[diagrams,GaugeRules->{FAGaugeXi[Z]->Infinity,FAGaugeXi[A]->Infinity,FAGaugeXi[W]->Infinity}],
		IncomingMomenta->{p1,p2},OutgoingMomenta->{p3,p4},
		LorentzIndexNames->Join[Symbol["lorp"<>ToString[#]]&/@
			Flatten[Position[{f1,f2,f3,f4},V[_]|-V[_],1]],{lori1,lori2}],
		ChangeDimension->4,List->False,SMP->True];
	amp = PropagatorDenominatorExplicit[amp];
	ampL = amp/.LorentzIndex[l_]:>LorentzIndex[Symbol[ToString[l]<>"l"]];
	ampR = amp/.LorentzIndex[l_]:>LorentzIndex[Symbol[ToString[l]<>"r"]];
	ampL*ComplexConjugate[ampR,FCRenameDummyIndices->False]
	];

massivePolarizationSum[l1_,l2_,p_,m_] := -MTD[l1,l2]+FV[p,l1]FV[p,l2]/m^2
photonPolarizationSum[l1_,l2_,p_,n_] :=
	-MTD[l1,l2]+1/Pair[Momentum[p],Momentum[n]]*(FV[n,l1]FV[p,l2]+FV[p,l1]FV[n,l2])

(*polarizationSums: {{{particle indices},polarizationSum},...}*)
partiallySpinSummedME2[ampSquared_,polarizationSums_] :=
Module[{res=ampSquared,moms},
	Do[
		moms = Symbol["p"<>ToString[#]]&/@sum[[1]];
		res = Simplify[res]//.MapThread[
			Pair[LorentzIndex[#1],Momentum[Polarization[#3,Complex[0,_]]]]*
			Pair[LorentzIndex[#2],Momentum[Polarization[#3,Complex[0,_]]]] -> sum[[2]][#1,#2,#3]&,
			{Symbol["lor"<>ToString[#]<>"l"]&/@moms,Symbol["lor"<>ToString[#]<>"r"]&/@moms,moms}],
		{sum,polarizationSums}];
	res = DiracSimplify[FermionSpinSum[res,ExtraFactor->1]]/.DiracTrace->Tr;
	res = res/.{
		Momentum[Polarization[p_,Complex[0,1]]] :> Momentum[Symbol["eps"<>StringDrop[ToString[p],1]]],
		Momentum[Polarization[p_,Complex[0,-1]]] :> Momentum[Symbol["eps"<>StringDrop[ToString[p],1]<>"ast"]]};
	Contract[Expand[res]]
	];

(*momentum conservation p4 = p1+p2-p3 and on-shell conditions, then simplification*)
squaredMomentumRules = {m1sq->Pair[Momentum[p1],Momentum[p1]],m2sq->Pair[Momentum[p2],Momentum[p2]],
	m3sq->Pair[Momentum[p3],Momentum[p3]],m4sq->Pair[Momentum[p4],Momentum[p4]]};
productRules = {
	Pair[Momentum[p3],Momentum[p4]] -> 1/2(m1sq+m2sq-m3sq-m4sq+2 Pair[Momentum[p1],Momentum[p2]]),
	Pair[Momentum[p2],Momentum[p4]] -> 1/2(-m1sq-m3sq+m2sq+m4sq+2 Pair[Momentum[p1],Momentum[p3]]),
	Pair[Momentum[p2],Momentum[p3]] -> 1/2(-m1sq-m4sq+m2sq+m3sq+2 Pair[Momentum[p1],Momentum[p4]])}/.
	squaredMomentumRules;
p4Rules = {Pair[Momentum[p4],Momentum[Except[p4,q_]]] ->
	Pair[Momentum[p1],Momentum[q]]+Pair[Momentum[p2],Momentum[q]]-Pair[Momentum[p3],Momentum[q]]}/.
	squaredMomentumRules;
epsRules = Eps[x1_,x2_,x3_,Momentum[p4]] -> EpsEvaluate[Eps[x1,x2,x3,Momentum[p1]+Momentum[p2]-Momentum[p3]]];

simplifyME2[e_,{m1_,m2_,m3_,m4_}] := expandME2[Simplify[expandME2[e]/.productRules/.p4Rules/.epsRules/.{
	Pair[Momentum[p1],Momentum[p1]]->m1^2,Pair[Momentum[p2],Momentum[p2]]->m2^2,
	Pair[Momentum[p3],Momentum[p3]]->m3^2,Pair[Momentum[p4],Momentum[p4]]->m4^2}]]

writeBornME2[ampSquared_,polarizationSums_,masses_,file_] := (
	Quiet[CreateDirectory[DirectoryName[file]]];
	Put[simplifyME2[partiallySpinSummedME2[ampSquared,polarizationSums],masses],file]);
