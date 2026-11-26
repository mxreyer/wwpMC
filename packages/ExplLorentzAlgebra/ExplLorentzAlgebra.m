(* ::Package:: *)

BeginPackage["ExplLorentzAlgebra`"]

minkowskiMetric::usage = "minkowskiMetric is the explicit Minkowski metric diag(1,-1,-1,-1).";
lorentzProduct::usage = "lorentzProduct[p1,p2] is the Minkowski product of two explicit 4-vectors.";
epsContract::usage =
	"epsContract[p1,p2,p3,p4] contracts the Levi-Civita tensor with four explicit 4-vectors.";
raiseIndex::usage = "raiseIndex[p] raises the Lorentz index of an explicit 4-vector p.";

Begin["`Private`"]

minkowskiMetric = {{1,0,0,0},{0,-1,0,0},{0,0,-1,0},{0,0,0,-1}};

fourVectorQ[p_] := Head[p]===List && Length[p]==4 && And@@(NumericQ/@p)

raiseIndex[p_] := minkowskiMetric . p /; fourVectorQ[p]

lorentzProduct[p1_,p2_] := p1[[1]]*p2[[1]]-p1[[2;;4]] . p2[[2;;4]] /;
	fourVectorQ[p1] && fourVectorQ[p2]

epsFunction = Function[
	{p11,p12,p13,p14,p21,p22,p23,p24,p31,p32,p33,p34,p41,p42,p43,p44},
	Evaluate[FullSimplify[TensorContract[
		LeviCivitaTensor[4]\[TensorProduct]
		(minkowskiMetric . {p11,p12,p13,p14})\[TensorProduct]
		(minkowskiMetric . {p21,p22,p23,p24})\[TensorProduct]
		(minkowskiMetric . {p31,p32,p33,p34})\[TensorProduct]
		(minkowskiMetric . {p41,p42,p43,p44}),
		{{1,5},{2,6},{3,7},{4,8}}]]]];

epsContract[p1_,p2_,p3_,p4_] := epsFunction@@Join[p1,p2,p3,p4] /;
	fourVectorQ[p1] && fourVectorQ[p2] && fourVectorQ[p3] && fourVectorQ[p4]

End[]

EndPackage[]
