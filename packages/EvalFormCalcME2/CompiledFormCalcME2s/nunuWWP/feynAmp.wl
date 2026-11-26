(* ::Package:: *)

(*FormCalc C code of |M_1|^2 of nu_e nu_e~ -> W- W+ gamma in unitary gauge (written to feynAmp_C).*)

Needs["FeynArts`"];
Needs["FormCalc`"];

CKM = IndexDelta;
SetLanguage["C"];

born = CalcFeynAmp[CreateFeynAmp[
	InsertFields[CreateTopologies[0,2->3],{F[1,{1}],-F[1,{1}]}->{V[3],-V[3],V[1]},
		Model->{"SM","UnitarySM"},GenericModel->{"Lorentz","UnitaryLorentz"}],
	GaugeRules->{GaugeXi[V[2]]->Infinity,GaugeXi[V[1]]->Infinity,GaugeXi[V[3]]->Infinity}]];
{born} = Abbreviate[{born},6,Preprocess->OnSize[100,Simplify,500,DenCollect]];
WriteSquaredME[born,{},ColourME[born,All],OptimizeAbbr[Abbr[]],OptimizeAbbr[Subexpr[]],
	SetupCodeDir["feynAmp_C",Drivers->"feynAmp.drivers"]];
