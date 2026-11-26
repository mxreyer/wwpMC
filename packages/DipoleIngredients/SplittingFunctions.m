(* ::Package:: *)

(*Dipole splitting functions. The factor 1/((p_i+p_j)^2-m_ij^2) [1/x for FI and IF dipoles] and
  the coupling 2e^2 are applied in getDipoleTerm, i.e. the functions below are (p_i k) g^(sub)
  [(p_i k) x g^(sub)] in the notation of the paper. The fermion dipoles are those of
  hep-ph/9904440 (summed over tau); with m_i = M_W they serve as surrogates for the W boson.*)

BeginPackage["DipoleIngredients`",{"FeynCalc`"}]

fermionDipoleFF::usage = "fermionDipoleFF is the FF fermion dipole function.";
fermionDipoleFI::usage = "fermionDipoleFI is the FI fermion dipole function (massless spectator).";
fermionDipoleIF::usage = "fermionDipoleIF is the IF fermion dipole function.";
wBosonDipoleFF::usage = "wBosonDipoleFF[mu,nu] is the tensorial FF W-boson dipole function.";
wBosonDipoleFI::usage = "wBosonDipoleFI[mu,nu] is the tensorial FI W-boson dipole function.";

Begin["`Private`"]

fermionDipoleFF = (1/dipoleRik)*(
	2/(1-dipoleZi*(1-dipoleYijk))-
	(1+dipoleZi+dipoleMij^2/dipolePiPj));

fermionDipoleFI = 2/(2-dipoleXijk-dipoleZi)-(1+dipoleZi)-dipoleMi^2/dipolePiPj;

fermionDipoleIF = 2/(2-dipoleXijk-dipoleZj)-
	Sqrt[(2 dipoleMi^2 dipoleXijk+dipoleQbar2)^2-4 dipoleQ2 dipoleMi^2 dipoleXijk^2]/
		Sqrt[dipoleLambdaIK](1+dipoleXijk)-
	dipoleXijk dipoleMi^2/dipolePiPj;

wBosonDipoleFF[\[Mu]_,\[Nu]_] :=
With[{
	scalar = 1/(1-dipoleZi(1-dipoleYijk))+1/(1-dipoleZj(1-dipoleYijk))-2-dipoleMi^2/2/dipolePiPj,
	ptPt = (-1/(1-dipoleZj(1-dipoleYijk))+1+(dipoleZi-1)^2 dipoleMi^2/dipolePiPj)/dipoleMi^2,
	kTkT = ((dipoleZi-1)^2 dipoleMi^2/dipolePiPj+2 dipoleZi (dipoleZi-1))/dipoleKT2Sud,
	ptkT = (dipoleZi-1)/dipolePiPj},
	2/dipoleRik*(
		scalar*(
			-dipoleGmunu[LorentzIndex[\[Mu]],LorentzIndex[\[Nu]]]+
			FV[dipolePtij,\[Mu]]FV[dipolePtij,\[Nu]]/dipoleMi^2)+
		ptPt*FV[dipolePtij,\[Mu]]FV[dipolePtij,\[Nu]]+
		kTkT*(
			FV[dipoleKTSud,\[Mu]]FV[dipoleKTSud,\[Nu]]+
			dipoleKT2Sud/2*dipoleGL[LorentzIndex[\[Mu]],LorentzIndex[\[Nu]]])+
		ptkT*(
			FV[dipolePtij,\[Mu]]FV[dipoleKTSud,\[Nu]]+
			FV[dipoleKTSud,\[Mu]]FV[dipolePtij,\[Nu]]))];

wBosonDipoleFI[\[Mu]_,\[Nu]_] :=
With[{
	scalar = 1/(2-dipoleXijk-dipoleZi)+1/(1-dipoleXijk+dipoleZi)-2-dipoleMi^2/2/dipolePiPj,
	ptPt = (-1/(1-dipoleXijk+dipoleZi)+1+(dipoleZi-1)^2 dipoleMi^2/dipolePiPj)/dipoleMi^2,
	kTkT = 1/dipolePiPj,
	ptkT = (dipoleZi-1)/dipolePiPj},
	2*(
		scalar*(
			-dipoleGmunu[LorentzIndex[\[Mu]],LorentzIndex[\[Nu]]]+
			FV[dipolePtij,\[Mu]]FV[dipolePtij,\[Nu]]/dipoleMi^2)+
		ptPt*FV[dipolePtij,\[Mu]]FV[dipolePtij,\[Nu]]+
		kTkT*(
			FV[dipoleKTSud,\[Mu]]FV[dipoleKTSud,\[Nu]]+
			dipoleKT2Sud/2*dipoleGL[LorentzIndex[\[Mu]],LorentzIndex[\[Nu]]])+
		ptkT*(
			FV[dipolePtij,\[Mu]]FV[dipoleKTSud,\[Nu]]+
			FV[dipoleKTSud,\[Mu]]FV[dipolePtij,\[Nu]]))];

End[]

EndPackage[]
