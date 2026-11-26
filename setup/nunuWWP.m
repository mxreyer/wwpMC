(* ::Package:: *)

(*nu_e nu_e~ -> W+ W- (gamma) with FF dipoles (paper Sect. 5.2).
  Momenta: 1 nu_e, 2 nu_e~, 3 W-, 4 W+, 5 photon.*)

Needs["WwpmcHelpers`"];
Get[FileNameJoin[{thisFileDir[],"Common.m"}]];

If[!ValueQ[smInputs], smInputs = <|
	"m_W"->803692*^-4,"m_e"->51099895*^-11,"m_Z"->91188*^-3,"m_H"->1252*^-1,"Gmu"->11663788*^-12|>];
If[!ValueQ[muDimReg], muDimReg = sqrtS];

smParams = SetPrecision[smParameters[smInputs],precision];
fcParams = SetPrecision[formCalcParameters[smInputs],precision];
mW = SMP["m_W"]/.smParams;
realMasses = SetPrecision[{0,0,mW,mW,0},precision];
bornMasses = SetPrecision[{0,0,mW,mW},precision];

cut = combineCuts[{
	pseudoRapidityCut[3,pseudoRapidity[thetaMax],pseudoRapidity[thetaMin]],
	pseudoRapidityCut[4,pseudoRapidity[thetaMax],pseudoRapidity[thetaMin]]}];

(*|M_1|^2: compiled helicity amplitudes (integrations), high-precision helicity amplitudes
  (trajectories), FormCalc C code (cross-checks)*)
realME2 := realME2 =
	With[{me2=mkCompiledHelicityME2Function["nunuWWP",fcParams]}, me2[#]/4&];
realME2Helicity := realME2Helicity =
	With[{me2=mkHelicityME2Function["nunuWWP",fcParams]}, me2[#]/4&];
realME2CalcFeynAmp = compiledFormCalcME2[#,fcParams,"nunuWWP"]/4&;

born[pol_] := born[pol] =
	mkME2Function[Get[FileNameJoin[{bornME2Dir,"nunuWW","ampSquared"<>pol<>".m"}]]];

dipoles = <|
	"wBoson" -> {
		<|"bornME2"->born["SSUS"],"spinAverage"->1/4,"polarizationVectors"->{eps3,eps3ast},
		  "ijk"->{3,5,4},"mij"->mW,"splittingFunction"->wBosonDipoleFF|>,
		<|"bornME2"->born["SSSU"],"spinAverage"->1/4,"polarizationVectors"->{eps4,eps4ast},
		  "ijk"->{4,5,3},"mij"->mW,"splittingFunction"->wBosonDipoleFF|>},
	"fermion" -> Table[
		<|"bornME2"->born["SSSS"],"spinAverage"->1/4,"polarizationVectors"->None,
		  "ijk"->ijk,"mij"->mW,"splittingFunction"->fermionDipoleFF|>,
		{ijk,{{3,5,4},{4,5,3}}}]|>;

intDipole[me2_,jk_,charges_,id_] :=
	<|"bornME2"->me2,"spinAverage"->1/4,"jk"->jk,"charges"->charges,"id"->id|>;
intDipoles = <|
	"wBoson" -> {
		intDipole[born["SSSS"],{3,4},{-1,+1},"wBosonFF"],
		intDipole[goldstoneME2[born["SSUS"],{eps3,eps3ast},p3],{3,4},{-1,+1},"goldstoneFF"],
		intDipole[born["SSSS"],{4,3},{+1,-1},"wBosonFF"],
		intDipole[goldstoneME2[born["SSSU"],{eps4,eps4ast},p4],{4,3},{+1,-1},"goldstoneFF"]},
	"fermion" -> {
		intDipole[born["SSSS"],{3,4},{-1,+1},"fermionFF"],
		intDipole[born["SSSS"],{4,3},{+1,-1},"fermionFF"]}|>;
