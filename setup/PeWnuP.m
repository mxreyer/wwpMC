(* ::Package:: *)

(*gamma e- -> W- nu_e (gamma) with the FI W-boson and the IF electron dipole (paper Sect. 5.3).
  Momenta: 1 photon, 2 e-, 3 W-, 4 nu_e, 5 photon. The electron is massless; the collinear
  initial-state singularity of the integrated IF dipole is regularized by regulatorMass.*)

Needs["WwpmcHelpers`"];
Get[FileNameJoin[{thisFileDir[],"Common.m"}]];

If[!ValueQ[smInputs], smInputs = <|
	"m_W"->803692*^-4,"m_e"->0,"m_Z"->91188*^-3,"m_H"->1252*^-1,"Gmu"->11663788*^-12|>];
If[!ValueQ[muDimReg], muDimReg = sqrtS];
If[!ValueQ[regulatorMass], regulatorMass = 51099895*^-11];

smParams = SetPrecision[smParameters[smInputs],precision];
fcParams = SetPrecision[formCalcParameters[smInputs],precision];
mW = SMP["m_W"]/.smParams;
mE = SMP["m_e"]/.smParams;
realMasses = SetPrecision[{0,mE,mW,0,0},precision];
bornMasses = SetPrecision[{0,0,mW,0},precision];

cut = combineCuts[{beamAngleCut[3,thetaMin,thetaMax]}];

(*|M_1|^2: compiled helicity amplitudes (integrations), high-precision helicity amplitudes
  (trajectories), FormCalc C code (cross-checks)*)
realME2 := realME2 =
	With[{me2=mkCompiledHelicityME2Function["PeWnuP",fcParams]}, me2[#]/4&];
realME2Helicity := realME2Helicity =
	With[{me2=mkHelicityME2Function["PeWnuP",fcParams]}, me2[#]/4&];
realME2CalcFeynAmp = compiledFormCalcME2[#,fcParams,"PeWnuP"]/4&;

born[pol_] := born[pol] =
	mkME2Function[Get[FileNameJoin[{bornME2Dir,"PeWnu","ampSquared"<>pol<>".m"}]]];

electronDipole = <|"bornME2"->born["SSSS"],"spinAverage"->1/4,"polarizationVectors"->None,
	"ijk"->{2,5,3},"mij"->mE,"splittingFunction"->fermionDipoleIF|>;
dipoles = <|
	"wBoson" -> {
		<|"bornME2"->born["SSUS"],"spinAverage"->1/4,"polarizationVectors"->{eps3,eps3ast},
		  "ijk"->{3,5,2},"mij"->mW,"splittingFunction"->wBosonDipoleFI|>,
		electronDipole},
	"fermion" -> {
		<|"bornME2"->born["SSSS"],"spinAverage"->1/4,"polarizationVectors"->None,
		  "ijk"->{3,5,2},"mij"->mW,"splittingFunction"->fermionDipoleFI|>,
		electronDipole}|>;

intDipole[me2_,jk_,id_] :=
	<|"bornME2"->me2,"spinAverage"->1/4,"jk"->jk,"charges"->{-1,-1},"id"->id|>;
intElectronDipole = Append[intDipole[born["SSSS"],{2,3},"fermionIF"],"regulatorMass"->regulatorMass];
intDipoles = <|
	"wBoson" -> {
		intDipole[born["SSSS"],{3,2},"wBosonFI"],
		intDipole[goldstoneME2[born["SSUS"],{eps3,eps3ast},p3],{3,2},"goldstoneFI"],
		intElectronDipole},
	"fermion" -> {
		intDipole[born["SSSS"],{3,2},"fermionFI"],
		intElectronDipole}|>;
