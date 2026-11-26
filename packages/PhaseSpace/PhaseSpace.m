(* ::Package:: *)

(*Phase-space points, weights and Vegas integrations (Cuba library). The 3-body
  parametrizations are those of App. B of the paper.*)

BeginPackage["PhaseSpace`",{"ExplLorentzAlgebra`","WwpmcHelpers`"}]

kallenLambda::usage = "kallenLambda[x,y,z] is the Kaellen function.";
mk2BodyPSPoint::usage =
	"mk2BodyPSPoint[sqrts,m1,m2,cosTheta,phi] gives the 2->2 phase-space point {pa,pb,p1,p2} "<>
	"with massless incoming momenta along the z axis.";
mk3BodyPSPoint::usage =
	"mk3BodyPSPoint[sqrts,m1,m2,m3,arg1,arg2,theta,beta,phi] gives the 2->3 phase-space point "<>
	"{pa,pb,p1,p2,p3} in the parametrizations of App. B of the paper: \"method\"->\"p10p20\" "<>
	"(arg1=p1^0, arg2=p2^0) or \"method\"->\"p1lalpha\" (arg1=|p1|, arg2=angle(p1,p2)). "<>
	"Returns \"invalid\" outside the phase space.";
psPointsFromParams::usage =
	"psPointsFromParams[sqrts,p1ls,alphas,thetas,betas,phis,{i1,i2,i3},masses] gives the "<>
	"\"p1lalpha\" phase-space points for all combinations of the parameters, with the "<>
	"parametrization momenta p1,p2,p3 placed at positions i1,i2,i3.";
momentumRules::usage = "momentumRules[psPoint] gives the rules {p1->...,p2->...,...}.";
gaugeVectorRules::usage =
	"gaugeVectorRules[psPoint] gives the rules {n1->...,...} for the light-cone gauge vectors "<>
	"n_i = (p_i^0,-p_i).";
angleBetween::usage = "angleBetween[i,j,psPoint] is the angle between the momenta i and j.";
mkVegasIntegrand::usage =
	"mkVegasIntegrand[f,sqrts,masses] gives the Vegas integrand (including flux factor and "<>
	"phase-space weight in pb) of the function f[psPoint] in the parameters \"p10p20\" (3-body) "<>
	"or \"costheta\" (2-body).";
mkVegasConvolutionIntegrand::usage =
	"mkVegasConvolutionIntegrand[f1,fx,sqrts,masses,specIdx,emIdx,cut] gives the Vegas integrand "<>
	"of the x convolution of f1[x,psPoint] (x=1 term) and fx[x,psPoint] in (x,P_ia^2,phi), "<>
	"with the cut applied to the reduced Born phase-space points.";
mkReducedBornFI::usage =
	"mkReducedBornFI[sqrts,mEm,mRec,pia2,x,phi,specIdx,emIdx] gives the 2->2 reduced Born "<>
	"phase-space point of an FI dipole for fixed P_ia^2 and x.";
vegasIntegrate3Body::usage =
	"vegasIntegrate3Body[f,sqrts,m1,m2,m3] integrates f[psPoint] over the 2->3 phase space.";
vegasIntegrate2Body::usage =
	"vegasIntegrate2Body[f,sqrts,m1,m2] integrates f[psPoint] over the 2->2 phase space.";
vegasIntegrateConvolution::usage =
	"vegasIntegrateConvolution[f1,fx,sqrts,m1,m2,specIdx,emIdx,cut] integrates the x "<>
	"convolution of an FI dipole (see mkVegasConvolutionIntegrand).";
degToRad::usage = "degToRad[a] converts degrees to radians.";
pseudoRapidity::usage = "pseudoRapidity[theta] is the pseudo-rapidity for the polar angle theta.";
beamAngleCut::usage =
	"beamAngleCut[i,thetaMin,thetaMax] is the cut thetaMin<=angle(p1,p_i)<=thetaMax.";
pseudoRapidityCut::usage =
	"pseudoRapidityCut[i,etaMin,etaMax] is the cut etaMin<=eta_i<=etaMax w.r.t. the axis of p1.";
combineCuts::usage = "combineCuts[{cut1,cut2,...}] is the conjunction of the cuts.";

Begin["`Private`"]

kallenLambda[x_,y_,z_] := x^2+y^2+z^2-2x y-2x z-2y z

gevToPb = SetPrecision[389379660,200];

fluxFactor[sqrts_] := 1/2/Sqrt[kallenLambda[sqrts^2,0,0]]

twoBodyMomentum[m1_,m2_,sqrts_] := Abs[Sqrt[kallenLambda[m1^2,m2^2,sqrts^2]]/2/sqrts]

incomingMomenta[sqrts_] := With[{p=twoBodyMomentum[0,0,sqrts]},
	{{Sqrt[p^2],0,0,p},{Sqrt[p^2],0,0,-p}}]

rotPhi[s_,c_,v_] := {v[[1]]*c-v[[2]]*s, v[[1]]*s+v[[2]]*c, v[[3]]}
rotTheta[s_,c_,v_] := {v[[1]]*c+v[[3]]*s, v[[2]], v[[3]]*c-v[[1]]*s}

setInputPrecision[input_,prec_] := SetPrecision[#,If[prec===Automatic,Min[Accuracy/@input],prec]]&/@input

Options[mk2BodyPSPoint] = {"inputPrecision"->Automatic};
mk2BodyPSPoint[sqrtsIn_?NumericQ,m1In_?NumericQ,m2In_?NumericQ,cosThetaIn_?NumericQ,phiIn_?NumericQ,
	OptionsPattern[]] :=
Module[{sqrts,m1,m2,cosTheta,phi,theta,p,p1,p2},
	{sqrts,m1,m2,cosTheta,phi} =
		setInputPrecision[{sqrtsIn,m1In,m2In,cosThetaIn,phiIn},OptionValue["inputPrecision"]];
	If[sqrts<m1+m2 || cosTheta<-1 || cosTheta>1, Return["invalid"]];
	theta = ArcCos[cosTheta];
	p = twoBodyMomentum[m1,m2,sqrts];
	p1 = {Sqrt[p^2+m1^2], p*Sin[theta], 0, p*Cos[theta]};
	p2 = {Sqrt[p^2+m2^2], -p*Sin[theta], 0, -p*Cos[theta]};
	p1[[2;;4]] = rotPhi[Sin[phi],Cos[phi],p1[[2;;4]]];
	p2[[2;;4]] = rotPhi[Sin[phi],Cos[phi],p2[[2;;4]]];
	Join[incomingMomenta[sqrts],{p1,p2}]
	];

(*upper bound of p1^0 (independent of alpha)*)
p10Max[sqrts_,m1_,m2_,m3_] := sqrts/2+(m1^2-(m2+m3)^2)/4/(sqrts/2)

p20Bounds[sqrts_,p10_,m1_,m2_,m3_] :=
Module[{delta,delta23,h1,h2},
	delta = 4(sqrts/2)(sqrts/2-p10)+m1^2;
	delta23 = m2^2-m3^2;
	h1 = (2(sqrts/2)-p10)(delta+delta23);
	h2 = Sqrt[(p10^2-m1^2)((delta+delta23)^2-4 m2^2 delta)];
	{(1/2/delta)(h1-h2), (1/2/delta)(h1+h2)}
	];

p20Max[sqrts_,m1_,m2_,m3_] :=
	NMaximize[{p20Bounds[sqrts,p10,m1,m2,m3][[2]], m1<=p10<=p10Max[sqrts,m1,m2,m3]},{p10}][[1]]

(*p2^0 as a function of the angle alpha between p1 and p2 (App. B): the solutions of the
  quadratic equation quadA p20^2 + quadB p20 + quadC = 0*)
auxA = m1^2+m2^2-m3^2-2 p10 sqrts+sqrts^2;
quadA = 4((p10-sqrts)^2-cosAlpha^2 (p10^2-m1^2));
quadB = 4(p10-sqrts) auxA;
quadC = auxA^2+(2 m2 cosAlpha)^2 (p10^2-m1^2);
p20Solution[sign_] := (-quadB+sign Sqrt[quadB^2-4 quadA quadC])/2/quadA;
p20MinusFunc = Function[{sqrts,p10,m1,m2,m3,cosAlpha},Evaluate[p20Solution[-1]]];
p20PlusFunc = Function[{sqrts,p10,m1,m2,m3,cosAlpha},Evaluate[p20Solution[+1]]];

discA = 4 m2^2 (-1+cosAlpha^2)+4 sqrts^2;
discB = 4 sqrts (-m1^2+m2^2+m3^2-sqrts^2);
discC = (m1^2+m2^2-m3^2+sqrts^2)^2-4 m2^2 sqrts^2-4 m1^2 m2^2 cosAlpha^2;
p10MaxRootFunc = Function[{sqrts,m1,m2,m3,cosAlpha},
	Evaluate[(-discB-Sqrt[discB^2-4 discA discC])/2/discA]];
p10SignChangeFunc = Function[{sqrts,m1,m2,m3},
	Evaluate[-(m1^2+(m2-sqrts)^2-m3^2)/2/(m2-sqrts)]];

(*upper bound of p1^0 for given alpha*)
p10Max[sqrts_,m1_,m2_,m3_,cosAlpha_] :=
	If[cosAlpha<=0, p10MaxRootFunc[sqrts,m1,m2,m3,cosAlpha], p10SignChangeFunc[sqrts,m1,m2,m3]]

zeroQ[a_?(Precision[#]===MachinePrecision&)] := Abs[a]<1*^-5;
zeroQ[a_] := a==0;

(*For cos(alpha)<0 and p1^0 above the sign change, both solutions are viable and one is picked
  at random. This only happens on trajectory points, which carry no phase-space weight.*)
p20FromAlpha[sqrts_,m1_,m2_,m3_,p10_,cosAlpha_] :=
Module[{p20,p20Minus,p20Plus},
	p20Minus = p20MinusFunc[sqrts,p10,m1,m2,m3,cosAlpha];
	p20Plus = p20PlusFunc[sqrts,p10,m1,m2,m3,cosAlpha];
	p20 = If[p10<p10SignChangeFunc[sqrts,m1,m2,m3],
		If[cosAlpha<0,p20Plus,p20Minus],
		If[cosAlpha<0,RandomChoice[{p20Minus,p20Plus}],"invalid"]];
	If[p20=!="invalid" && !zeroQ[Im[p20]], p20="invalid"];
	p20
	];

validP10Q[sqrts_,m1_,m2_,m3_,p10_,cosAlpha_] := m1<=p10<=p10Max[sqrts,m1,m2,m3,cosAlpha]

validP20Q[sqrts_,m1_,m2_,m3_,p10_,p20_] :=
	With[{bounds=p20Bounds[sqrts,p10,m1,m2,m3]}, bounds[[1]]<=p20<=bounds[[2]]]

(*{p1^0,|p1|,p2^0,|p2|,cos(alpha)} for both parametrizations*)
threeBodyParams[p10_,p20_,sqrts_,m1_,m2_,m3_,"p10p20"] :=
Module[{p1l,p2l},
	If[!validP10Q[sqrts,m1,m2,m3,p10,-1] || !validP20Q[sqrts,m1,m2,m3,p10,p20],
		Return["invalid"]];
	p1l = Sqrt[p10^2-m1^2];
	p2l = Sqrt[p20^2-m2^2];
	{p10,p1l,p20,p2l,(2sqrts(sqrts/2-p10-p20)+m1^2+m2^2+2*p10*p20-m3^2)/2/p1l/p2l}
	];
threeBodyParams[p1l_,alpha_,sqrts_,m1_,m2_,m3_,"p1lalpha"] :=
Module[{p10,p20,cosAlpha},
	p10 = Sqrt[p1l^2+m1^2];
	cosAlpha = Cos[alpha];
	If[!validP10Q[sqrts,m1,m2,m3,p10,cosAlpha], Return["invalid"]];
	p20 = p20FromAlpha[sqrts,m1,m2,m3,p10,cosAlpha];
	If[p20==="invalid", Return["invalid"]];
	{p10,p1l,p20,Sqrt[p20^2-m2^2],cosAlpha}
	];

Options[mk3BodyPSPoint] = {"method"->"p10p20","inputPrecision"->Automatic};
mk3BodyPSPoint[
	sqrtsIn_?NumericQ,m1In_?NumericQ,m2In_?NumericQ,m3In_?NumericQ,
	arg1In_?NumericQ,arg2In_?NumericQ,thetaIn_?NumericQ,betaIn_?NumericQ,phiIn_?NumericQ,
	OptionsPattern[]] :=
Module[{sqrts,m1,m2,m3,arg1,arg2,theta,beta,phi,params,p10,p1l,p20,p2l,cosAlpha,p1,p2,p3},
	{sqrts,m1,m2,m3,arg1,arg2,theta,beta,phi} = setInputPrecision[
		{sqrtsIn,m1In,m2In,m3In,arg1In,arg2In,thetaIn,betaIn,phiIn},OptionValue["inputPrecision"]];
	params = threeBodyParams[arg1,arg2,sqrts,m1,m2,m3,OptionValue["method"]];
	If[sqrts<m1+m2+m3 || params==="invalid", Return["invalid"]];
	{p10,p1l,p20,p2l,cosAlpha} = params;
	p1 = {p10,p1l*Sin[theta],0,p1l*Cos[theta]};
	p2 = Join[{p20},p2l rotTheta[Sin[theta],Cos[theta],
		{Cos[beta]Sin[ArcCos[cosAlpha]],Sin[beta]Sin[ArcCos[cosAlpha]],cosAlpha}]];
	p3 = {sqrts,0,0,0}-p1-p2;
	{p1,p2,p3} = Map[Join[{#[[1]]},rotPhi[Sin[phi],Cos[phi],#[[2;;4]]]]&,{p1,p2,p3}];
	Join[incomingMomenta[sqrts],{p1,p2,p3}]
	];

Options[psPointsFromParams] = {"inputPrecision"->Automatic};
psPointsFromParams[sqrts_,p1ls_,alphas_,thetas_,betas_,phis_,{i1_,i2_,i3_},masses_,
	OptionsPattern[]] :=
Module[{params,points,good},
	params = Join[{sqrts},masses,#]&/@Tuples[{p1ls,alphas,thetas,betas,phis}];
	points = mk3BodyPSPoint[Sequence@@#,"method"->"p1lalpha",
		"inputPrecision"->OptionValue["inputPrecision"]]&/@params;
	good = Flatten[Position[points,_?(FreeQ[#,"invalid"]&),{1},Heads->False]];
	If[Length[good]<Length[points],
		Print["Excluded the parameters ",Delete[params,List/@good]]];
	Permute[#,FindPermutation[{1,2,i1,i2,i3},{1,2,3,4,5}]]&/@points[[good]]
	];

momentumRules[psPoint_] := Symbol["p"<>ToString[#]]->psPoint[[#]]&/@Range[Length[psPoint]];

gaugeVectorRules[psPoint_] :=
	Symbol["n"<>ToString[#]]->Join[{psPoint[[#,1]]},-psPoint[[#,2;;4]]]&/@Range[Length[psPoint]];

angleBetween[i_,j_,psPoint_] :=
Module[{ni,nj},
	ni = Norm[psPoint[[i,2;;4]]];
	nj = Norm[psPoint[[j,2;;4]]];
	If[ni==0||nj==0, Return[Pi/2]];
	Re[ArcCos[(psPoint[[i,2;;4]] . psPoint[[j,2;;4]])/ni/nj]]
	];

(*flux factor times phase-space weight in pb*)
psWeight[sqrts_,{_,_,_}] := fluxFactor[sqrts]*gevToPb*1/8/(2Pi)^5
psWeight[sqrts_,{m1_,m2_}] := fluxFactor[sqrts]*gevToPb*Sqrt[kallenLambda[sqrts^2,m1^2,m2^2]]*
	1/8/sqrts^2/(2Pi)^2
(*for the variables (P_ia^2,phi) of the reduced Born phase space*)
convolutionWeight[sqrts_] := fluxFactor[sqrts]*gevToPb*(1/Sqrt[kallenLambda[sqrts^2,0,0]])*1/4/(2Pi)^2

(*integrands only evaluate for numeric arguments, as required by Cuba`Vegas*)
Options[mkVegasIntegrand] = {"inputPrecision"->200};
mkVegasIntegrand[f_,sqrts_,masses_,OptionsPattern[]] :=
	vegasIntegrand[f,sqrts,masses,OptionValue["inputPrecision"]]

vegasIntegrand[f_,sqrts_,masses_,prec_][params__?NumericQ] :=
Module[{psPoint},
	psPoint = If[Length[masses]==3,
		mk3BodyPSPoint[sqrts,Sequence@@masses,params,"method"->"p10p20","inputPrecision"->prec],
		mk2BodyPSPoint[sqrts,Sequence@@masses,params,"inputPrecision"->prec]];
	If[psPoint==="invalid", 0, Re[f[psPoint]]*psWeight[sqrts,masses]]
	];

cubaVegasPath = If[StringQ[Environment["WWPMC_CUBA_VEGAS"]],
	Environment["WWPMC_CUBA_VEGAS"],
	FileNameJoin[{$HomeDirectory,"local","Cuba-4.2.2","bin","Vegas"}]];
If[Length[DownValues[Cuba`Vegas]]==0,
	If[FileExistsQ[cubaVegasPath],
		Install[cubaVegasPath],
		Print["PhaseSpace: Cuba Vegas executable not found at ",cubaVegasPath,
			" (set WWPMC_CUBA_VEGAS)."]]];

vegasOptions = {Cuba`MinPoints->10000,Compiled->False};

vegasIntegrate3Body[f_,sqrts_,m1_,m2_,m3_,opts:OptionsPattern[]] :=
Module[{integrand,p10,p20,cosTheta,beta,phi},
	integrand = mkVegasIntegrand[f,sqrts,{m1,m2,m3}];
	Cuba`Vegas[integrand[p10,p20,ArcCos[cosTheta],beta,phi],
		{p10,m1,p10Max[sqrts,m1,m2,m3]},{p20,m2,p20Max[sqrts,m1,m2,m3]},
		{cosTheta,-1,1},{beta,0,2Pi},{phi,0,2Pi},
		Sequence@@FilterRules[Join[{opts},vegasOptions],Options[Cuba`Vegas]]]
	];

vegasIntegrate2Body[f_,sqrts_,m1_,m2_,opts:OptionsPattern[]] :=
Module[{integrand,cosTheta,phi},
	integrand = mkVegasIntegrand[f,sqrts,{m1,m2}];
	Cuba`Vegas[integrand[cosTheta,phi],{cosTheta,-1,1},{phi,0,2Pi},
		Sequence@@FilterRules[Join[{opts},vegasOptions],Options[Cuba`Vegas]]]
	];

mkReducedBornFI[sqrts_?NumericQ,mEm_?NumericQ,mRec_?NumericQ,pia2_?NumericQ,x_?NumericQ,
	phi_?NumericQ,specIdx_,emIdx_] :=
Module[{sign,pSpec,pOther,e,pz,pT2,pia,res},
	sign = If[specIdx==1,1,-1];
	pSpec = {sqrts/2,0,0,sign sqrts/2};
	pOther = {sqrts/2,0,0,-sign sqrts/2};
	e = ((mEm^2-pia2)/(x sqrts)+(pia2-mRec^2)/sqrts)/2;
	pz = sign*((pia2-mRec^2)/sqrts-(mEm^2-pia2)/(x sqrts))/2;
	pT2 = e^2-pz^2-pia2;
	If[pT2<0, Return["invalid"]];
	pia = {e,Sqrt[pT2] Cos[phi],Sqrt[pT2] Sin[phi],pz};
	res = ConstantArray[Null,4];
	res[[specIdx]] = x pSpec;
	res[[3-specIdx]] = pOther;
	res[[emIdx]] = x pSpec+pia;
	res[[7-emIdx]] = pOther-pia;
	res
	];

mkVegasConvolutionIntegrand[f1_,fx_,sqrts_,masses_,specIdx_,emIdx_,cut_] :=
	convolutionIntegrand[f1,fx,sqrts,masses,specIdx,emIdx,cut]

(*x-dependent term minus the x=1 term at the same P_ia^2*)
convolutionIntegrand[f1_,fx_,sqrts_,masses_,specIdx_,emIdx_,cut_][
	x_?NumericQ,pia2_?NumericQ,phi_?NumericQ] :=
	convolutionTerm[fx,x,x,fluxFactor[sqrts]/fluxFactor[Sqrt[x]*sqrts],Sqrt[x] sqrts,
		sqrts,masses,specIdx,emIdx,cut,pia2,phi]-
	convolutionTerm[f1,x,1,1,sqrts,sqrts,masses,specIdx,emIdx,cut,pia2,phi]

convolutionTerm[f_,x_,xMap_,factor_,sqrtsHat_,sqrts_,masses_,specIdx_,emIdx_,cut_,pia2_,phi_] :=
Module[{psPoint,res},
	psPoint = mkReducedBornFI[sqrts,masses[[emIdx-2]],masses[[5-emIdx]],pia2,xMap,phi,specIdx,emIdx];
	If[psPoint==="invalid" || !TrueQ[cut[psPoint]], Return[0.]];
	res = Quiet@Check[factor*f[x,psPoint]*convolutionWeight[sqrtsHat],$Failed];
	If[NumericQ[res],Re[res],0.]
	];

vegasIntegrateConvolution[f1_,fx_,sqrts_,m1_,m2_,specIdx_,emIdx_,cut_,opts:OptionsPattern[]] :=
Module[{integrand,x,pia2,phi,mEm},
	mEm = If[emIdx==3,m1,m2];
	integrand = mkVegasConvolutionIntegrand[f1,fx,sqrts,{m1,m2},specIdx,emIdx,cut];
	Cuba`Vegas[integrand[x,pia2,phi],{pia2,mEm^2-sqrts^2,mEm^2},{phi,0,2Pi},{x,0,1},
		Sequence@@FilterRules[Join[{opts},vegasOptions],Options[Cuba`Vegas]]]
	];

degToRad[a_] := a/360*2*Pi
pseudoRapidity[theta_] := -Log[Tan[theta/2]]

beamAngleCut[i_,thetaMin_,thetaMax_] := (thetaMin<=angleBetween[1,i,#]<=thetaMax)&
pseudoRapidityCut[i_,etaMin_,etaMax_] := (etaMin<=pseudoRapidity[angleBetween[1,i,#]]<=etaMax)&
combineCuts[cuts_List] := Function[{psPoint},AllTrue[cuts,#[psPoint]&]]

End[]

EndPackage[]
