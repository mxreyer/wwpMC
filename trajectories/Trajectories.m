(* ::Package:: *)

(*|M_1|^2/|M_sub|^2 on phase-space trajectories into the collinear and soft regions (paper
  Sects. 5.2, 5.3), built with the "p1lalpha" parametrization of App. B: p1 is the photon with
  energy k0, p2 the emitter at the angle alpha to it, and theta, beta, phi are fixed.*)

Needs["WwpmcHelpers`"];

(*angles between emitter i and photon j and, for each dipole set, the ratios*)
trajectoryRatios[{i_,j_},dipoleSets_List,k0s_,alphas_] :=
Module[{rest,points,data},
	rest = First[Complement[{3,4,5},{i,j}]];
	points = psPointsFromParams[sqrtS,k0s,alphas,{Pi-Pi/5},{Pi/3},{5Pi/3},{j,i,rest},
		realMasses[[{j,i,rest}]],"inputPrecision"->precision];
	data = Function[set,transposeAssociations[
		Re[getRS[#,realMasses,smParams,set,realME2Helicity]]&/@points]]/@dipoleSets;
	<|"theta"->(angleBetween[i,j,#]&/@points),"ros"->data[[;;,Key["ros"]]]|>
	];

(*Collinear trajectories (alpha -> 0) for k0 = sqrt(s)/{5,10,50,1000} and soft trajectories
  (k0 -> 0) for alpha = Pi/10, Pi/3, Pi/2, written to plotting/data/<process>_trajectories_*.
  dipoleSets = {W-boson dipoles, fermion dipoles}.*)
writeTrajectories[{i_,j_},dipoleSets_,process_] :=
Module[{dir,writeRatios,res,k0s},
	dir[limit_] := With[{d=FileNameJoin[{thisFileDir[],"..","plotting","data",process<>"_trajectories_"<>limit}]},
		Quiet[CreateDirectory[d,CreateIntermediateDirectories->True]]; d];
	writeRatios[limit_,n_] := (
		Export[FileNameJoin[{dir[limit],"ros-wBoson-"<>ToString[n]<>".csv"}],res["ros"][[1]]];
		Export[FileNameJoin[{dir[limit],"ros-fermion-"<>ToString[n]<>".csv"}],res["ros"][[2]]]);
	Do[
		res = trajectoryRatios[{i,j},dipoleSets,{sqrtS/{5,10,50,1000}[[n]]},3Pi/4*Power[10,Range[-6,0,1/6]]];
		Export[FileNameJoin[{dir["collinear"],"alpha.csv"}],res["theta"]];
		writeRatios["collinear",n],
		{n,4}];
	k0s = 4*sqrtS/10*Power[10,Range[-2.5,0,1/20]];
	Export[FileNameJoin[{dir["soft"],"k0.csv"}],k0s];
	Do[
		res = trajectoryRatios[{i,j},dipoleSets,k0s,{{Pi/10,Pi/3,Pi/2}[[n]]}];
		writeRatios["soft",n],
		{n,3}];
	];
