(* ::Package:: *)

(*Numerical evaluation of the FeynCalc Born matrix elements |M_0|^2 in FeynCalcME2s.*)

BeginPackage["EvalFeynCalcME2`",{"FeynCalc`","ExplLorentzAlgebra`"}]

expandME2::usage =
	"expandME2[e] expands the scalar products and Levi-Civita contractions of the FeynCalc "<>
	"expression e.";
mkME2Function::usage =
	"mkME2Function[me2] abbreviates the invariants and powers of the FeynCalc expression me2 and "<>
	"gives {function, arguments}, where the function takes the explicit values of the arguments.";
evalME2::usage =
	"evalME2[{function,arguments},momRules,polRules,smParams] evaluates a matrix element made by "<>
	"mkME2Function for explicit momenta, polarization vectors and parameters (SMP rules).";
me2Tensor::usage =
	"me2Tensor[{eps,epsConj},me2,momRules,smParams] gives the 4x4 tensor T^mu T^nu* obtained by "<>
	"inserting basis vectors for the open polarization vectors eps, epsConj of me2.";

Begin["`Private`"]

expandME2 = ExpandScalarProduct[EpsEvaluate[#]]&;

evalInvariants[e_,momRules_,polRules_] :=
Module[{res},
	res = e/.Pair[Momentum[q1_],Momentum[q2_]] :>
		lorentzProduct[Evaluate[q1/.momRules/.polRules],Evaluate[q2/.momRules/.polRules]];
	res = res/.Eps[Momentum[q1_],Momentum[q2_],Momentum[q3_],Momentum[q4_]] :>
		epsContract[q1/.momRules/.polRules,q2/.momRules/.polRules,
			q3/.momRules/.polRules,q4/.momRules/.polRules];
	res/.momRules/.polRules
	];

(*the abbreviation symbols live in this private context*)
privateSymbol[name_String] := Symbol["EvalFeynCalcME2`Private`"<>name]

abbreviations[e_,head_,name_] := With[{parts=DeleteDuplicates@Cases[e,head,Infinity]},
	AssociationThread[parts,privateSymbol[name<>ToString[#]]&/@Range[Length[parts]]]]

inverse[a_Association] := Association[Reverse/@Normal[a]]

mkME2Function[me2_] :=
Module[{epsRules,spRules,smpRules,powRules,abbreviated,powArgs},
	epsRules = abbreviations[me2,_Eps,"sep"];
	spRules = abbreviations[me2,_Pair,"ssp"];
	smpRules = Association[#->(#/.SMP[x_String]:>privateSymbol[StringReplace[x,"_"->""]])&/@
		DeleteDuplicates@Cases[me2,_SMP,Infinity]];
	abbreviated = me2/.epsRules/.spRules/.smpRules;
	powRules = abbreviations[abbreviated,_Power,"pow"];
	abbreviated = abbreviated/.powRules;
	powArgs = Keys[powRules]/.inverse[spRules]/.inverse[epsRules]/.inverse[smpRules];
	{Function[Evaluate[Join[Values[epsRules],Values[spRules],Values[smpRules],Values[powRules]]],
		Evaluate[abbreviated]],
	 Join[Keys[epsRules],Keys[spRules],Keys[smpRules],powArgs]}
	];

evalME2[{function_Function,args_},momRules_,polRules_,smParams_] :=
	function@@Map[(evalInvariants[#,momRules,polRules]/.smParams)&,args]

(*Scalar product and Levi-Civita contraction (= epsContract) of explicit or symbolic 4-vectors*)
explicitProduct[{a_,b_}] := a . minkowskiMetric . b
explicitProduct[{a_,b_,c_,d_}] := -Det[{a,b,c,d}]

(*me2 is bilinear in eps and epsConj: me2 = c_ab X_a Y_b + d_c Z_c with the scalar products and
  Levi-Civita contractions X_a (Y_b) containing only eps (epsConj) and Z_c containing both. Made once
  per matrix element and parameter set: the momenta of me2, a function of their components giving the
  eps-free invariants, dX_a/deps^mu, dY_b/depsConj^nu and d^2Z_c/(deps^mu depsConj^nu), and a function
  of the invariants giving c_ab and d_c.*)
tensorFunctions[{eps_,epsConj_},{function_,args_},smParams_] :=
tensorFunctions[{eps,epsConj},{function,args},smParams] =
Module[{me2,structs,xs,ys,zs,x,y,z,coefficients,invs,moms,comp,explicit,slotFunction},
	me2 = function@@args;
	structs = DeleteDuplicates@Cases[me2,(Pair|Eps)[q__]/;!FreeQ[{q},eps|epsConj],Infinity];
	xs = Select[structs,FreeQ[#,epsConj]&];
	ys = Select[structs,FreeQ[#,eps]&];
	zs = Complement[structs,xs,ys];
	coefficients = me2/.Join[Thread[xs->Array[x,Length[xs]]],Thread[ys->Array[y,Length[ys]]],
		Thread[zs->Array[z,Length[zs]]]];
	coefficients = {Table[D[coefficients,x[a],y[b]],{a,Length[xs]},{b,Length[ys]}],
		Table[D[coefficients,z[c]],{c,Length[zs]}]}/.smParams;
	invs = DeleteDuplicates@Cases[coefficients,_Pair|_Eps,Infinity];
	moms = Complement[DeleteDuplicates@Cases[me2,Momentum[q_]:>q,Infinity],{eps,epsConj}];
	explicit[e_,subs_] := e/.(Pair|Eps)[q__]:>
		explicitProduct[{q}/.Momentum[v_]:>v/.subs/.(#->Array[comp[#],4]&/@moms)];
	slotFunction[e_,vars_] := Function@@{e/.Thread[vars->Slot/@Range[Length[vars]]]};
	{moms,
	 slotFunction[{
		explicit[invs,{}],
		Table[explicit[xa,{eps->UnitVector[4,mu]}],{xa,xs},{mu,4}],
		Table[explicit[yb,{epsConj->UnitVector[4,nu]}],{yb,ys},{nu,4}],
		Table[explicit[zc,{eps->UnitVector[4,mu],epsConj->UnitVector[4,nu]}],{zc,zs},{mu,4},{nu,4}]},
		Flatten[Array[comp[#],4]&/@moms]],
	 slotFunction[coefficients,invs]}
	];

me2Tensor[{eps_,epsConj_},me2_,momRules_,smParams_] :=
Module[{moms,invFunction,coefficientFunction,invs,dx,dy,dz,c,d},
	{moms,invFunction,coefficientFunction} = tensorFunctions[{eps,epsConj},me2,smParams];
	{invs,dx,dy,dz} = invFunction@@Flatten[moms/.momRules];
	{c,d} = coefficientFunction@@invs;
	Transpose[dx] . c . dy+d . dz
	];

End[]

EndPackage[]
