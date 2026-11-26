(* ::Package:: *)

(*Born matrix elements of nu_e nu_e~ -> W- W+ (3: W-, 4: W+) in nunuWW/ampSquared<pol>.m;
  pol: S summed, U open polarization vector. Usage: wolframscript -script <this file>*)

Needs["WwpmcHelpers`"];
Get[FileNameJoin[{thisFileDir[],"BornME2Generation.m"}]];

amp = squaredAmplitude[{F[1,{1}],-F[1,{1}],V[3],-V[3]}];
wSum = massivePolarizationSum[#1,#2,#3,SMP["m_W"]]&;
Do[
	writeBornME2[amp,me2[[2]],{0,0,SMP["m_W"],SMP["m_W"]},
		FileNameJoin[{thisFileDir[],"nunuWW","ampSquared"<>me2[[1]]<>".m"}]],
	{me2,{{"SSSU",{{{3},wSum}}},{"SSUS",{{{4},wSum}}},{"SSSS",{{{3,4},wSum}}}}}];
