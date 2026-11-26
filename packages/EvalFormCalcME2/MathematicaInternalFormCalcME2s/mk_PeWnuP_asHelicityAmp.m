(* ::Package:: *)

(*Helicity amplitudes of gamma e- -> W- nu_e gamma.
  Usage: wolframscript -script <this file>*)

Needs["WwpmcHelpers`"];
Needs["FeynArts`"];
Needs["FormCalc`"];

name = "PeWnuP";
process = {V[1],F[2,{1}]}->{V[3],F[1,{1}],V[1]};
masses = {0,ME,MW,0,0};
helicities = Tuples[{{-1,1},{-1,1},{-1,0,1},{-1,1},{-1,1}}];
Get[FileNameJoin[{thisFileDir[],"HelicityAmplitudes.m"}]];
