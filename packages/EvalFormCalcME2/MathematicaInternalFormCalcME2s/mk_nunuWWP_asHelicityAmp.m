(* ::Package:: *)

(*Helicity amplitudes of nu_e nu_e~ -> W- W+ gamma.
  Usage: wolframscript -script <this file>*)

Needs["WwpmcHelpers`"];
Needs["FeynArts`"];
Needs["FormCalc`"];

name = "nunuWWP";
process = {F[1,{1}],-F[1,{1}]}->{V[3],-V[3],V[1]};
masses = {0,0,MW,MW,0};
helicities = Tuples[{{-1,1},{-1,1},{-1,0,1},{-1,0,1},{-1,1}}];
Get[FileNameJoin[{thisFileDir[],"HelicityAmplitudes.m"}]];
