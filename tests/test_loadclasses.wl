(* ::Package:: *)
(* ============================================================
   tests/test_loadclasses.wl -- loading a subset of classes.

   Run:  WolframKernel -script tests/test_loadclasses.wl
   Exit code 1 on any FAIL. Needs its own kernel: loadClasses acts at load.

   loadClasses = {class} must give a usable likelihood although a block
   of that class measures an observable defined in another class (the
   loader loads it, with a NOTE), and that likelihood must equal the one
   from a full load. No shipped class does this: a temporary copy of
   code/ (outside the project, deleted afterwards) adds a class XFixture
   whose blocks measure AtauLR of ZandWpole_ee in BOTH eras.
   ============================================================ *)
CheckAbort[
root = ParentDirectory[DirectoryName[$InputFileName]];
SetDirectory[root];
fails = 0; count = 0;
report[name_, ok_] := (count++; If[!TrueQ[ok], fails++];
  Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name]);
SetAttributes[run, HoldFirst];
run[expr_] := Module[{res, out},
  {res, out} = Reap[CheckAbort[Block[{Print = Sow[StringJoin[ToString /@ {##}]] &}, expr], $Aborted]];
  {res, Flatten[out]}];
build[blocks_] := BuildLikelihood["fx", blocks, "BuildPullTable" -> False];
(* the checks of this file take "EFTtruncation" -> "Quadratic", set as the default after every load below (the default
   of Maeli is "Linear"; a load of Maeli.m resets it) *)
quadDefault[] := Quiet[(SetOptions[BuildLikelihood, "EFTtruncation" -> "Quadratic"]; SetOptions[SingleOperatorBounds, "Details" -> True])];

loadClasses = All;
r = run[Get["Maeli.m"]]; quadDefault[];
report["full load completes, needs no cross-class NOTE",
  r[[1]] =!= $Aborted && r[[1]] =!= $Failed && NoneTrue[r[[2]], StringContainsQ[#, "NOTE: loadClasses"] &]];

(* ParametricSM needs the tables in code/SMPredictions/: with them it builds, without them it is an ERROR. Every copy
   includes them, so their absence is a FAIL here: the checks below that need them would
   otherwise vanish without a trace (11 of 22 in a copy without the folder). *)
buildP[blocks_, o___] := BuildLikelihood["p", blocks, "BuildPullTable" -> False, o];
report["the parametric SM tables are loaded (code/SMPredictions/)", AssociationQ[SMShiftTable]];
If[AssociationQ[SMShiftTable],
  r = run[buildP[GetObservables["Current", "ZandWpole_ee"], "ParametricSM" -> True]];
  report["ParametricSM -> True builds when the tables are loaded",
    MatchQ[r[[1]], _LikelihoodObject] && MemberQ[r[[1]]["Variables"], SMP["dmt"]]]];
r = run[Block[{SMShiftTable}, buildP[GetObservables["Current", "ZandWpole_ee"], "ParametricSM" -> True]]];
report["ParametricSM without its tables -> ERROR (no silent fallback)",
  r[[1]] === $Aborted && AnyTrue[r[[2]], StringContainsQ[#, "ERROR"] && StringContainsQ[#, "ParametricSM"] &]];
r = run[buildP[GetObservables["Current", "ZandWpole_ee"], "ParametricSM" -> "Linaer"]];
report["a mistyped ParametricSM value -> ERROR (no fallback to False)",
  r[[1]] === $Aborted && AnyTrue[r[[2]], StringContainsQ[#, "ERROR"] && StringContainsQ[#, "ParametricSM must be"] &]];
(* the prior sets on the SM inputs: absolute 1-sigma values, in
   GeV for the masses; alpha(mZ^2) relative. They hold no determination that
   is also a block of the registry (threshold scan, on-peak alpha). *)
If[AssociationQ[SMShiftTable],
  absPrior[set_] := Values[set] Values[SMInputsPDG2025];
  near[a_, b_] := Max[Abs[a/b - 1]] < 10^-12;
  report["SMInputPriorsFCCee = {0.1 MeV, 250 MeV, 3.95 MeV, 1e-4, 3e-5 relative}",
    Keys[SMInputPriorsFCCee] === SMInputShifts && $ParametricSMInputs === SMInputShifts && Length[SMInputShifts] === 5 &&
    near[Most[absPrior[SMInputPriorsFCCee]], {0.0001, 0.250, 0.00395, 0.0001}] &&
    Last[Values[SMInputPriorsFCCee]] === 3.*^-5];
  report["SMInputPriorsPDG2025 = SMInputErrorsPDG2025 / SMInputsPDG2025 = {2 MeV, 610 MeV, 110 MeV, 9e-4, 8.2e-7}",
    near[absPrior[SMInputPriorsPDG2025], Values[SMInputErrorsPDG2025]] &&
    near[Values[SMInputErrorsPDG2025], {0.002, 0.61, 0.11, 0.0009, 8.2*^-7}]];
  report["the names of the prior sets in earlier versions are not defined",
    AllTrue[{"EWPOSMPriorsPDG2025", "EWPOSMPriorsFCCee", "EWPOSMPriorsFCCeeDescoped",
       "EWPOSMInputsPDG2025", "EWPOSMInputErrorsPDG2025"}, ToExpression[#, InputForm, OwnValues] === {} &]]];
(* replay: rebuilding the pull table must use the mode of the chi^2, or stop
   (never fall back to ParametricSM -> False) *)
If[AssociationQ[SMShiftTable],
  lazyP = run[buildP[GetObservables["Current", "ZandWpole_ee"], "ParametricSM" -> True]][[1]];
  r = run[BuildPullTable[lazyP]];
  report["BuildPullTable replays ParametricSM: the pull rows depend on the input shifts",
    MatchQ[r[[1]], _LikelihoodObject] && !FreeQ[r[[1]]["PullTable"][[All, 3]], SMP["dmt"]]];
  r = run[Block[{SMShiftTable}, BuildPullTable[lazyP]]];
  report["BuildPullTable without the tables -> ERROR (no pull table with the layer off)",
    r[[1]] === $Aborted && AnyTrue[r[[2]], StringContainsQ[#, "ERROR: BuildPullTable"] && StringContainsQ[#, "tables"] &]];
  badP = LikelihoodObject[Append[First[lazyP], "Options" -> Append[lazyP["Options"], "ParametricSM" -> "Linaer"]]];
  r = run[BuildPullTable[badP]];
  report["BuildPullTable on an object stamped with an invalid mode -> ERROR",
    r[[1]] === $Aborted && AnyTrue[r[[2]], StringContainsQ[#, "ERROR: BuildPullTable"] && StringContainsQ[#, "not a valid mode"] &]];
  (* both inputs built first (with the tables), then merged with the tables hidden: the merge either leaves the pull rows
     out or, when asked to make them, stops; it never makes them with the layer off *)
  lazyQ = run[buildP[GetObservables["Future", "ZandWpole_ee", All, "Z3-FCCee1"], "ParametricSM" -> True]][[1]];
  r = run[Block[{SMShiftTable}, MergeLikelihoods[{lazyP, lazyQ}, "Verbose" -> False]]];
  r2 = run[Block[{SMShiftTable}, MergeLikelihoods[{lazyP, lazyQ}, "Verbose" -> False, "BuildPullTable" -> True]]];
  report["MergeLikelihoods of such likelihoods without the tables does not return a table with the layer off",
    MatchQ[lazyQ, _LikelihoodObject] && MatchQ[r[[1]], _LikelihoodObject] && MissingQ[r[[1]]["PullTable"]] &&
    r2[[1]] === $Aborted && AnyTrue[r2[[2]], StringContainsQ[#, "ERROR"] && StringContainsQ[#, "tables"] &]]];
(* AddPriors: user-defined rules; an invalid rule is an ERROR *)
lik0 = run[buildP[GetObservables["Current", "ZandWpole_ee"]]][[1]];
r = run[AddPriors[lik0, {CHD -> 0.5, CHWB -> {0.1, 0.2}}]];
report["AddPriors: user-defined priors on Wilson coefficients add ((c - mu)/sigma)^2",
  MatchQ[r[[1]], _LikelihoodObject] &&
  Chop[Expand[r[[1]]["Chi2"] - lik0["Chi2"] - (CHD/0.5)^2 - ((CHWB - 0.1)/0.2)^2], 10^-9] === 0];
report["AddPriors: an invalid rule -> ERROR (sigma <= 0; not a coefficient; complex mean or width; one bad rule among good ones)",
  AllTrue[{{CHD -> -1.}, {"CHD" -> 0.5}, {CHD -> {I, 0.5}}, {CHD -> 0.5 I}, {CHD -> 0.5, CHWB -> {0.1, 0.}}},
    With[{x = run[AddPriors[lik0, #]]}, x[[1]] === $Aborted && AnyTrue[x[[2]], StringContainsQ[#, "ERROR: AddPriors"] &]] &]];
If[AssociationQ[SMShiftTable],
  likP0 = run[buildP[GetObservables["Current", "ZandWpole_ee"], "ParametricSM" -> True]][[1]];
  r = run[AddPriors[likP0, Append[SMInputPriorsFCCee, SMP["dalphaMZ"] -> 1.*^-5]]];
  report["AddPriors: a ready-made set with one entry replaced by the user",
    MatchQ[r[[1]], _LikelihoodObject] &&
    Lookup[Association[r[[1]]["Options"]["Priors"]], SMP["dalphaMZ"]] === {0, 1.*^-5} &&
    Lookup[Association[r[[1]]["Options"]["Priors"]], SMP["dmt"]] === {0, SMInputPriorsFCCee[SMP["dmt"]]}];
  r = run[AddPriors[likP0, {SMP["dmT"] -> 0.001}]];
  report["AddPriors: a mistyped input shift (SMP[\"dmT\"]) -> ERROR",
    r[[1]] === $Aborted && AnyTrue[r[[2]], StringContainsQ[#, "ERROR: AddPriors"] &]]];
(* a class whose blocks measure an observable of another class, in BOTH eras (no shipped block does this): fixture in
   a temporary copy, class XFixture with the blocks "Atau_fixture_LEP" (Current) and "Atau_fixture_FCCee1" (Future),
   both measuring AtauLR of ZandWpole_ee *)
tmp = FileNameJoin[{$TemporaryDirectory, "globallik_test_loadclasses_" <> ToString[$ProcessID]}];
Quiet[DeleteDirectory[tmp, DeleteContents -> True]];
CreateDirectory[tmp];
CopyDirectory[FileNameJoin[{root, "code"}], FileNameJoin[{tmp, "code"}]];
CopyFile[FileNameJoin[{root, "Maeli.m"}], FileNameJoin[{tmp, "Maeli.m"}]];
(* the copy has no parametric SM tables: a load of it must clear tables
   left in the kernel by an earlier load of an installation that has them *)
Quiet[DeleteDirectory[FileNameJoin[{tmp, "code", "SMPredictions"}], DeleteContents -> True]];
SMShiftTable = <|"stale" -> <|"Linear" -> {0}|>|>;
(* the folder is made first: Export does not create it in older versions of Mathematica *)
CreateDirectory[FileNameJoin[{tmp, "code", "Datasets", #, "XFixture"}]] & /@ {"Current", "Future"};
fixtureBlock[era_, name_, expt_] := Export[FileNameJoin[{tmp, "code", "Datasets", era, "XFixture", "fixture.m"}],
  "AppendTo[DatasetSingletons, <|\"Era\" -> \"" <> era <> "\", \"Class\" -> \"XFixture\", " <>
  "\"Subclass\" -> \"Z_pole\", \"Subclasses\" -> {\"Z_pole\"}, \"Name\" -> \"" <> name <> "\", " <>
  "\"Observables\" -> {\"AtauLR\"}, \"Experiment\" -> \"" <> expt <> "\"|>];", "Text"];
fixtureBlock["Current", "Atau_fixture_LEP", "LEP"];
fixtureBlock["Future", "Atau_fixture_FCCee1", "FCCee1"];
fixture[classes_] := Module[{r},
  loadClasses = classes;
  r = run[Get[FileNameJoin[{tmp, "Maeli.m"}]]]; quadDefault[];
  If[r[[1]] === $Aborted || r[[1]] === $Failed, $Aborted,
    {ObsRegistry["AtauLR"],
     (* the two eras built apart *)
     run[build[GetObservables["Current", "XFixture"]]][[1]],
     run[build[GetObservables["Future", "XFixture"]]][[1]],
     r[[2]], KeyExistsQ[ObsDisplayNames, "AtauLR"]}]];
fxSub = fixture[{"XFixture"}];
report["class-only load completes and NOTEs the cross-class observable AtauLR",
  fxSub =!= $Aborted && AnyTrue[fxSub[[4]], StringContainsQ[#, "NOTE: loadClasses"] && StringContainsQ[#, "AtauLR"] &]];
report["... and keeps its display name", fxSub =!= $Aborted && fxSub[[5]]];
report["class-only likelihoods build (Current, Future)", fxSub =!= $Aborted && FreeQ[fxSub[[{2, 3}]], $Aborted]];
report["a load clears parametric SM tables left by an earlier load",
  !AssociationQ[SMShiftTable] &&
  With[{r = run[buildP[GetObservables["Current", "XFixture"], "ParametricSM" -> True]]},
    r[[1]] === $Aborted && AnyTrue[r[[2]], StringContainsQ[#, "ERROR"] && StringContainsQ[#, "ParametricSM"] &]]];
fxFull = fixture[All];
(* a Mathematica older than 12.1: Maeli loads with a NOTE; none from 12.1 on ($VersionNumber is locked: a copy of Maeli.m
   with the number written in) *)
oldNote = Table[
  Export[FileNameJoin[{tmp, "Maeli_v.m"}], StringReplace[ReadString["Maeli.m"], "$VersionNumber" -> v], "Text"];
  With[{r = run[Get[FileNameJoin[{tmp, "Maeli_v.m"}]]]}, r[[1]] =!= $Aborted && StringContainsQ[ToString[r[[2]]], "12.1 or later"]], {v, {"12.0", "12.1"}}];
DeleteDirectory[tmp, DeleteContents -> True];
report["a version before 12.1 loads with a NOTE, 12.1 without", oldNote === {True, False}];
report["full load of the copy needs no cross-class NOTE",
  fxFull =!= $Aborted && NoneTrue[fxFull[[4]], StringContainsQ[#, "NOTE: loadClasses"] &]];
report["a dependency needed in both eras loads both (fixture): registry entry and likelihoods == full load",
  FreeQ[{fxSub, fxFull}, $Aborted] && fxSub[[1]] === fxFull[[1]] &&
  KeyExistsQ[fxSub[[1]]["Measurements"], "FCCee1"] &&
  And @@ Table[fxSub[[k]]["Chi2"] === fxFull[[k]]["Chi2"] && fxSub[[k]]["Variables"] === fxFull[[k]]["Variables"], {k, 2, 3}]];

(* a name given twice in loadEras or loadClasses counts once *)
loadEras = {"Current", "Current"}; loadClasses = {"Top_LHC", "Top_LHC"};
r = run[Get["Maeli.m"]]; quadDefault[];
report["loadEras / loadClasses with a name twice: every block once",
  r[[1]] =!= $Aborted && With[{g = GetObservables["Current", "Top_LHC"]}, Length[g] > 0 && DuplicateFreeQ[g]] &&
  loadEras === {"Current"} && loadClasses === {"Top_LHC"}];
loadEras = {"Current", "Future"}; loadClasses = All;

Print["\ntest_loadclasses: ", count - fails, " PASS, ", fails, " FAIL"];
Exit[If[fails === 0, 0, 1]],
Print["\ntest_loadclasses: ABORTED -- an unexpected abort."]; Exit[1]];
