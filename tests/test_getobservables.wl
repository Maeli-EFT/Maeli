(* ::Package:: *)
(* ============================================================
   tests/test_getobservables.wl -- GetObservables / PrintObservables
   against a direct selection of the blocks, plus their errors and notes.

   Run:  WolframKernel -script tests/test_getobservables.wl
   Exit code 1 on any FAIL.

   GetObservables must return EXACTLY what a direct selection by the keys
   of the blocks returns (the legacy selections defined below; same
   blocks, same order) for every era / class / subclass / block /
   observable and all four future pole scenarios, except one intended
   difference, tested explicitly:
     (a) subclass "WW" / "WZ" also returns the mixed ATLASLUMI13 block.
   ============================================================ *)
(* The whole run sits in one CheckAbort: -script exits 0 after an Abort[],
   so an unexpected abort anywhere must turn into exit code 1 explicitly. *)
fails = 0; count = 0;   (* before the load: the abort message below prints them *)
CheckAbort[
root = ParentDirectory[DirectoryName[$InputFileName]];
SetDirectory[root];
Block[{Print}, Get["Maeli.m"]];
(* the numbers pinned in this file are those of "EFTtruncation" -> "Quadratic", set as the default here (the default of
   Maeli is "Linear"; a load of Maeli.m resets it) *)
SetOptions[BuildLikelihood, "EFTtruncation" -> "Quadratic"];

report[name_, ok_, info___] := (count++; If[!TrueQ[ok], fails++];
  If[!TrueQ[ok] || $verbose, Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name, If[TrueQ[ok], "", {"   ", info}]]]);
$verbose = True;
(* evaluate, capturing printed lines; aborts -> $Aborted *)
SetAttributes[run, HoldFirst];
run[expr_] := Module[{res, out},
  {res, out} = Reap[CheckAbort[Block[{Print = Sow[StringJoin[ToString /@ {##}]] &}, expr], $Aborted]];
  {res, Flatten[out]}];
printed[r_, prefix_] := Select[r[[2]], StringStartsQ[#, prefix] &];
stops[r_, needle_] := r[[1]] === $Aborted && AnyTrue[printed[r, "ERROR"], StringContainsQ[#, needle] &];

scen = <|"FCCee0" -> {"FCCee", "S0"}, "FCCee1" -> {"FCCee", "S1"}, "FCCee2" -> {"FCCee", "S2"},
         "FCCee3" -> {"FCCee", "S3"}|>;
opts[s_] := Sequence[Collider -> scen[s][[1]], EWPOTheory -> scen[s][[2]]];
new[args__, s_String] := run[GetObservables[args, opts[s]]][[1]];
(* the selections of the older selectors, which were removed, written out here: the reference of the equivalence
   checks below *)
toL[x_String] := {x}; toL[x_List] := x;
legacyAll[era_, s_] := Select[unfilteredBlocks[], MemberQ[toL[era], #["Era"]] && scenarioOK[#, s] &];
legacyClass[era_, c_, s_] := Select[unfilteredBlocks[], MemberQ[toL[era], #["Era"]] && MemberQ[toL[c], #["Class"]] && scenarioOK[#, s] &];
legacySub[era_, c_, sub_, s_] := Select[unfilteredBlocks[],
  MemberQ[toL[era], #["Era"]] && MemberQ[toL[c], #["Class"]] && MemberQ[toL[sub], #["Subclass"]] && scenarioOK[#, s] &];
legacyBlock[name_String] := SelectFirst[unfilteredBlocks[], #["Name"] === name &, Missing["NotFound"]];
legacyIsoAll[o_] := isolatedBlock[#, o] & /@ Select[unfilteredBlocks[], MemberQ[#["Observables"], o] &];
legacyIso[era_, o_, s_] := Select[legacyIsoAll[o], MemberQ[toL[era], #["Era"]] && scenarioOK[#, s] &];

all = unfilteredBlocks[];
(* A copy with development-only data also holds classes that this release does not
   include (Diboson_LHC, the ttV subclass of Top_LHC): the checks that need them run
   only there (devOnly) and are counted as skipped otherwise. The kind of copy
   comes from its layout (a copy with development-only data has an export folder), not
   from what loaded; the class inventory is checked against it. *)
dev = DirectoryQ[FileNameJoin[{root, "export"}]];
report["class inventory matches the copy (" <> If[dev, "with development-only data", "of this release"] <> ")",
  With[{cl = Union[#["Class"] & /@ all], pub = {"AbovePole_ee", "Higgs_LHC", "Top_LHC", "ZandWpole_ee"}},
    If[dev, SubsetQ[cl, Join[pub, {"Diboson_LHC"}]], cl === pub] &&
    (dev || Union[#["Subclass"] & /@ Select[all, #["Class"] === "AbovePole_ee" &]] === Union[{"difermion", "eeWW", "Higgs", "tt_threshold", "W_branching"}])]];   (* Higgs = the FCC-ee Z H block *)
skipped = 0;
SetAttributes[devOnly, HoldAll];
devOnly[expr_] := If[dev, expr, skipped++];
mixedQ[b_, sub_] := b["Subclass"] =!= sub && MemberQ[Lookup[b, "Subclasses", {}], sub];
(* legacy result adjusted by the intended difference, in registry order *)
expected[old_, extraQ_, s_] := Select[all, MemberQ[old, #] || extraQ[#] &];

nExtra = 0; nMissing = 0;
$verbose = False;
Do[
  Module[{oldE = legacyAll[era, s], newE = new[era, s]},
    report["era " <> era <> " " <> s, newE === expected[oldE, False &, s]];
    nMissing += Length[Complement[oldE, newE]];
    Do[
      Module[{oldC = legacyClass[era, c, s], newC = new[era, c, s]},
        report["class " <> era <> "/" <> c <> " " <> s, newC === expected[oldC, False &, s]];
        Do[
          Module[{oldS = legacySub[era, c, sub, s], newS = new[era, c, sub, s],
                  extraQ = (#["Era"] === era && #["Class"] === c && mixedQ[#, sub] && scenarioOK[#, s]) &},
            nExtra += Length[Complement[newS, oldS]];
            report["subclass " <> era <> "/" <> c <> "/" <> sub <> " " <> s,
              newS === expected[oldS, extraQ, s], Complement[newS, oldS]]],
          {sub, Union[#["Subclass"] & /@ Select[all, #["Class"] === c &]]}]],
      {c, Union[#["Class"] & /@ all]}]],
  {era, {"Current", "Future"}}, {s, Keys[scen]}];
$verbose = True;
report["legacy equivalence: era / class / subclass selections (" <> ToString[count] <> " checks so far)", fails === 0];
devOnly[report["intended difference (a) occurs: mixed block added to WW/WZ", nExtra > 0, nExtra]];
report["nothing missing against the legacy selection", nMissing === 0, nMissing];

(* block level: every block, with the options of its own scenario *)
blockOK = AllTrue[DeleteDuplicatesBy[all, #["Name"] &],
  Function[b, Module[{s = If[KeyExistsQ[scen, b["Experiment"]], b["Experiment"], "FCCee1"]},
    new[All, All, All, b["Name"], s] === {legacyBlock[b["Name"]]}]]];
report["legacy equivalence: every block by name == the block of that name", blockOK];

(* observable level vs the isolated blocks of the reference above (legacyIso) *)
inTree = Union @@ (#["Observables"] & /@ all);
isoFails = {};
Do[
  Module[{old = run[legacyIso[era, o, s]][[1]], got},
    got = new[era, All, All, All, o, s];
    If[got =!= old, AppendTo[isoFails, {era, o, s}]]],
  {era, {"Current", "Future"}}, {o, inTree}, {s, Keys[scen]}];
report["legacy equivalence: observable level == the old isolation (" <>
  ToString[2 Length[inTree] Length[scen]] <> " calls)", isoFails === {}, Take[isoFails, UpTo[5]]];
report["isolated blocks give the same chi2 as the old isolation",
  Module[{a = run[GetObservables["Current", "ZandWpole_ee", All, All, "Rb"]][[1]], b = legacyIso["Current", "Rb", "FCCee1"]},
    Block[{Print}, BuildLikelihood["a", a, "BuildPullTable" -> False]["Chi2"] ===
                   BuildLikelihood["b", b, "BuildPullTable" -> False]["Chi2"]]]];

(* the isolation warning fires exactly for observables of correlated blocks *)
corrQ[b_] := Length[b["Observables"]] > 1 && (KeyExistsQ[b, "CorrMat"] || KeyExistsQ[b, "SharedSys"]);
warnBad = {}; nWarnBlocks = 0;
Do[
  Module[{s = If[KeyExistsQ[scen, b["Experiment"]], b["Experiment"], "FCCee1"], r},
    If[corrQ[b], nWarnBlocks++];
    Do[r = run[GetObservables[b["Era"], All, All, b["Name"], o, opts[s]]];
       If[r[[1]] === $Aborted || (printed[r, "WARNING: GetObservables -- isolated"] =!= {}) =!= corrQ[b],
         AppendTo[warnBad, {b["Name"], o}]],
       {o, b["Observables"]}]],
  {b, DeleteDuplicatesBy[all, #["Name"] &]}];
report["isolation warning iff the block correlates several observables (" <>
  ToString[nWarnBlocks] <> " such blocks)", warnBad === {} && nWarnBlocks === If[dev, 50, 49],   (* 32 of them the FCC-ee and 5 the LEP2 e+e- -> f fbar group blocks *)
  Take[warnBad, UpTo[5]]];

(* PrintDatasetSummary and the mixed-block note *)
devOnly[
r = run[GetObservables["Current", "Diboson_LHC", "WW"]];
report["WW returns the mixed ATLASLUMI13 whole, with a note",
  (#["Name"] & /@ r[[1]]) === {"ATLASLUMI13"} &&
  AnyTrue[printed[r, "NOTE"], StringContainsQ[#, "ATLAS_WZ_13TeV_2016_mTWZ"] &]];
r = run[GetObservables["Current", "Diboson_LHC", {"WW", "WZ"}]];
report["WW + WZ: each block once", Sort[#["Name"] & /@ r[[1]]] === {"ATLASLUMI13", "CMS_WZ_13TeV_2022_pTZ"}];
r = run[GetObservables["Current", "Diboson_LHC", "mixed"]];
report["subclass label mixed still works, no note", (#["Name"] & /@ r[[1]]) === {"ATLASLUMI13"} && printed[r, "NOTE"] === {}]];

(* collider *)
report["a Collider other than \"FCCee\" -> ERROR",
  stops[run[GetObservables["Future", Collider -> "CEPC"]], "the only value is \"FCCee\""]];
report["Collider -> \"FCCee\" = the default", GetObservables["Future", Collider -> "FCCee"] === GetObservables["Future"]];
report["defaults = legacy FCCee1 selection", GetObservables["Future"] === legacyAll["Future", "FCCee1"]];

(* errors *)
report["unknown class -> ERROR + did you mean", stops[run[GetObservables["Current", "Top_LH"]], "did you mean \"Top_LHC\""]];
report["unknown subclass under a class -> ERROR", stops[run[GetObservables["Current", "Top_LHC", "WW"]], "unknown subclass"]];
report["unknown block -> ERROR", stops[run[GetObservables["Current", All, All, "Z1-LEPP"]], "did you mean \"Z1-LEP\""]];
report["unknown observable -> ERROR", stops[run[GetObservables["Current", All, All, All, "Rbb"]], "did you mean \"Rb\""]];
report["unknown era -> ERROR", stops[run[GetObservables["current"]], "did you mean \"Current\""]];
report["quoted \"All\" -> hint", stops[run[GetObservables["Current", "All"]], "use the symbol All"]];
report["a list of colliders -> ERROR", stops[run[GetObservables["Future", Collider -> {"FCCee", "FCCee"}]], "the only value is \"FCCee\""]];
report["bad EWPOTheory -> ERROR", stops[run[GetObservables["Future", EWPOTheory -> "Optimistic"]], "EWPOTheory"]];
report["a scenario name other than S0..S3 -> ERROR naming S0..S3",
  AllTrue[{"Conservative", "Aggressive", "ExpOnly"},
    stops[run[GetObservables["Future", EWPOTheory -> #]], "\"S0\" (conservative"] &]];
report["option typo -> ERROR", stops[run[GetObservables["Future", Colider -> "FCCee"]], "did you mean \"Collider\""]];
report["legacy Scenario is not a GetObservables option -> ERROR", stops[run[GetObservables["Future", Scenario -> "FCCee2"]], "unknown option"]];
report["no arguments -> usage ERROR", stops[run[GetObservables[]], "expected GetObservables"]];
report["non-string level -> usage ERROR", stops[run[GetObservables["Current", 3]], "expected GetObservables"]];
report["named block of another scenario -> ERROR naming the option",
  stops[run[GetObservables["Future", All, All, "Z1-FCCee2"]], "set that option"]];
report["... and found with its option", (#["Name"] & /@ GetObservables["Future", All, All, "Z1-FCCee2",
  EWPOTheory -> "S2"]) === {"Z1-FCCee2"}];

(* valid but empty -> {} + a NOTE naming the cause *)
r = run[GetObservables["Current", All, All, All, "Rs"]];
report["empty (other era) -> {} + NOTE", r[[1]] === {} && AnyTrue[printed[r, "NOTE"], StringContainsQ[#, "only in era(s) Future"] &]];
r = run[GetObservables["Future", All, All, All, "Zpole_Rel_angular_ratios"]];
report["empty (theory scenario: the angular ratios are in S3 only) -> {} + NOTE",
  r[[1]] === {} && AnyTrue[printed[r, "NOTE"], StringContainsQ[#, "EWPOTheory -> \"S1\" exclude them"] &]];

(* levels: lists, All in the middle, option strings *)
report["lists at every level", Length[GetObservables[{"Current", "Future"}, {"Top_LHC"}, {"tt"}]] === 6];
report["All in the middle", run[GetObservables["Current", All, "tt"]][[1]] === run[GetObservables["Current", "Top_LHC", "tt"]][[1]]];
report["option names as Strings", GetObservables["Future", "EWPOTheory" -> "S2"] === run[GetObservables["Future", EWPOTheory -> "S2"]][[1]] &&
  GetObservables["Future", "Collider" -> "FCCee"] === GetObservables["Future"]];

(* an empty list at any level selects nothing ({} + NOTE), never All (it is
   not an empty option list); repeated names count once *)
emptyArgs = {{{}}, {"Current", {}}, {"Current", "Top_LHC", {}}, {"Current", All, All, {}},
             {"Current", All, All, "Z2-LEP", {}}};
report["empty list at each level -> {} + NOTE (never All)",
  AllTrue[emptyArgs, With[{r = run[GetObservables @@ #]}, r[[1]] === {} &&
    AnyTrue[printed[r, "NOTE"], StringContainsQ[#, "list is empty"] &]] &]];
report["a computed list that came out empty -> {}",
  run[GetObservables["Current", "Top_LHC", Select[{"tt", "ttV"}, StringStartsQ[#, "x"] &]]][[1]] === {}];
report["empty list + options -> {}", run[GetObservables["Future", {}, EWPOTheory -> "S2"]][[1]] === {}];
report["nested empty list {{}} -> usage ERROR (not an empty option list = All)",
  stops[run[GetObservables["Current", {{}}]], "expected GetObservables"] &&
  stops[run[GetObservables["Current", All, All, "Z2-LEP", {{}}]], "expected GetObservables"] &&
  stops[run[GetObservables["Current", {{}, {}}]], "expected GetObservables"]];
report["{} after an option -> usage ERROR",
  stops[run[GetObservables["Current", "Top_LHC", EWPOTheory -> "S2", {}]], "expected GetObservables"]];
report["options given as a list still work",
  GetObservables["Future", "ZandWpole_ee", {Collider -> "FCCee", EWPOTheory -> "S2"}] === DatasetRegistry["FCCee2"]];
report["repeated names count once (every level)",
  GetObservables[{"Current", "Current"}, {"Top_LHC", "Top_LHC"}, {"tt", "tt"}] === GetObservables["Current", "Top_LHC", "tt"] &&
  (#["Name"] & /@ run[GetObservables["Current", All, All, All, {"Rb", "Rb"}]][[1]]) === {"Rb@LEP_isolated"}];

(* the stored pole bundles == GetObservables selections of the e+e- class *)
report["DatasetRegistry[\"LEP\"] == GetObservables[Current, ZandWpole_ee]", DatasetRegistry["LEP"] === GetObservables["Current", "ZandWpole_ee"]];
report["the four future bundles == GetObservables[Future, ZandWpole_ee, EWPOTheory]",
  AllTrue[Keys[scen], DatasetRegistry[#] === GetObservables["Future", "ZandWpole_ee", opts[#]] &]];
(* the removed selectors and presets: each an ERROR naming its GetObservables call *)
report["the removed selectors and presets stop with an ERROR naming the replacement",
  stops[run[ObservablesAll["Current"]], "GetObservables[era]"] && stops[run[ObservableClass["Current", "Top_LHC"]], "GetObservables[era, class]"] &&
  stops[run[ObservableSubClass["Current", "Top_LHC", "tt"]], "GetObservables[era, class, subclass]"] &&
  stops[run[ObservableBlock["Z1-LEP"]], "GetObservables[All, All, All, block]"] &&
  stops[run[IsolateObservable["MW", "LEP"]], "\"Experiment\""] && stops[run[printObservables["Current"]], "PrintObservables"] &&
  stops[run[DatasetLEP], "GetObservables[\"Current\", \"ZandWpole_ee\"]"] &&
  stops[run[DatasetFCCee2], "EWPOTheory -> \"S2\""]];
report["\"Experiment\": one experiment of an observable measured by several; an unknown name is an ERROR",
  (Lookup[run[GetObservables["Current", All, All, All, "AeLR", "Experiment" -> "SLD"]][[1]], "Experiment"]) === {"SLD"} &&
  (Lookup[run[GetObservables["Current", All, All, All, "AtauLR", "Experiment" -> {"SLD"}]][[1]], "Experiment"]) === {"SLD"} &&
  stops[run[GetObservables["Current", "Experiment" -> "SDL"]], "did you mean \"SLD\""] &&
  stops[run[GetObservables["Current", "Experiment" -> 3]], "\"Experiment\" -> 3"]];

report["ZandWpole_ee holds e+e- data only (no CMS experiment)",
  NoneTrue[GetObservables[All, "ZandWpole_ee", EWPOTheory -> "S0"], StringStartsQ[#["Experiment"], "CMS"] &]];

(* SMPrediction: the SM baseline a build uses, one value per bin *)
mtt = "CMS_tt_13TeV_137ifb_Mtt";
report["SMPrediction: one-bin observable", SMPrediction["GamZ"] === {2.4942}];
report["SMPrediction: binned observable, one value per bin",
  SMPrediction[mtt] === ObsRegistry[mtt]["SMValue"]["best"] && Length[SMPrediction[mtt]] === ObsRegistry[mtt]["NBins"]];
(* chi2 at the SM point when the data are replaced by SMPrediction[mtt, dataOpts], built with buildOpts *)
(* BuildLikelihood holds its options: inject the values with With *)
smChi2[dataOpts_List, buildOpts_List] := Module[{lik},
  With[{data = SMPrediction[mtt, Sequence @@ dataOpts], o = buildOpts},
    lik = Block[{Print}, BuildLikelihood["t", GetObservables["Current", "Top_LHC", "tt", mtt],
      "BuildPullTable" -> False, o,
      "DataOverrides" -> {{mtt, "Measurements", "CMS_13TeV", "Central"} -> data}]]];
  lik["Chi2"] /. Thread[lik["Variables"] -> 0]];
report["SMPrediction = the build's SM baseline for the same options (chi2(SM) = 0)",
  AllTrue[{{}, {"SMPredictions" -> "OrderMatched"}, {"SMPredictions" -> "OrderMatched", "PertOrder" -> "LO"}},
    smChi2[#, #] == 0 &] &&
  smChi2[{}, {"SMPredictions" -> "OrderMatched", "PertOrder" -> "LO"}] > 1];
report["SMPrediction ignores the parametric-SM layer, even inside a parametric build",
  Block[{$ParametricSM = "Linear"}, SMPrediction["GamZ"]] === {2.4942}];
report["SMPrediction errors: unknown observable, option or value; bad call",
  stops[run[SMPrediction["GamZZ"]], "did you mean \"GamZ\""] &&
  stops[run[SMPrediction["GamZ", "PertOder" -> "LO"]], "did you mean \"PertOrder\""] &&
  stops[run[SMPrediction["GamZ", "PertOrder" -> "NNLO"]], "\"PertOrder\" -> \"NLO\" | \"LO\""] &&
  stops[run[SMPrediction[GamZ]], "expected SMPrediction"]];

(* future scenarios are alternatives: one observable under several of them is refused *)
bl[x_] := BuildLikelihood["t", x, "BuildPullTable" -> False, "Verbose" -> False];
report["BuildLikelihood refuses one observable under several future scenarios",
  stops[run[bl[legacyIsoAll["GamZ"]]], "more than one future scenario (GamZ: FCCee0"] &&
  stops[run[bl[Join[DatasetRegistry["FCCee1"], DatasetRegistry["FCCee2"]]]], "18 observable(s)"]];
report["... but allows one scenario, and Current data with one Future scenario, silently",
  With[{a = run[bl[DatasetRegistry["FCCee1"]]], b = run[bl[Join[DatasetRegistry["LEP"], DatasetRegistry["FCCee1"]]]]},
    a[[1]] =!= $Aborted && b[[1]] =!= $Aborted && printed[a, "NOTE"] === {} && printed[b, "NOTE"] === {} &&
    printed[a, "ERROR"] === {} && printed[b, "ERROR"] === {}]];
report["MergeLikelihoods refuses the same across its inputs",
  stops[run[MergeLikelihoods[{bl[DatasetRegistry["FCCee0"]], bl[DatasetRegistry["FCCee3"]]}, "Verbose" -> False]],
    "MergeLikelihoods -- 18 observable(s)"]];
report["different observables under different scenarios build, with a NOTE",
  With[{r = run[bl[Join[GetObservables["Future", "ZandWpole_ee", EWPOTheory -> "S0"],
        GetObservables["Future", "AbovePole_ee", "tt_threshold", EWPOTheory -> "S2"]]]]},
    MatchQ[r[[1]], _LikelihoodObject] && AnyTrue[printed[r, "NOTE"], StringContainsQ[#, "mixes future scenarios (FCCee0, FCCee2)"] &]]];
report["the four scenario blocks of the top threshold scan cannot be built together",
  stops[run[bl[legacyIsoAll["FCCee_tt_threshold"]]], "FCCee_tt_threshold: FCCee0, FCCee1, FCCee2, FCCee3"]];

(* printers *)
r = run[PrintObservables["Current", "Top_LHC", "tt"]];
report["PrintObservables prints the selection, returns Null",
  r[[1]] === Null && AnyTrue[r[[2]], StringContainsQ[#, "Total blocks: 3"] &]];
report["PrintObservables mirrors GetObservables errors", stops[run[PrintObservables["Current", "Top_LH"]], "did you mean"]];
report["printDatasetSummary (removed) is an ERROR naming PrintDatasetSummary; PrintDatasetSummary prints",
  With[{a = run[printDatasetSummary[]], b = run[PrintDatasetSummary[]]},
    stops[a, "PrintDatasetSummary[]"] && b[[1]] =!= $Aborted && b[[2]] =!= {}]];

Print["\ntest_getobservables: ", count - fails, " PASS, ", fails, " FAIL",
      If[skipped > 0, ", " <> ToString[skipped] <> " skipped (they need data this release does not include)", ""]];
Exit[If[fails === 0, 0, 1]],
Print["\ntest_getobservables: ABORTED after ", count, " checks (", fails, " FAIL) -- ",
      "an unexpected abort outside run[...]."]; Exit[1]];
