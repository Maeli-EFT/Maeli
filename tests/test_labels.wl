(* ::Package:: *)
(* ============================================================
   tests/test_labels.wl -- the labels of the observables (the User Guide, "Observable
   labels"): code/ObservableLabels.m, ObservableLabel, and the option "Bins" of
   ConstrainingObs, SingleOperatorBounds and BoundTable.

   Run:  WolframKernel -script tests/test_labels.wl      (about two minutes)
   Exit code 1 on any FAIL or an unexpected abort. Public data only.

   What is checked:
   - every observable of the registry has a label; several bins <=> a kind and one label per bin;
     the text forms have no box syntax, the TeX forms balanced braces and dollars;
   - examples of each form (EWPO, Higgs cell, Z H channel, a kinematic bin with its range, t tbar);
   - ConstrainingObs: "Bins" -> None gives the observable, Automatic the bin of a channel observable,
     All also the range of a kinematic bin; the bin = the one whose diagonal pull changes most,
     computed here from a likelihood built with "Pulls" -> "bins"; a returned string is accepted by
     ObservableLabel; a likelihood whose pull rows lack the keys "Obs" and "Bin" (a file saved by
     an older version) still gets the observable's label;
   - SingleOperatorBounds: the edges are those of every "Bins" value, the observable at each edge is
     ConstrainingObs there with the same value; the group of a LEP2 angular bin (its energy);
   - BoundTable outside a notebook shows the plain text;
   - fallbacks: an observable without an entry takes the registry's bin labels as channels, or
     "bin k" after its name;
   - errors: an invalid "Bins" in the three functions, ObservableLabel of an unknown name, a bin
     out of range, an unknown form.
   ============================================================ *)
root = ParentDirectory[DirectoryName[$InputFileName]];
SetDirectory[root];
If[CheckAbort[Block[{Print}, Get["Maeli.m"]]; False, True],
  Print["FAIL  Maeli.m did not load (an ERROR at load; Get[\"Maeli.m\"] without Block[{Print}, ...] shows it)"]; Exit[1]];
SetOptions[SingleOperatorBounds, "Details" -> True];   (* the full rows (the short form is the default) *)
CheckAbort[
fails = 0; count = 0;
report[name_, ok_] := (count++; If[!TrueQ[ok], fails++]; Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name]);
SetAttributes[run, HoldFirst];
run[expr_] := Module[{res, out},
  {res, out} = Reap[CheckAbort[Block[{Print = Sow[StringJoin[ToString /@ {##}]] &}, expr], $Aborted]];
  {res, Flatten[out]}];
SetAttributes[quiet, HoldFirst];
quiet[expr_] := Block[{Print}, expr];
errorQ[r_, words__] := r[[1]] === $Aborted &&
  AnyTrue[r[[2]], Function[l, StringContainsQ[l, "ERROR"] && AllTrue[{words}, StringContainsQ[l, #] &]]];
txt[x_] := ObservableLabel[x, "Text"];

(* ---------- 1. the file ---------- *)
obs = Keys[ObsRegistry];
report["code/ObservableLabels.m is loaded: every observable of the registry (" <> ToString[Length[obs]] <> ") has a label",
  AssociationQ[ObsLabels] && SubsetQ[Keys[ObsLabels], obs]];
report["several bins <=> a kind and one label per bin (groups one per bin, kinematic only)",
  AllTrue[obs, Function[o, With[{e = ObsLabels[o], nb = ObsRegistry[o]["NBins"]},
    If[nb > 1, MemberQ[{"Channel", "Kinematic"}, e["BinKind"]] && Length[e["BinLabels"]] === nb &&
       (!KeyExistsQ[e, "BinGroups"] || e["BinKind"] === "Kinematic" && Length[e["BinGroups"]] === nb),
      !KeyExistsQ[e, "BinKind"]]]]]];
allForms = Join @@ (Function[o, Join[{o}, If[ObsRegistry[o]["NBins"] > 1, Table[{o, k}, {k, ObsRegistry[o]["NBins"]}], {}]]] /@ obs);
texts = (If[ListQ[#], ObservableLabel[#[[1]], #[[2]], "Text"], ObservableLabel[#, "Text"]] &) /@ allForms;
texs = (If[ListQ[#], ObservableLabel[#[[1]], #[[2]], "TeX"], ObservableLabel[#, "TeX"]] &) /@ allForms;
report["the text forms (" <> ToString[Length[texts]] <> ") are strings without box syntax, and unique",
  AllTrue[texts, StringQ[#] && !StringContainsQ[#, "Box" | "\!" | "\*"] &] && DuplicateFreeQ[texts]];
report["the TeX forms have balanced braces and an even number of dollars",
  AllTrue[texs, StringQ[#] && EvenQ[StringCount[#, "$"]] &&
    StringCount[#, "{"] - StringCount[#, "\\{"] === StringCount[#, "}"] - StringCount[#, "\\}"] &]];

(* ---------- 2. examples ---------- *)
report["examples of the text form: EWPO, Higgs cell, Z H channel, a kinematic bin, t tbar",
  txt["GamZ"] === "\[CapitalGamma]_Z" && txt["AbFB"] === "A_FB^0,b" &&
  ObservableLabel["CMS_muHiggs_138ifb", "Text"] === "\[Mu]_Higgs (CMS)" &&
  StringMatchQ[ObservableLabel["CMS_muHiggs_138ifb", 1, "Text"], "\[Mu]_" ~~ __ ~~ "^" ~~ __ ~~ " (CMS)"] &&
  ObservableLabel["FCCee_ZH_Higgs", 1, "Text"] === "\[Mu]_ZH^incl (FCC-ee 240)" &&
  ObservableLabel["FCCee_ZH_Higgs", 13, "Text"] === "\[Mu]_ZH^bb (FCC-ee 365)" &&
  ObservableLabel["FCCee_mumu_cosTheta_240GeV", 3, "Text"] === "(1/\[Sigma]_had) d\[Sigma]_\[Mu]\[Mu]/dcos\[Theta] (FCC-ee 240), cos\[Theta] \[Element] [-0.57, -0.38]" &&
  ObservableLabel["Zpole_Rel_angular_ratios", 25, "Text"] === "R_e\[Mu] (Z pole), cos\[Theta] \[Element] [0.20, 0.25]" &&
  ObservableLabel["CMS_t_tch_13TeV_absy_norm", 1, "Text"] === "(1/\[Sigma]) d\[Sigma]_t+t\:0304/d|y| (CMS 13), |y| \[Element] [0, 0.2]" &&
  ObservableLabel["FCCee_WW_angular_240GeV", 51, "Text"] === "\[LeftAngleBracket]O\[RightAngleBracket]_WW^(2) (FCC-ee 240), O_3^(2), \[Mu]^+ sample" &&
  ObservableLabel["CMS_tt_13TeV_137ifb_Mtt", "Text"] === "d\[Sigma]/dm_tt\:0304 (CMS 13)"];
report["the TeX form of a Z H channel", ObservableLabel["FCCee_ZH_Higgs", 3, "TeX"] === "${\\mu }_{\\mathrm{ZH}}^{\\mathrm{cc}}$ (FCC-ee 240)"];
report["\"Display\" is the label itself (Row, Subscript, ...), the default form",
  ObservableLabel["GamZ"] === Subscript["\[CapitalGamma]", "Z"] && Head[ObservableLabel["FCCee_ZH_Higgs", 2]] === Row];

(* ---------- 3. ConstrainingObs ---------- *)
higgs = quiet[BuildLikelihood["H", GetObservables["Current", "Higgs_LHC", "signal_strength"]]];
higgsB = quiet[BuildLikelihood["Hb", GetObservables["Current", "Higgs_LHC", "signal_strength"], "Pulls" -> "bins"]];
pts = {{CHG -> 0.003}, {CuH[3, 3] -> 0.3}, {CHW -> -0.02}, {CHbox -> 0.4}};
(* the bin from the per-bin likelihood: among the rows of the top observable, the largest rise of chi2 (the default
   "RankBy") *)
(* the name of an observable from its label (EvalPullTable gives labels) *)
nameOf[lab_] := First[Select[Keys[ObsRegistry], ObservableLabel[#, "Text"] === txt[lab] &], Missing[]];
binOf[pt_, top_] := Module[{rows = EvalPullTable[higgsB, pt], obs = nameOf[top[[1]]], mine, b},
  mine = Select[rows, txt[#["Observable"]] === txt[top[[1]]] && #["Experiment"] === top[[2]] &];
  b = txt[First[MaximalBy[mine, #["DeltaChi2"] &]]["Bin"]];
  First[Select[Range[ObsRegistry[obs]["NBins"]], ObservableLabel[obs, #, "Text"] === b &]]];
topObs[pt_] := With[{r = First[EvalPullTable[higgs, pt]]}, {r["Observable"], r["Experiment"]}];
report["Higgs cells: \"Bins\" -> None gives the observable, Automatic the cell whose chi2 rises most (per-bin likelihood)",
  AllTrue[pts, Function[pt, Module[{t = topObs[pt], k, a, n},
    k = binOf[pt, t];
    n = ConstrainingObs[higgs, pt, "Bins" -> None]; a = ConstrainingObs[higgs, pt];
    txt[n[[1]]] === txt[t[[1]]] && n[[2]] === t[[2]] &&
    txt[a[[1]]] === ObservableLabel[nameOf[t[[1]]], k, "Text"] && a[[2]] === t[[2]] &&
    ConstrainingObs[higgs, pt, "Bins" -> All] === a]]]];
report["a string returned by ConstrainingObs is accepted by ObservableLabel (Display, Text, TeX)",
  With[{s = First[ConstrainingObs[higgs, First[pts]]]},
    StringQ[s] && Head[ObservableLabel[s]] === Row && StringQ[ObservableLabel[s, "TeX"]] &&
    StringStartsQ[s, "\!\(\*"] && ToExpression[StringTake[s, {4, -2}], InputForm, HoldComplete] === HoldComplete @@ {ToBoxes[ObservableLabel[s], StandardForm]}]];
eeff = quiet[BuildLikelihood["F", GetObservables["Future", "AbovePole_ee", "difermion"]]];
report["a kinematic bin (FCC-ee e+e- -> f fbar): Automatic and None give the observable, All adds the range",
  Module[{pt = {Cll[1, 1, 1, 1] -> 0.01}, t, a, n, l},
    t = First[EvalPullTable[eeff, pt]]; a = ConstrainingObs[eeff, pt]; n = ConstrainingObs[eeff, pt, "Bins" -> None];
    l = ConstrainingObs[eeff, pt, "Bins" -> All];
    a === n && txt[a[[1]]] === txt[t["Observable"]] &&
    StringStartsQ[txt[l[[1]]], txt[t["Observable"]] <> ", cos\[Theta] \[Element] ["]]];
(* a file saved by an older version: pull rows without the keys "Obs" and "Bin"; the observable and bin come from the bin
   ranges of the stored arrays, the same on both routes *)
dropKeys[l_] := l /. LikelihoodObject[a_Association] :> LikelihoodObject[MapAt[KeyDrop[#, {"Obs", "Bin"}] & /@ # &, a, {"PullArrays", "Rows"}]];
report["pull rows without the keys \"Obs\" and \"Bin\" (a file saved by an older version): the same labels as with them, per observable and per bin",
  Module[{old = dropKeys[higgs], oldB = dropKeys[higgsB]},
    AllTrue[pts, Function[pt, ConstrainingObs[old, pt] === ConstrainingObs[higgs, pt] &&
      AllTrue[{Automatic, None, All}, ConstrainingObs[oldB, pt, "Bins" -> #] === ConstrainingObs[higgsB, pt, "Bins" -> #] &]]] &&
    StringQ[ObservableLabel[First[ConstrainingObs[oldB, First[pts], "Bins" -> None]], "TeX"]]]];
report["... and the bounds of such a file name each edge as ConstrainingObs does",
  Module[{old = dropKeys[higgs], b},
    b = quiet[SingleOperatorBounds[old, {CHG, CHW}]];
    AllTrue[b, Function[r, AllTrue[{"Lower", "Upper"}, Function[s,
      !NumericQ[r[s]] || r["Observable" <> s] === First[ConstrainingObs[old, {r["Coefficient"] -> r[s]}]]]]]]]];

(* ---------- 4. bounds ---------- *)
cs = {CHG, CuH[3, 3], CHW, CHbox, CdH[3, 3]};
bs = AssociationMap[quiet[SingleOperatorBounds[higgs, cs, "Bins" -> #]] &, {None, Automatic, All}];
strip[r_] := KeyDrop[r, {"Observable", "ObservableLower", "ObservableUpper"}];
report["SingleOperatorBounds: the same bounds under every \"Bins\" value", Equal @@ (Map[strip, #] & /@ Values[bs])];
report["... the observable at each edge is ConstrainingObs there, with the same \"Bins\"",
  AllTrue[Keys[bs], Function[m, AllTrue[bs[m], Function[r, AllTrue[{"Lower", "Upper"}, Function[s,
    !NumericQ[r[s]] || r["Observable" <> s] === First[ConstrainingObs[higgs, {r["Coefficient"] -> r[s]}, "Bins" -> m]]]]]]]]];
report["... and with None every observable is a name of an observable (no cell)",
  AllTrue[bs[None], StringMatchQ[txt[#["Observable"]], "\[Mu]_Higgs (" ~~ __] &]];
lep2 = quiet[BuildLikelihood["L2", GetObservables["Current", "AbovePole_ee", "difermion"]]];
b2 = quiet[SingleOperatorBounds[lep2, {Cle[1, 1, 1, 1], Cll[1, 1, 1, 1], Cee[1, 1, 1, 1]}]];
b2a = quiet[SingleOperatorBounds[lep2, {Cle[1, 1, 1, 1], Cll[1, 1, 1, 1], Cee[1, 1, 1, 1]}, "Bins" -> All]];
report["LEP2: Automatic names the energy of an angular bin (its group), All adds the range",
  AllTrue[Transpose[{b2, b2a}], Function[p, With[{a = txt[p[[1]]["Observable"]], l = txt[p[[2]]["Observable"]]},
    !StringContainsQ[a, "\[Element]"] && (StringContainsQ[a, "(LEP2 " ~~ DigitCharacter] || StringContainsQ[a, "(" ~~ ("ALEPH" | "DELPHI" | "L3" | "OPAL")]) &&
    (StringStartsQ[l, a <> ", "] || l === a)]]] &&
  AnyTrue[b2a, StringContainsQ[txt[#["Observable"]], "\[Element]"] &]];
report["BoundTable outside a notebook shows the plain text of the labels; ObservableLabel takes such a cell",
  With[{g = First[quiet[BoundTable[higgs, {CHG, CHW}]]]},
    Sort[g[[2 ;;, 3]]] === Sort[txt[#["Observable"]] & /@ quiet[SingleOperatorBounds[higgs, {CHG, CHW}]]] &&
    AllTrue[g[[2 ;;, 3]], !StringContainsQ[#, "Box"] && StringQ[ObservableLabel[#, "TeX"]] &]]];
(* two rows of one name and experiment near the top (a tau bin at 163 and at 240 GeV, "Pulls" -> "bins"; a tie when
   rounded to 0.001): under each "RankBy" the bound names the row of ConstrainingObs. Those two rows move TOWARD their
   data at the lower edge (DeltaPull -0.6443, -0.6437), so the signed rules do not name them but the 365 GeV tau bin
   (DeltaPull +0.081); "Shift" names the 240 GeV one *)
report["a tie of two rows of one name: the bound's observable is ConstrainingObs at the edge, under each \"RankBy\" (Cle[1,1,3,3], CHl3[1,1] fixed)",
  Module[{l = quiet[BuildLikelihood["q", GetObservables["Future", "AbovePole_ee", "difermion"], "Pulls" -> "bins", "EFTtruncation" -> "Linear"]],
          fx = {CHl3[1, 1] -> 0.05}, r, ok = True},
    Do[r = First[quiet[SingleOperatorBounds[l, {Cle[1, 1, 3, 3]}, "Fixed" -> fx, "RankBy" -> rule, "Details" -> True]]];
      ok = ok && r["ObservableLower"] === First[ConstrainingObs[l, Join[{Cle[1, 1, 3, 3] -> r["Lower"]}, fx], "Reference" -> fx, "RankBy" -> rule]] &&
        StringContainsQ[txt[r["ObservableLower"]], If[rule === "Shift", "FCC-ee 240", "FCC-ee 365"]], {rule, {"DeltaChi2", "DeltaPull", "Shift"}}];
    ok]];
report["a prior row: its name is accepted by ObservableLabel",
  Module[{l = quiet[AddPriors[BuildLikelihood["LEP p", GetObservables["Current", "ZandWpole_ee"], "ParametricSM" -> "Linear"], SMInputPriorsPDG2025]], c},
    c = ConstrainingObs[l, {SMP["dMH"] -> 0.001}];
    StringContainsQ[txt[First[c]], "prior"] && StringQ[ObservableLabel[First[c], "TeX"]]]];

(* ---------- 5. fallbacks ---------- *)
report["without an entry: the registry's bin labels as channels, else \"bin k\" after the name",
  Module[{keep = ObsLabels, r},
    KeyDropFrom[ObsLabels, {"LEP2_W_branching", "CMS_tt_13TeV_137ifb_Mtt"}];
    r = {ObservableLabel["LEP2_W_branching", 2, "Text"], ObservableLabel["CMS_tt_13TeV_137ifb_Mtt", 3, "Text"],
         ObservableLabel["LEP2_W_branching", "Text"]};
    ObsLabels = keep;
    r[[1]] === ObsRegistry["LEP2_W_branching"]["BinLabels"][[2]] &&
    StringEndsQ[r[[2]], "(CMS), bin 3"] &&
    r[[3]] === Lookup[ObsDisplayNames, "LEP2_W_branching", "LEP2_W_branching"]]];

(* ---------- 6. errors ---------- *)
report["an invalid \"Bins\" is an ERROR in ConstrainingObs, SingleOperatorBounds, BoundTable",
  errorQ[run[ConstrainingObs[higgs, First[pts], "Bins" -> "bins"]], "Bins"] &&
  errorQ[run[SingleOperatorBounds[higgs, {CHG}, "Bins" -> True]], "Bins"] &&
  errorQ[run[BoundTable[higgs, {CHG}, "Bins" -> 1]], "Bins"]];
report["ObservableLabel: an unknown name (with a hint), a bin out of range, an unknown form are ERRORs",
  errorQ[run[ObservableLabel["GamZZ"]], "GamZ"] && errorQ[run[ObservableLabel["FCCee_ZH_Higgs", 23]], "22 bins"] &&
  errorQ[run[ObservableLabel["GamZ", "LaTeX"]], "form"]];

(* ---------- 7. a filtered load (last: it reloads Maeli) ---------- *)
report["a likelihood imported after a load without its class keeps its bins",
  Module[{f = FileNameJoin[{$TemporaryDirectory, "maeli-test-labels-" <> ToString[$ProcessID] <> ".wxf"}], before, after, li},
    before = ConstrainingObs[higgs, {CHG -> 0.003}];
    quiet[ExportLikelihood[higgs, f]];
    loadClasses = {"ZandWpole_ee"}; quiet[Get[FileNameJoin[{root, "Maeli.m"}]]]; SetOptions[SingleOperatorBounds, "Details" -> True];
    li = quiet[ImportLikelihood[f]]; after = ConstrainingObs[li, {CHG -> 0.003}];
    Quiet[DeleteFile[f]];
    !KeyExistsQ[ObsRegistry, "CMS_muHiggs_138ifb"] && txt[First[after]] === txt[First[before]] && StringContainsQ[txt[First[after]], "ggF"]]];

Print[];
Print[If[fails === 0, "ALL " <> ToString[count] <> " CHECKS PASS", ToString[fails] <> " of " <> ToString[count] <> " CHECKS FAIL"]];
Exit[If[fails === 0, 0, 1]],
Print["FAIL  unexpected abort"]; Exit[1]]
