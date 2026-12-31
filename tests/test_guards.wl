(* ::Package:: *)
(* ============================================================
   tests/test_guards.wl -- inputs that must be used or refused, never ignored, each with a control.

   Run:  WolframKernel -script tests/test_guards.wl      (a few minutes)
   Exit code 1 on any FAIL or an unexpected abort. Public data only.

   What is checked (each guard with a control that must keep working):
   1. DeltaChi2 / DeltaChi2Plot with "Combine" -> True use the checks of MergeLikelihoods: one measurement under
      two scenarios, two flavor symmetries, two high scales of Maeli's own running are ERRORs, a prior on two inputs
      a WARNING; the consistent combinations give the chi2 of the merge.
   2. One measurement in two blocks (a block and an observable isolated from it) is an ERROR in BuildLikelihood,
      in MergeLikelihoods and in a combined plane; a block given twice is not.
   3. A symbol with a value in the session: a coefficient (before loading, in a build) and a variable of a
      likelihood (in the accessors, at import) is an ERROR naming it; its value is never used silently.
   4. A plane on which the chi2 depends on neither parameter: a given "Minimum" is used, and otherwise the constant
      of the plane (or the SM point of a model plane when it is lower), so that Delta chi2 is not negative.
   5. "EWPOSMSet" -> "Legacy" and a "DataOverrides" rule for "ThErr": the rule wins.
   6. ExportLikelihood to a path that cannot be written is an ERROR.
   7. More cases of a symbol with a value: a definition by a pattern, an SM-input
      shift, a flavor parameter or another symbol, in the replay, merges, priors, a compressed export, the flavor
      functions and an import read unevaluated; a cached function on CHD is no ERROR; flat planes with the option
      "Model"; a short write, a temporary file of the user's name, a missing folder for .wxf; an override likelihood
      summed with one run by Maeli.
   8. A flavor head defined by a string pattern (generated names and names
      from the memo), a model plane on which two shifts cancel (call-time and built), the likelihood under a model and
      the symbol of a symbolic scale in a .wxf file read held, and what the guides say about priors and "Model" rules.
   9. LHC blocks of both eras in one sum: a Run 2 measurement with its
      HL-LHC projection is an ERROR in BuildLikelihood, MergeLikelihoods and "Combine"; Current and Future e+e- data,
      LHC data of one era with e+e- data of the other, and the two eras side by side stay allowed.
  10. Inputs: a name in the point of EvalPullTable / ConstrainingObs that is no
      variable, coefficient or SM-input shift is an ERROR (it does not give the SM rows); a matrix override the
      registry does not store is used, one that cannot act is an ERROR; two different blocks with one name
      are an ERROR; a correlation matrix with a diagonal entry other than 1 or an entry outside
      [-1, 1] is an ERROR (a variance, for example).
  10b. More inputs: a component that is not independent and a name in another context in a point; an override
      equal to its block's matrix accepted; a stored observable matrix that disagrees with its block's refused in a build and a
      replay; a matrix registered after the load checked; key order; a CorrMat and a StatCorrMat override together.
  11. The loader (last: it loads Maeli again): a misspelled class or era is an ERROR before anything is reset;
      a load of fewer classes clears the stored pole bundles and display names of the earlier one.
  12. The K-factor lift of the normalized CMS t tbar shapes (run before 11): under "BSMKFactorLift" -> True
      with "SMPredictions" -> "Best" each shape uses its "Lifted" table as stored (= the same build with that table as
      an override), quadratic and "Linear"; without the lift, and with "OrderMatched", its default table; a malformed
      "Lifted" table is an ERROR naming the observable, and it is not read without the lift.
  13. The default of "EFTtruncation" is "Linear" (run before 11, with the engine's own default, not the
      quadratic one this file sets for its pins): a default build = an explicit "Linear" build to the last bit (pole,
      Higgs and t tbar data), stamped "Linear" and replayed as linear; a likelihood whose stamps lack the option
      replays as quadratic; a default build merged with a quadratic one is the WARNING of mixed
      truncations.
  14. The point as the third argument of Chi2Function, Chi2Gradient and Chi2Hessian (run before 11): the
      value there, for every kind of likelihood; unevaluated with a symbol among the values; an ERROR for a wrong
      number of values, rules and values that are not real numbers. Chi2Hessian without a point is the matrix exactly
      when the chi2 is quadratic in the listed variables (Chi2QuadraticForm), else a function.
  (15 to 21: see their comments.)
  22. Further inputs (run before 11): FlavorRules refuses a malformed component, a complex
      prediction makes Chi2Hessian an ERROR, the header of a build without pull rows names the per-bin mode, BoundTable
      orders mass limits strongest first.
   ============================================================ *)
root = ParentDirectory[DirectoryName[$InputFileName]];
SetDirectory[root];
(* a failed load (an ERROR at load is an Abort) must not end the script with exit code 0; the load stays a statement
   of its own, outside the CheckAbort below, so that the package symbols of the body are read after it *)
If[CheckAbort[Block[{Print}, Get["Maeli.m"]]; False, True],
  Print["FAIL  Maeli.m did not load (an ERROR at load; Get[\"Maeli.m\"] without Block[{Print}, ...] shows it)"]; Exit[1]];
(* the numbers pinned in this file are those of "EFTtruncation" -> "Quadratic", set as the default here (the default of
   Maeli is "Linear"; a load of Maeli.m resets it). Section 13 checks the engine's own default, recorded first. *)
engineTrunc13 = Options[BuildLikelihood, "EFTtruncation"];
(SetOptions[BuildLikelihood, "EFTtruncation" -> "Quadratic"]; SetOptions[SingleOperatorBounds, "Details" -> True]);
CheckAbort[
fails = 0; count = 0; skipped = 0;
(* a check that cannot run here is a SKIP, not a PASS *)
skip[name_String] := (skipped++; Print["SKIP  ", name]);
report[name_, ok_, info___] := (count++; If[!TrueQ[ok], fails++];
  Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name, If[{info} === {} || TrueQ[ok], "", "   " <> ToString[{info}, InputForm]]]);
quiet[expr_] := Block[{Print}, expr]; SetAttributes[quiet, HoldFirst];
(* the result (or $Aborted) and the printed lines *)
cap[e_] := Module[{r, l}, {r, l} = Reap[Block[{Print = (Sow[StringJoin[If[StringQ[#], #, ToString[#, InputForm]] & /@ {##}]] &)},
      CheckAbort[e, $Aborted]]]; {r, Flatten[l]}];
SetAttributes[cap, HoldFirst];
said[lines_, s_String] := AnyTrue[lines, StringContainsQ[#, s] &];
errQ[c_, s_String] := c[[1]] === $Aborted && AnyTrue[c[[2]], StringContainsQ[#, "ERROR"] && StringContainsQ[#, s] &];
okQ[c_] := c[[1]] =!= $Aborted && !said[c[[2]], "ERROR"];
bl[n_, data_, opts___] := quiet[BuildLikelihood[n, data, "EFTtruncation" -> "Linear", "BuildPullTable" -> False,
    "SymbolicChi2" -> False, opts]];
fut[n_, s_] := quiet[GetObservables["Future", "ZandWpole_ee", All, All, n, EWPOTheory -> s]];
near[a_?NumericQ, b_?NumericQ, t_ : 10.^-9] := Abs[a - b] <= t Max[1., Abs[b]];
near[__] := False;
summed[c_, pt_] := With[{a = Last[c[[1]]]}, a["Function"] @@ pt + a["Chi2Min"]];

(* ---------- 1. "Combine" -> True ---------- *)
a0 = bl["Rb S0", fut["Rb", "S0"]]; a1 = bl["Rb S1", fut["Rb", "S1"]];
report["Combine: one measurement under scenarios S0 and S1 is an ERROR (DeltaChi2)",
  errQ[cap[DeltaChi2[{a0, a1}, {CHWB, CHD}, "Combine" -> True]], "scenario"]];
report["Combine: the same in DeltaChi2Plot",
  errQ[cap[DeltaChi2Plot[{a0, a1}, {CHWB, -0.01, 0.01}, {CHD, -0.01, 0.01}, "Combine" -> True]], "scenario"]];
report["Combine: control, the two scenarios drawn as separate regions", okQ[cap[DeltaChi2[{a0, a1}, {CHWB, CHD}]]]];
zU = bl["Rb U2", fut["Rb", "S3"], "FlavorSymmetry" -> "U2^5"]; wN = bl["MW none", fut["MW", "S3"]];
wU = bl["MW U2", fut["MW", "S3"], "FlavorSymmetry" -> "U2^5"];
report["Combine: a flavor symmetry on one input only is an ERROR",
  errQ[cap[DeltaChi2[{zU, wN}, {CHl3["ii"], CHD}, "Combine" -> True]], "flavor symmetry"]];
cU = cap[DeltaChi2[{zU, wU}, {CHl3["ii"], CHD}, "Combine" -> True]];
report["Combine: control, the same symmetry on both = the chi2 of their merge",
  okQ[cU] && near[summed[cU, {0.001, 0.}], Chi2Function[quiet[MergeLikelihoods[{zU, wU}]], {CHl3["ii"], CHD}][0.001, 0.]],
  If[okQ[cU], summed[cU, {0.001, 0.}], cU[[2]]]];
ro := Sequence["Coefficients" -> {CHWB, CHD}, "RGLoopOrder" -> 1];
z1 = bl["Rb 1 TeV", fut["Rb", "S3"], ro, "HiScale" -> 1000.]; w10 = bl["MW 10 TeV", fut["MW", "S3"], ro, "HiScale" -> 10000.];
w1 = bl["MW 1 TeV", fut["MW", "S3"], ro, "HiScale" -> 1000.];
report["Combine: Maeli's own running from 1 TeV and from 10 TeV is an ERROR",
  errQ[cap[DeltaChi2[{z1, w10}, {CHWB, CHD}, "Combine" -> True]], "high scale"]];
c1 = cap[DeltaChi2[{z1, w1}, {CHWB, CHD}, "Combine" -> True]];
report["Combine: control, both from 1 TeV = the chi2 of their merge",
  okQ[c1] && near[summed[c1, {0.001, 0.}], Chi2Function[quiet[MergeLikelihoods[{z1, w1}]], {CHWB, CHD}][0.001, 0.]]];
zp = GetObservables["Current", "ZandWpole_ee", "Z_pole"]; wp = GetObservables["Current", "ZandWpole_ee", "W_pole"];
pr = {SMP["dmt"] -> {0.0015, 0.003}};
{pa, pb} = quiet[AddPriors[bl[#[[1]], #[[2]], "Coefficients" -> {CHD, CHWB}, "ParametricSM" -> "Linear"], pr]] & /@
  {{"Z", zp}, {"W", wp}};
cp = cap[DeltaChi2[{pa, pb}, {CHD, SMP["dmt"]}, "Combine" -> True]];
report["Combine: a prior on two inputs is a WARNING, as in MergeLikelihoods",
  cp[[1]] =!= $Aborted && AnyTrue[cp[[2]], StringContainsQ[#, "WARNING"] && StringContainsQ[#, "prior"] &], cp[[2]]];

(* ---------- 2. one measurement in two blocks ---------- *)
(* the LEP chi2 at the SM point is 20.1229657943963 (the controls below and in section 7); the U(2)^5 LEP chi2 at
   CHq1["ii"] = 0.01 is 19.756297063052333 (sections 7 and 8) *)
base = quiet[GetObservables["Current", "ZandWpole_ee"]]; iso = quiet[GetObservables["Current", "ZandWpole_ee", All, All, "MW"]];
report["BuildLikelihood: a block and an observable isolated from it is an ERROR",
  errQ[cap[BuildLikelihood["x", Join[base, iso], "EFTtruncation" -> "Linear"]], "counted twice"]];
bb = cap[bl["base twice", Join[base, base]]];
report["BuildLikelihood: control, a block given twice counts once",
  okQ[bb] && near[Chi2Function[bb[[1]], {}][], 20.1229657943963, 10.^-12]];
lb = bl["base", base]; li = bl["MW", iso];
report["MergeLikelihoods: the same measurement in two inputs under different block names is an ERROR",
  errQ[cap[MergeLikelihoods[{lb, li}, "Verbose" -> False]], "same measurement"]];
report["Combine: the same", errQ[cap[DeltaChi2[{lb, li}, {CHD, CHWB}, "Combine" -> True]], "same measurement"]];
mzw = cap[MergeLikelihoods[{bl["Z", zp], bl["W", wp]}, "Verbose" -> False]];
report["MergeLikelihoods: control, disjoint Z and W sets merge to the chi2 of the joint build",
  okQ[mzw] && near[Chi2Function[mzw[[1]], {}][], 20.1229657943963, 10.^-12]];

(* ---------- 3. symbols with a value in the session ---------- *)
CHD = 0.1; c3 = cap[BuildLikelihood["x", base, "EFTtruncation" -> "Linear"]]; Clear[CHD];
report["BuildLikelihood: a coefficient with a value (CHD = 0.1) is an ERROR naming it",
  errQ[c3, "have a value in this session: CHD"], c3[[2]]];
CHl3[1, 1] = 0.02; c3 = cap[BuildLikelihood["x", base, "EFTtruncation" -> "Linear"]]; CHl3[1, 1] =.;
report["BuildLikelihood: an indexed one (CHl3[1, 1] = 0.02) as well", errQ[c3, "CHl3[1, 1]"], c3[[2]]];
lc = bl["clean", base];
report["BuildLikelihood: control, after Clear the build is the clean one, CHD a coordinate",
  near[Chi2Function[lc, {}][], 20.1229657943963, 10.^-12] && MemberQ[lc["Variables"], CHD]];
CHD = 0.1; c3 = cap[Chi2Function[lc, {CHWB}]]; Clear[CHD];
report["Chi2Function: a coefficient of the likelihood given a value after the build is an ERROR naming it",
  errQ[c3, "CHD = 0.1"], c3[[2]]];
report["Chi2Function: control, after Clear it works", okQ[cap[Chi2Function[lc, {CHWB}]]]];
mlik = bl["model", iso, "Model" -> {CHD -> -yy^2 (1000./MM)^2}];
ref = Chi2Function[mlik, {MM, yy}][900., #] & /@ {0.25, 0.75, 1.};
yy = 0.75;
c3 = cap[Chi2Function[mlik, {MM, yy}]];
report["Chi2Function: a model parameter with a value (yy = 0.75) is an ERROR naming it (no flat scan)",
  errQ[c3, "yy = 0.75"], c3[[2]]];
c3 = cap[SingleOperatorBounds[mlik, {MM}, "Fixed" -> {yy -> 0.5}]];
report["SingleOperatorBounds on that model: an ERROR as well", errQ[c3, "yy = 0.75"], c3[[2]]];
Clear[yy];
report["Chi2Function: control, after Clear the scan of the model is the one before",
  (Chi2Function[mlik, {MM, yy}][900., #] & /@ {0.25, 0.75, 1.}) === ref];
tmpDir = CreateDirectory[];
Do[Module[{f = FileNameJoin[{tmpDir, "model." <> ext}], ci},
    quiet[ExportLikelihood[mlik, f]];
    yy = 0.75; ci = cap[ImportLikelihood[f]]; Clear[yy];
    report["ImportLikelihood ." <> ext <> ": reading while a variable has a value is an ERROR", errQ[ci, "value"], ci[[2]]];
    report["ImportLikelihood ." <> ext <> ": control, read after Clear = the scan before",
      (Chi2Function[quiet[ImportLikelihood[f]], {MM, yy}][900., #] & /@ {0.25, 0.75, 1.}) === ref]],
  {ext, {"wxf", "m"}}];
report["the coefficient names of Maeli.m = those of the engine",
  Sort[maeliCoefficientHeads] === Sort[Join[$flavorBosonicNames, Keys[$flavorOperatorIndices]]]];
(* a coefficient with a value before Maeli is loaded: a fresh kernel *)
Module[{kern = First[$CommandLine], scr = FileNameJoin[{tmpDir, "load.wl"}], out},
  If[!FileExistsQ[kern], kern = FileNameJoin[{$InstallationDirectory, "MacOS", "WolframKernel"}]];
  If[!FileExistsQ[kern], kern = FileNameJoin[{$InstallationDirectory, "Executables", "WolframKernel"}]];
  If[!FileExistsQ[kern], skip["loading with CHD = 0.1 (no kernel found to start)"],
    Export[scr, StringRiffle[{"SetDirectory[" <> ToString[root, InputForm] <> "];", "CHD = 0.1;", "CheckAbort[Get[\"Maeli.m\"], Null];",
      "Print[\"LOADED \", ValueQ[ObsRegistry] && Length[ObsRegistry] > 0];"}, "\n"], "Text"];
    out = RunProcess[{kern, "-script", scr}, "StandardOutput"];
    report["loading Maeli with CHD = 0.1 is an ERROR naming it, and nothing is loaded",
      StringContainsQ[out, "ERROR: Maeli"] && StringContainsQ[out, "CHD"] && StringContainsQ[out, "LOADED False"], out]]];

(* ---------- 4. planes that depend on neither parameter ---------- *)
hb = quiet[GetObservables["Current", "Higgs_LHC", "signal_strength"]];
hm = bl["Higgs model", hb, "Model" -> {CeH[3, 3] -> tau, Cll[1, 1, 1, 1] -> lept, Ceu[1, 1, 1, 1] -> quark}];
flat = Chi2Function[hm, {lept, quark}, "Fixed" -> {tau -> 0.012}][0.07, -0.03];
r4 = cap[DeltaChi2[hm, {lept, -0.1, 0.1}, {quark, -0.1, 0.1}, "Fixed" -> {tau -> 0.012}]];
report["flat plane of a model: the level from the constant of the plane (Delta chi2 = 0, not -3.71)",
  okQ[r4] && near[r4[[1]]["Chi2Min"], flat] && Abs[r4[[1]]["Function"][0.07, -0.03]] < 10.^-9 &&
    r4[[1]]["Status"] === "no dependence", If[okQ[r4], {r4[[1]]["Chi2Min"], flat}, r4[[2]]]];
r4 = cap[DeltaChi2[hm, {lept, -0.1, 0.1}, {quark, -0.1, 0.1}, "Fixed" -> {tau -> 0.012}, "Minimum" -> "SM"]];
report["flat plane of a model: \"Minimum\" -> \"SM\" as asked (Delta chi2 = constant - chi2(SM))",
  okQ[r4] && near[r4[[1]]["Function"][0.07, -0.03], flat - r4[[1]]["Chi2SM"]]];
hp = bl["Higgs", hb]; lp = bl["LEP2", quiet[GetObservables["Current", "AbovePole_ee", "difermion"]]];
r4 = cap[DeltaChi2[{hp, lp}, {Cll[1, 1, 1, 1], Ceu[1, 1, 1, 1]}, "Minimum" -> 0.]];
report["\"Minimum\" -> 0 on a likelihood that does not depend on the plane: the absolute chi2",
  okQ[r4] && near[r4[[1, 1]]["Function"][0.07, -0.03], Chi2Function[hp, {}][]] &&
    near[r4[[1, 2]]["Function"][0.07, -0.03], Chi2Function[lp, {Cll[1, 1, 1, 1], Ceu[1, 1, 1, 1]}][0.07, -0.03]],
  If[okQ[r4], {#["Chi2Min"], #["Function"][0.07, -0.03]} & /@ r4[[1]], r4[[2]]]];

(* ---------- 5. Legacy and a ThErr override ---------- *)
gam = quiet[GetObservables["Current", "ZandWpole_ee", All, All, "GamZ"]];
smv = First[N[ObsRegistry["GamZ"]["SMValueAlt"]["best"]]]; me = ObsRegistry["GamZ"]["Measurements"]["LEP"];
g1 = bl["x", gam, "EWPOSMSet" -> "Legacy", "DataOverrides" -> {{"GamZ", "Measurements", "LEP", "ThErr"} -> {0.01}}];
report["\"Legacy\" with a ThErr override of GamZ: the override is used",
  near[Chi2Function[g1, {}][], (smv - First[me["Central"]])^2/(First[me["ExpErr"]]^2 + 0.01^2)], Chi2Function[g1, {}][]];
report["\"Legacy\" without an override: control, the overlay (no theory error) as before",
  near[Chi2Function[bl["x", gam, "EWPOSMSet" -> "Legacy"], {}][], (smv - First[me["Central"]])^2/First[me["ExpErr"]]^2]];

(* ---------- 6. ExportLikelihood ---------- *)
plain = FileNameJoin[{tmpDir, "a_file"}]; Export[plain, "x", "Text"];
Do[Module[{f = FileNameJoin[{plain, "result." <> ext}], ce},
    ce = cap[ExportLikelihood[li, f]];
    report["ExportLikelihood ." <> ext <> " into a path under a regular file is an ERROR",
      errQ[ce, "could not write"] && !FileExistsQ[f], ce[[2]]]], {ext, {"wxf", "m"}}];
Module[{f = FileNameJoin[{tmpDir, "mw.wxf"}]},
  report["ExportLikelihood: control, a writable path round-trips, no temporary file left",
    quiet[ExportLikelihood[li, f]] === f && near[Chi2Function[quiet[ImportLikelihood[f]], {}][], Chi2Function[li, {}][]] &&
      !FileExistsQ[f <> ".maeli-tmp"]]];
Quiet[DeleteDirectory[tmpDir, DeleteContents -> True]];

(* ---------- 7. more symbols with a value ---------- *)
tmpDir = CreateDirectory[];
kern = First[$CommandLine];
If[!FileExistsQ[kern], kern = FileNameJoin[{$InstallationDirectory, "MacOS", "WolframKernel"}]];
If[!FileExistsQ[kern], kern = FileNameJoin[{$InstallationDirectory, "Executables", "WolframKernel"}]];
child[lines_List] := Module[{scr = FileNameJoin[{tmpDir, "child" <> ToString[RandomInteger[10^9]] <> ".wl"}]},
  Export[scr, StringRiffle[Join[{"SetDirectory[" <> ToString[root, InputForm] <> "];"}, lines], "\n"], "Text"];
  RunProcess[{kern, "-script", scr}, "StandardOutput"]];
childLoaded = "Print[\"LOADED \", ValueQ[ObsRegistry] && Length[ObsRegistry] > 0];";
If[!FileExistsQ[kern], skip["fresh-kernel checks (no kernel found to start)"],
  out = child[{"CHl3[i_, j_] := If[i === j, 0.02, 0.];", "CheckAbort[Get[\"Maeli.m\"], Null];", childLoaded}];
  report["load: a definition by a pattern (CHl3[i_, j_] := ...) is an ERROR, nothing loaded",
    StringContainsQ[out, "ERROR: Maeli"] && StringContainsQ[out, "CHl3[1, 1]"] && StringContainsQ[out, "LOADED False"], out];
  out = child[{"SMP[\"dmt\"] = 0.001;", "CheckAbort[Get[\"Maeli.m\"], Null];", childLoaded}];
  report["load: an SM-input shift with a value (SMP[\"dmt\"] = 0.001) is an ERROR",
    StringContainsQ[out, "ERROR: Maeli"] && StringContainsQ[out, "dmt"] && StringContainsQ[out, "LOADED False"], out];
  out = child[{"CHD[mu_?NumberQ] := CHD[mu] = 0.01 (1000./mu)^2; CHD[1000];", "Block[{Print}, Get[\"Maeli.m\"]];",
    "l = Block[{Print}, BuildLikelihood[\"x\", GetObservables[\"Current\", \"ZandWpole_ee\"], \"EFTtruncation\" -> \"Linear\"]];",
    "Print[\"CHI2 \", ToString[Chi2Function[l, {}][], InputForm], \" CACHE \", Length[DownValues[CHD]]];"}];
  report["control: a cached function CHD[mu_?NumberQ] := ... loads and builds, the cache kept",
    StringContainsQ[out, "CHI2 20.122965794396"] && StringContainsQ[out, "CACHE 2"], out]];
CHl3[i_, j_] := If[i === j, 0.02, 0.]; c7 = cap[BuildLikelihood["x", base, "EFTtruncation" -> "Linear"]]; Clear[CHl3];
report["BuildLikelihood: a definition by a pattern after the load is an ERROR", errQ[c7, "CHl3[1, 1]"], c7[[2]]];
lc7 = bl["LEP", base];
CHq1["ii"] = 0.01;
c7 = cap[BuildLikelihood["U", base, "EFTtruncation" -> "Linear", "FlavorSymmetry" -> "U2^5"]];
report["BuildLikelihood with \"FlavorSymmetry\": a parameter with a value (CHq1[\"ii\"] = 0.01) is an ERROR",
  errQ[c7, "CHq1[\"ii\"]"], c7[[2]]];
c7 = cap[ImposeFlavorSymmetry[lc7, "U2^5"]];
report["ImposeFlavorSymmetry: the same", errQ[c7, "CHq1[\"ii\"]"], c7[[2]]];
c7 = cap[FlavorInvariants["U2^5"]];
report["FlavorInvariants: the same (nothing kept in its memo)", errQ[c7, "CHq1[\"ii\"]"], c7[[2]]];
CHq1["ii"] =.;
u7 = bl["U", base, "FlavorSymmetry" -> "U2^5"];
report["control: after =. the parameter is a coordinate and the chi2 the one of a clean session",
  MemberQ[u7["Variables"], CHq1["ii"]] && near[Chi2Function[u7, {CHq1["ii"]}][0.01], 19.756297063052333, 10.^-10]];
CHq1["ii"] = 0.01; c7 = cap[Chi2Function[u7, {CHD}]]; CHq1["ii"] =.;
report["Chi2Function: a flavor parameter with a value is named as it is written", errQ[c7, "CHq1[\"ii\"] = 0.01"], c7[[2]]];
w7 = bl["W", iso, "Coefficients" -> {CHWB}, "BuildPullTable" -> False];
CHD = 0.1; c7 = cap[BuildPullTable[w7]]; Clear[CHD];
report["BuildPullTable (replay): a coefficient with a value that is not a coordinate is an ERROR", errQ[c7, "CHD"], c7[[2]]];
report["control: the clean replay", near[First[EvalPullTable[quiet[BuildPullTable[w7]], {CHWB -> 0.}]]["Chi2"], 0.3125, 10.^-2]];
wz = bl["Z", gam];
CHD = 0.1;
c7 = cap[AddPriors[li, {CHWB -> 0.1}]];
report["AddPriors: a variable with a value is an ERROR", errQ[c7, "CHD = 0.1"], c7[[2]]];
c7 = cap[MergeLikelihoods[{li, wz}, "Verbose" -> False]];
report["MergeLikelihoods: the same", errQ[c7, "CHD"], c7[[2]]];
c7 = cap[ExportLikelihood[li, FileNameJoin[{tmpDir, "c.wxf"}], "Compress" -> True]];
report["ExportLikelihood with \"Compress\": the same, nothing written", errQ[c7, "CHD = 0.1"] && !FileExistsQ[FileNameJoin[{tmpDir, "c.wxf"}]], c7[[2]]];
Clear[CHD];
report["control: AddPriors, MergeLikelihoods, a compressed export after Clear",
  okQ[cap[AddPriors[li, {CHWB -> 0.1}]]] && okQ[cap[MergeLikelihoods[{li, wz}, "Verbose" -> False]]] &&
    near[Chi2Function[quiet[ImportLikelihood[quiet[ExportLikelihood[li, FileNameJoin[{tmpDir, "c.wxf"}], "Compress" -> True]]]], {}][],
      Chi2Function[li, {}][]]];
m7 = bl["M", iso, "Model" -> {CHD -> yy, CHWB -> zz}];
yy = zz; c7 = cap[Chi2Function[m7, {zz}]]; Clear[yy];
report["Chi2Function: a model parameter given another symbol (yy = zz, a tie) is an ERROR", errQ[c7, "yy = zz"], c7[[2]]];
Do[Module[{f = FileNameJoin[{tmpDir, "m7." <> ext}], ci},
    quiet[ExportLikelihood[m7, f]];
    yy = zz; ci = cap[ImportLikelihood[f]]; Clear[yy];
    report["ImportLikelihood ." <> ext <> ": a variable given another symbol is an ERROR (file read unevaluated first)",
      errQ[ci, "yy = zz"], ci[[2]]];
    report["ImportLikelihood ." <> ext <> ": control, its variables after Clear", Sort[quiet[ImportLikelihood[f]]["Variables"]] === Sort[{yy, zz}]]],
  {ext, {"wxf", "m"}}];
s7 = bl["S", iso, "HiScale" -> sScale, "Coefficients" -> {CHD, CHWB}];
sScale = 1000.; c7 = cap[Chi2Function[s7, {CHD}]]; Clear[sScale];
report["Chi2Function: the symbol of a symbolic \"HiScale\" with a value is named", errQ[c7, "sScale = 1000."], c7[[2]]];
hb7 = quiet[GetObservables["Current", "Higgs_LHC", "signal_strength"]]; lb7 = quiet[GetObservables["Current", "AbovePole_ee", "difermion"]];
map7 = {CeH[3, 3] -> 0.012, Cll[1, 1, 1, 1] -> xx, Ceu[1, 1, 1, 1] -> yy};
c7 = cap[DeltaChi2[{bl["Higgs", hb7], bl["LEP2", lb7]}, {xx, -0.1, 0.1}, {yy, -0.1, 0.1}, "Model" -> map7]];
report["flat plane with the option \"Model\": the Higgs likelihood has no dependence (Delta chi2 = 0)",
  okQ[c7] && c7[[1, 1]]["Status"] === "no dependence" && Abs[c7[[1, 1]]["Function"][0.07, -0.03]] < 10.^-12 &&
    near[c7[[1, 1]]["Chi2Min"], 63.66553889152458, 10.^-10], If[okQ[c7], {c7[[1, 1]]["Status"], c7[[1, 1]]["Chi2Min"]}, c7[[2]]]];
Module[{f = FileNameJoin[{tmpDir, "data.wxf"}], ce},
  quiet[ExportLikelihood[li, f <> ".maeli-tmp"]]; quiet[ExportLikelihood[wz, f]];
  report["ExportLikelihood: a file named <target>.maeli-tmp is left alone", FileExistsQ[f <> ".maeli-tmp"] && FileExistsQ[f]];
  ce = cap[ExportLikelihood[li, FileNameJoin[{tmpDir, "absent", "r.wxf"}]]];
  report["ExportLikelihood .wxf into a folder that does not exist is an ERROR (the folder is not created)",
    errQ[ce, "does not exist"] && !DirectoryQ[FileNameJoin[{tmpDir, "absent"}]], ce[[2]]]];
(* a short write: a file-size limit of 16 KiB (python3 sets it), a valid earlier export at the path *)
Module[{py = Quiet[RunProcess[{"python3", "-c", "print(1)"}, "StandardOutput"]], f = FileNameJoin[{tmpDir, "short.wxf"}], before, out},
  If[!StringQ[py] || !FileExistsQ[kern], skip["short write (python3 or a kernel not found)"],
    quiet[ExportLikelihood[li, f]]; before = FileHash[f];
    Export[FileNameJoin[{tmpDir, "short.wl"}], StringRiffle[{"SetDirectory[" <> ToString[root, InputForm] <> "];",
      "Block[{Print}, Get[\"Maeli.m\"]];",
      "l = Block[{Print}, BuildLikelihood[\"LEP\", GetObservables[\"Current\", \"ZandWpole_ee\"], \"EFTtruncation\" -> \"Linear\"]];",
      "CheckAbort[ExportLikelihood[l, " <> ToString[f, InputForm] <> "], Print[\"ABORTED\"]];"}, "\n"], "Text"];
    out = RunProcess[{"python3", "-c", "import os,resource,signal,sys; resource.setrlimit(resource.RLIMIT_FSIZE,(16384,16384)); " <>
      "signal.signal(signal.SIGXFSZ,signal.SIG_IGN); os.execv(sys.argv[1],sys.argv[1:])", kern, "-script",
      FileNameJoin[{tmpDir, "short.wl"}]}, "StandardOutput"];
    report["ExportLikelihood: a write that stops short is an ERROR and the earlier file is kept",
      StringContainsQ[out, "incomplete"] && StringContainsQ[out, "ABORTED"] && FileHash[f] === before, out]]];
(* a likelihood run by Maeli and EWPO overrides: summed only with the same running settings *)
ov = {"MW" -> 0.01 CHD - 0.02 CHWB};
wO = bl["MW over", iso, "Overrides" -> ov]; wR = bl["MW over run", iso, "Overrides" -> ov, ro, "HiScale" -> 1000.];
report["Combine: an override likelihood and one run by Maeli is an ERROR", errQ[cap[DeltaChi2[{z1, wO}, {CHWB, CHD}, "Combine" -> True]], "high scale"]];
c7 = cap[DeltaChi2[{z1, wR}, {CHWB, CHD}, "Combine" -> True]];
report["control: the override built with the same \"HiScale\" and \"Coefficients\" combines, and its chi2 is unchanged",
  okQ[c7] && near[Chi2Function[wR, {CHWB, CHD}][0.001, -0.002], Chi2Function[wO, {CHWB, CHD}][0.001, -0.002], 10.^-12]];
(* ---- 8. flavor heads, shifts that cancel, files read held ---- *)
(* a flavor head defined by a string pattern: generated names (fresh kernel, cold memo) and names from the memo *)
If[!FileExistsQ[kern], skip["fresh-kernel check of a string pattern (no kernel found to start)"],
  out = child[{"Block[{Print}, Get[\"Maeli.m\"]];", "base = Block[{Print}, GetObservables[\"Current\", \"ZandWpole_ee\"]];",
    "b[] := BuildLikelihood[\"LEP\", base, \"EFTtruncation\" -> \"Linear\", \"FlavorSymmetry\" -> \"U2^5\", \"Verbose\" -> False];",
    "CHq1[s_String] := 0.01; CheckAbort[b[], Print[\"ABORTED\"]]; Clear[CHq1];",
    "l = Block[{Print}, b[]]; Print[\"COORD \", MemberQ[l[\"Variables\"], CHq1[\"ii\"]], \" CHI2 \", ToString[Chi2Function[l, {CHq1[\"ii\"]}][0.01], InputForm]];"}];
  report["a flavor head defined by a string pattern (CHq1[s_String] := 0.01): ERROR naming CHq1[\"ii\"], and after Clear the parameter is back",
    StringContainsQ[out, "ERROR: FlavorInvariants"] && StringContainsQ[out, "CHq1[\"ii\"]"] && StringContainsQ[out, "ABORTED"] &&
      StringContainsQ[out, "COORD True"] && StringContainsQ[out, "CHI2 19.7562970630"], out]];
CHq1[s_String] := 0.01;
c8 = cap[BuildLikelihood["U", base, "EFTtruncation" -> "Linear", "FlavorSymmetry" -> "U2^5"]];
c8b = cap[FlavorInvariants["U2^5"]];
Clear[CHq1];
report["the same with the symmetry's names in the memo: the build and FlavorInvariants are ERRORs",
  errQ[c8, "CHq1[\"ii\"] = 0.01"] && errQ[c8b, "CHq1[\"ii\"] = 0.01"], Join[c8[[2]], c8b[[2]]]];
u8 = bl["U", base, "FlavorSymmetry" -> "U2^5"];
report["control: after Clear the build has the parameter", MemberQ[u8["Variables"], CHq1["ii"]] &&
  near[Chi2Function[u8, {CHq1["ii"]}][0.01], 19.756297063052333]];
(* a model plane on which two shifts cancel exactly: MW is flat in x for {CHl3[1,1] -> x, CHl3[2,2] -> -x} *)
w8 = bl["MW", iso, "PertOrder" -> "LO"]; z8 = bl["AeLR", quiet[GetObservables["Current", "ZandWpole_ee", All, All, "AeLR"]], "PertOrder" -> "LO"];
map8 = {CHl3[1, 1] -> x8, CHl3[2, 2] -> -x8, CHe[1, 1] -> y8}; rg8 = Sequence[{x8, -0.03, 0.03}, {y8, -0.03, 0.03}];
c8 = cap[DeltaChi2[{w8, z8}, rg8, "Model" -> map8]];
g8 = quiet[DeltaChi2Plot[{w8, z8}, rg8, "Model" -> map8, "Filling" -> "Allowed", "TeX" -> False]];
report["call-time \"Model\" with shifts that cancel: MW has no dependence, one region is drawn (AeLR)",
  okQ[c8] && (#["Status"] & /@ c8[[1]]) === {"no dependence", "ok"} && Count[First[g8], _FilledCurve, Infinity] === 1,
  If[okQ[c8], #["Status"] & /@ c8[[1]], c8[[2]]]];
c8 = cap[DeltaChi2[{bl["MW", iso, "PertOrder" -> "LO", "Model" -> map8],
  bl["AeLR", quiet[GetObservables["Current", "ZandWpole_ee", All, All, "AeLR"]], "PertOrder" -> "LO", "Model" -> map8]}, rg8]];
report["the same with the model built (\"Model\" in BuildLikelihood)", okQ[c8] && (#["Status"] & /@ c8[[1]]) === {"no dependence", "ok"},
  If[okQ[c8], #["Status"] & /@ c8[[1]], c8[[2]]]];
c8 = cap[DeltaChi2[{w8, z8}, rg8, "Model" -> {CHl3[1, 1] -> x8, CHl3[2, 2] -> x8, CHe[1, 1] -> y8}]];
report["control: with shifts that add, both depend", okQ[c8] && (#["Status"] & /@ c8[[1]]) === {"ok", "ok"}];
(* the likelihood under a model, in a file of either format; the symbol of a symbolic scale in a .wxf file *)
m8 = bl["MW model", iso, "Model" -> {CHD -> yy8, CHWB -> zz8}];
Do[Module[{f = FileNameJoin[{tmpDir, "model8." <> ext}], ce, ci},
    quiet[ExportLikelihood[m8, f]];
    CHD = 0.1; ce = cap[ImportLikelihood[f]]; Clear[CHD];
    ci = cap[ImportLikelihood[f]];
    report["ImportLikelihood ." <> ext <> ": a coefficient of the likelihood under a model with a value is an ERROR (CHD = 0.1)",
      errQ[ce, "CHD = 0.1"], ce[[2]]];
    report["control: the clean import gives the same chi2 (." <> ext <> ")", okQ[ci] &&
      near[Chi2Function[ci[[1]], {yy8, zz8}][0.001, -0.002], Chi2Function[m8, {yy8, zz8}][0.001, -0.002], 10.^-12]]], {ext, {"m", "wxf"}}];
Module[{f = FileNameJoin[{tmpDir, "scale8.wxf"}], ce},
  quiet[ExportLikelihood[s7, f]]; sScale = 1000.; ce = cap[ImportLikelihood[f]]; Clear[sScale];
  report["ImportLikelihood .wxf: the symbol of a symbolic \"HiScale\" with a value is an ERROR", errQ[ce, "sScale = 1000."], ce[[2]]]];
(* what the guides say: a prior on one symbol in two inputs warns also with "Combine"; a symbol with a value in a
   literal "Model" rule is replaced by that value (here another parameter) *)
c8 = cap[DeltaChi2[{AddPriors[w8, {CHD -> 0.1}], AddPriors[z8, {CHD -> 0.1}]}, {CHD, CHWB}, "Combine" -> True]];
report["Combine: a prior on one symbol in two inputs is a WARNING", c8[[1]] =!= $Aborted &&
  AnyTrue[c8[[2]], StringContainsQ[#, "WARNING"] && StringContainsQ[#, "prior"] &], c8[[2]]];
yy8 = zz8; m8b = bl["MW", iso, "Model" -> {CHD -> yy8, CHWB -> zz8}]; Clear[yy8];
report["documented: yy = zz before a build makes the rule CHD -> zz (one parameter)",
  m8b["Options"]["Model"] === {CHD -> zz8, CHWB -> zz8} && m8b["Variables"] === {zz8}];
(* ---- 9. LHC blocks of both eras in one sum ---- *)
c9 = cap[BuildLikelihood["4top both", GetObservables[All, "Top_LHC", "4top"], "BuildPullTable" -> False]];
report["BuildLikelihood: the four-top Run 2 measurement with its HL-LHC projection is an ERROR", errQ[c9, "both eras"], c9[[2]]];
c9 = cap[BuildLikelihood["4top isolated both", Join[GetObservables["Current", All, All, All, "LHC_tttt_13TeV"],
  GetObservables["Future", All, All, All, "LHC_tttt_13TeV_proj"]], "BuildPullTable" -> False]];
report["BuildLikelihood: the four-top observables of both eras, isolated, are an ERROR", errQ[c9, "both eras"], c9[[2]]];
t9c = bl["4top now", GetObservables["Current", "Top_LHC", "4top"]];
t9f = bl["4top HL-LHC", GetObservables["Future", "Top_LHC", "4top"]];
report["MergeLikelihoods: the two four-top eras is an ERROR", errQ[cap[MergeLikelihoods[{t9c, t9f}]], "both eras"]];
report["Combine: the two four-top eras is an ERROR (DeltaChi2)",
  errQ[cap[DeltaChi2[{t9c, t9f}, {CG, CHG}, "Combine" -> True]], "both eras"]];
report["Combine: the same in DeltaChi2Plot",
  errQ[cap[DeltaChi2Plot[{t9c, t9f}, {CG, -1, 1}, {CHG, -1, 1}, "Combine" -> True]], "both eras"]];
c9 = cap[SingleOperatorBounds[{t9c, t9f}, {CG}]];
report["control: the two eras side by side in SingleOperatorBounds", okQ[c9] &&
  (#["Status"] & /@ Flatten[{c9[[1]]}]) === {"ok", "ok"}, c9[[2]]];
report["control: the two eras side by side in DeltaChi2 (no \"Combine\")", okQ[cap[DeltaChi2[{t9c, t9f}, {CG, CHG}]]]];
(* LEP/SLD with FCC-ee (different machines): allowed, = the sum of the two eras built apart *)
z9 = cap[BuildLikelihood["GamZ both", GetObservables[All, All, All, All, "GamZ"], "EFTtruncation" -> "Linear",
      "BuildPullTable" -> False, "SymbolicChi2" -> False]];
z9c = bl["GamZ LEP", GetObservables["Current", All, All, All, "GamZ"]]; z9f = bl["GamZ FCC-ee", GetObservables["Future", All, All, All, "GamZ"]];
report["control: LEP + FCC-ee GamZ builds, chi2 = the sum of the eras", okQ[z9] &&
  near[Chi2Function[z9[[1]], {CHD, CHWB}][0.01, -0.02],
       Chi2Function[z9c, {CHD, CHWB}][0.01, -0.02] + Chi2Function[z9f, {CHD, CHWB}][0.01, -0.02], 10.^-12], z9[[2]]];
report["control: LEP and FCC-ee GamZ combined in a plane", okQ[cap[DeltaChi2[{z9c, z9f}, {CHD, CHWB}, "Combine" -> True]]]];
(* LHC of one era with e+e- of the other: allowed both ways, in a build and in a merge *)
report["control: Current pole data + the HL-LHC four-top block build together",
  okQ[cap[BuildLikelihood["LEP + 4top HL-LHC", Join[GetObservables["Current", "ZandWpole_ee"], GetObservables["Future", "Top_LHC", "4top"]],
    "EFTtruncation" -> "Linear", "BuildPullTable" -> False, "SymbolicChi2" -> False]]]];
report["control: the Run 2 four-top block merged with FCC-ee GamZ", okQ[cap[MergeLikelihoods[{t9c, z9f}]]]];

(* ---- 10. inputs ---- *)
s10 = quiet[BuildLikelihood["LEP", GetObservables["Current", "ZandWpole_ee"], "EFTtruncation" -> "Linear", "SymbolicChi2" -> False]];
report["EvalPullTable: a misspelt name (CHDD) is an ERROR naming CHD", errQ[cap[EvalPullTable[s10, {CHDD -> 0.001}]], "did you mean CHD"]];
report["EvalPullTable: the same in \"Reference\"", errQ[cap[EvalPullTable[s10, {CHD -> 0.001}, "Reference" -> {CHDD -> 0.}]], "CHDD"]];
report["ConstrainingObs: a misspelt name is an ERROR", errQ[cap[ConstrainingObs[s10, {CHDD -> 0.001}]], "CHDD"]];
c10 = cap[EvalPullTable[s10, {CHD -> 0.001, CuG[3, 3] -> 1.}]];
report["control: a coefficient the likelihood lacks is allowed (a common point)", okQ[c10] &&
  c10[[1]] === quiet[EvalPullTable[s10, {CHD -> 0.001}]], c10[[2]]];
report["control: an SM-input shift is allowed", okQ[cap[EvalPullTable[s10, {SMP["dmt"] -> 0.001}]]]];
report["control: \"AllowAbsent\" -> True accepts any name", okQ[cap[EvalPullTable[s10, {zz10 -> 1.}, "AllowAbsent" -> True]]]];
report["control: the corrected name gives other rows than the SM point",
  quiet[EvalPullTable[s10, {CHD -> 0.001}]] =!= quiet[EvalPullTable[s10, {}]]];
m10 = quiet[BuildLikelihood["MW model", GetObservables["Current", "ZandWpole_ee", All, All, "MW"], "EFTtruncation" -> "Linear",
  "SymbolicChi2" -> False, "Model" -> {CHD -> -yy10^2}]];
report["EvalPullTable on a model likelihood: a misspelt parameter is an ERROR", errQ[cap[EvalPullTable[m10, {yy11 -> 0.1}]], "yy11"]];
report["control: its parameter is a name of the point", okQ[cap[EvalPullTable[m10, {yy10 -> 0.1}]]]];
(* a custom observable of two independent bins, 1.1 +- 0.1 against an SM value of 1 *)
quiet[AssociateTo[BSMShiftTable, "GuardObs10" -> <|"LO" -> <|"Linear" -> {0.1 CHD, 0.1 CHD}, "Quadratic" -> {0, 0}|>|>];
  RegisterObs["GuardObs10", <|"Label" -> "GuardObs10", "Class" -> "GuardClass", "Subclass" -> "g", "Subclasses" -> {"g"},
    "NBins" -> 2, "SMValue" -> <|"LO" -> {1., 1.}, "NLO" -> {1., 1.}, "best" -> {1., 1.}|>, "Scale" -> {125., 125.},
    "ThCorrMat" -> IdentityMatrix[2], "BSMShift" -> BSMShiftTable["GuardObs10"],
    "Measurements" -> <|"GuardExp" -> <|"Central" -> {1.1, 1.1}, "ExpErr" -> {0.1, 0.1}, "ThErr" -> {0., 0.}|>|>|>]];
g10 = {<|"Era" -> "Current", "Class" -> "GuardClass", "Subclass" -> "g", "Subclasses" -> {"g"}, "Name" -> "GuardObs10",
  "Observables" -> {"GuardObs10"}, "Experiment" -> "GuardExp"|>};
chi0[l_] := Chi2Function[l, {CHD}][0.];
(* bl without silencing Print, so that cap sees the ERROR *)
blv[n_, data_, opts___] := BuildLikelihood[n, data, "EFTtruncation" -> "Linear", "BuildPullTable" -> False, "SymbolicChi2" -> False, opts];
c10 = cap[bl["g", g10, "PertOrder" -> "LO", "DataOverrides" -> {{"GuardObs10", "CorrMat"} -> {{1, 0.8}, {0.8, 1}}}]];
report["a CorrMat override the registry does not store is used (chi2 1/0.9, not 2)", okQ[c10] && near[chi0[c10[[1]]], 1/0.9], c10[[2]]];
report["control: without it chi2 = 2", near[chi0[bl["g", g10, "PertOrder" -> "LO"]], 2.]];
report["a StatCorrMat override when every measurement has ExpErr is an ERROR",
  errQ[cap[blv["g", g10, "PertOrder" -> "LO", "DataOverrides" -> {{"GuardObs10", "StatCorrMat"} -> {{1, 0.8}, {0.8, 1}}}]], "would not be used"]];
l10 = SelectFirst[quiet[GetObservables["Current", "AbovePole_ee", "difermion"]], #["Name"] === "LEP2-ff-combined" &];
report["an observable's CorrMat override in a block with its own CorrMat is an ERROR",
  errQ[cap[blv["b", {l10}, "DataOverrides" -> {{"LEP2_sigma_qq", "CorrMat"} -> IdentityMatrix[12]}]], "differ from those the block"]];
report["control: the same override on the observable isolated",
  okQ[cap[bl["b", quiet[GetObservables["Current", "AbovePole_ee", "difermion", All, "LEP2_sigma_qq"]],
    "DataOverrides" -> {{"LEP2_sigma_qq", "CorrMat"} -> IdentityMatrix[12]}]]]];
d10 = quiet[GetObservables["Current", "ZandWpole_ee", All, {"ZUC-LEP", "ZUC-SLD"}]];
report["two different blocks with one name are an ERROR naming the keys that differ",
  errQ[cap[blv["X", Append[#, "Name" -> "X"] & /@ d10]], "differ in Experiment, Observables"]];
report["control: the same blocks given twice count once", near[chi0[bl["d", Join[d10, d10]]], chi0[bl["d", d10]], 10.^-14]];
w10 = quiet[GetObservables["Current", "ZandWpole_ee", All, All, "MW"]];
report["a variance in place of a correlation (MW, 0.008^2) is an ERROR",
  errQ[cap[blv["mw", w10, "DataOverrides" -> {{"MW", "CorrMat"} -> {{0.008^2}}}]], "not a correlation matrix"]];
report["a correlation above 1 is an ERROR",
  errQ[cap[blv["g", g10, "PertOrder" -> "LO", "DataOverrides" -> {{"GuardObs10", "CorrMat"} -> {{1, 1.2}, {1.2, 1}}}]], "outside [-1, 1]"]];
report["control: a fully correlated theory matrix (semidefinite) is allowed",
  okQ[cap[bl["g", g10, "PertOrder" -> "LO", "DataOverrides" -> {{"GuardObs10", "ThCorrMat"} -> {{1, 1}, {1, 1}}}]]]];

Quiet[DeleteDirectory[tmpDir, DeleteContents -> True]];

(* ---- 10b. more inputs ---- *)
report["EvalPullTable: a component that is not independent (Cll[2,1,1,2]) is an ERROR naming Cll[1, 2, 2, 1]",
  errQ[cap[EvalPullTable[s10, {Cll[2, 1, 1, 2] -> 0.01}]], "did you mean Cll[1, 2, 2, 1]"]];
report["... and the hint of a component of two different currents is its conjugate (Clq1[2,1,1,3] -> Clq1[1, 2, 3, 1])",
  errQ[cap[EvalPullTable[s10, {Clq1[2, 1, 1, 3] -> 0.01}]], "did you mean Clq1[1, 2, 3, 1]"]];
report["control: the independent component Cll[1,2,2,1] moves the rows",
  quiet[EvalPullTable[s10, {Cll[1, 2, 2, 1] -> 0.01}]] =!= quiet[EvalPullTable[s10, {}]]];
report["EvalPullTable: a variable's name in another context is an ERROR", errQ[cap[EvalPullTable[s10, {DsixTools`CHD -> 0.01}]], "another context"]];
b10 = l10; chiB = Chi2Function[bl["b", {b10}], {CHD}][0.];
report["control: an override equal to the block's matrix is accepted (GamZ {{1.}} in Z1-LEP)",
  okQ[cap[blv["LEP-half-err", GetObservables["Current", "ZandWpole_ee"], "DataOverrides" -> {{"AeLR", "Measurements", "LEP", "ExpErr"} -> {0.0049/2}, {"GamZ", "CorrMat"} -> {{1.}}}]]]];
report["control: a ThCorrMat override in a block with its own CorrMat acts",
  With[{c = cap[blv["b", {b10}, "DataOverrides" -> {{"LEP2_sigma_qq", "ThCorrMat"} -> IdentityMatrix[12]}]]},
    okQ[c] && !near[Chi2Function[c[[1]], {CHD}][0.], chiB]]];
lc10 = bl["clean", {b10}];
sv10 = ObsRegistry["LEP2_sigma_qq"];
ObsRegistry["LEP2_sigma_qq"] = <|sv10, "CorrMat" -> IdentityMatrix[12]|>;
report["a stored observable CorrMat that differs from its block's is an ERROR (a build)", errQ[cap[blv["e", {b10}]], "differ from those the block"]];
report["... and in a replay (BuildPullTable)", errQ[cap[BuildPullTable[lc10]], "differ from those the block"]];
ObsRegistry["LEP2_sigma_qq"] = sv10;
report["control: restored, the block builds", okQ[cap[blv["b", {b10}]]]];
quiet[AssociateTo[BSMShiftTable, "GuardObs11" -> BSMShiftTable["GuardObs10"]];
  RegisterObs["GuardObs11", <|ObsRegistry["GuardObs10"], "Label" -> "GuardObs11", "BSMShift" -> BSMShiftTable["GuardObs11"],
    "CorrMat" -> {{1, 0.3}, {0.3, 0.01}}|>]];
report["a correlation matrix registered after the load is checked at the build",
  errQ[cap[blv["g", {<|First[g10], "Name" -> "GuardObs11", "Observables" -> {"GuardObs11"}|>}, "PertOrder" -> "LO"]], "not a correlation matrix"]];
report["the same block twice with its keys in another order counts once",
  With[{d = First[d10]}, near[chi0[bl["k", {d, KeySort[d]}]], chi0[bl["k", {d}]], 10.^-14]]];
quiet[AssociateTo[BSMShiftTable, "GuardObs12" -> BSMShiftTable["GuardObs10"]];
  RegisterObs["GuardObs12", <|"Label" -> "GuardObs12", "Class" -> "GuardClass", "Subclass" -> "g", "Subclasses" -> {"g"},
    "NBins" -> 2, "SMValue" -> <|"LO" -> {1., 1.}, "NLO" -> {1., 1.}, "best" -> {1., 1.}|>, "Scale" -> {125., 125.},
    "ThCorrMat" -> IdentityMatrix[2], "BSMShift" -> BSMShiftTable["GuardObs12"],
    "Measurements" -> <|"GuardExp" -> <|"Central" -> {1.1, 1.1}, "StatErr" -> {0.06, 0.06}, "SystErr" -> {0.08, 0.08},
      "ThErr" -> {0., 0.}|>|>|>]];
g12 = {<|First[g10], "Name" -> "GuardObs12", "Observables" -> {"GuardObs12"}|>};
report["a CorrMat and a StatCorrMat override of one observable is an ERROR",
  errQ[cap[blv["s", g12, "PertOrder" -> "LO", "DataOverrides" -> {{"GuardObs12", "CorrMat"} -> {{1, 0.5}, {0.5, 1}},
    {"GuardObs12", "StatCorrMat"} -> {{1, 0.5}, {0.5, 1}}}]], "Give one form"]];
report["control: a StatCorrMat override alone acts on a split observable",
  With[{c = cap[blv["s", g12, "PertOrder" -> "LO", "DataOverrides" -> {{"GuardObs12", "StatCorrMat"} -> {{1, 0.5}, {0.5, 1}}}]]},
    okQ[c] && !near[chi0[c[[1]]], chi0[bl["s", g12, "PertOrder" -> "LO"]]]]];

(* ---- 10c. a call of BuildLikelihood / BuildPullTable that matches no definition is an ERROR (it does not come
   back unevaluated) ---- *)
blk10c = quiet[GetObservables["Current", "ZandWpole_ee", "W_pole"]];
report["BuildLikelihood without a name is an ERROR", errQ[cap[BuildLikelihood[blk10c]], "BuildLikelihood"]];
report["BuildLikelihood with a Symbol as name is an ERROR", errQ[cap[BuildLikelihood[someName10c, blk10c]], "BuildLikelihood"]];
report["BuildLikelihood with a stray argument is an ERROR", errQ[cap[BuildLikelihood["x", blk10c, 42]], "BuildLikelihood"]];
report["BuildLikelihood with an empty option list spliced by Sequence @@ builds with the defaults",
  quiet[BuildLikelihood["x", blk10c, Sequence @@ {}]]["Variables"] === quiet[BuildLikelihood["x", blk10c]]["Variables"]];
report["BuildPullTable[42] is an ERROR", errQ[cap[BuildPullTable[42]], "BuildPullTable"]];
report["control: the same blocks build, with options given as a list variable and through Apply",
  With[{o = {"EFTtruncation" -> "Linear"}},
   okQ[cap[BuildLikelihood["x", blk10c, o]]] && okQ[cap[BuildLikelihood @@ Join[{"x", blk10c}, o]]] && okQ[cap[BuildLikelihood["x", blk10c]]]]];

(* ---- 12. the K-factor lift of the normalized t tbar shapes ---- *)
tt12 = quiet[GetObservables["Current", "Top_LHC", "tt"]];
shp12 = {"CMS_tt_13TeV_137ifb_Ytt_shape", "CMS_tt_13TeV_137ifb_cosTheta_shape"};
tab12[o_, key_, tr_] := With[{e = If[key === "Lifted", ObsRegistry[o]["BSMShift"]["Lifted"]["NLO"], ObsRegistry[o]["BSMShift"]["NLO"]]},
  If[tr === "Linear", e["Linear"], e["Linear"] + e["Quadratic"]]];
ovr12[key_, tr_] := Table[o -> tab12[o, key, tr], {o, shp12}];
b12[opts___] := quiet[BuildLikelihood["t", tt12, "BuildPullTable" -> False, "SymbolicChi2" -> False, opts]];
(* two likelihoods with the same coordinates and the same chi2 at four random points *)
same12[l1_, l2_] := Module[{v = l1["Variables"], f1, f2}, SeedRandom[1212];
  f1 = Chi2Function[l1, v]; f2 = Chi2Function[l2, v];
  Sort[v] === Sort[l2["Variables"]] && AllTrue[Table[RandomReal[{-1, 1}, Length[v]], {4}], near[f1[#], f2[#], 10.^-10] &]];
report["BSMKFactorLift with \"Best\": the shapes use their \"Lifted\" table (= that table as an override)",
  same12[b12["BSMKFactorLift" -> True], b12["BSMKFactorLift" -> True, "Overrides" -> ovr12["Lifted", "Quadratic"]]]];
report["the same with \"EFTtruncation\" -> \"Linear\" (the linear part of the lifted table)",
  same12[b12["BSMKFactorLift" -> True, "EFTtruncation" -> "Linear"],
    b12["BSMKFactorLift" -> True, "EFTtruncation" -> "Linear", "Overrides" -> ovr12["Lifted", "Linear"]]]];
report["control: the lift changes the shapes (lifted and default tables differ)",
  !same12[b12["BSMKFactorLift" -> True], b12["BSMKFactorLift" -> True, "Overrides" -> ovr12["NLO", "Quadratic"]]]];
report["control: without the lift the shapes use their default table",
  same12[b12[], b12["Overrides" -> ovr12["NLO", "Quadratic"]]]];
report["control: with \"SMPredictions\" -> \"OrderMatched\" the lift does nothing (K = 1, default tables)",
  same12[b12["BSMKFactorLift" -> True, "SMPredictions" -> "OrderMatched"], b12["SMPredictions" -> "OrderMatched"]]];
Module[{o = First[shp12], save, put},
  save = ObsRegistry[o]; put[sh_] := (ObsRegistry[o] = <|save, "BSMShift" -> sh|>);
  put[<|save["BSMShift"], "Lifted" -> KeyDrop[save["BSMShift"]["Lifted"], "LO"]|>];
  c12 = cap[BuildLikelihood["t", tt12, "BSMKFactorLift" -> True, "BuildPullTable" -> False]];
  report["a \"Lifted\" table without the order LO is an ERROR naming the observable",
    errQ[c12, o] && said[c12[[2]], "malformed"], c12[[2]]];
  put[<|save["BSMShift"], "Lifted" -> <|save["BSMShift"]["Lifted"], "NLO" -> <|save["BSMShift"]["Lifted"]["NLO"],
      "Linear" -> Most[save["BSMShift"]["Lifted"]["NLO"]["Linear"]]|>|>|>];
  c12 = cap[BuildLikelihood["t", tt12, "BSMKFactorLift" -> True, "BuildPullTable" -> False]];
  report["a \"Lifted\" part of the wrong length is an ERROR naming the observable",
    errQ[c12, o] && said[c12[[2]], "9 entries"], c12[[2]]];
  report["control: without the lift (or with \"OrderMatched\") the malformed table is not read",
    okQ[cap[BuildLikelihood["t", tt12, "BuildPullTable" -> False]]] &&
    okQ[cap[BuildLikelihood["t", tt12, "BSMKFactorLift" -> True, "SMPredictions" -> "OrderMatched", "BuildPullTable" -> False]]]];
  ObsRegistry[o] = save];
report["control: the table restored, the lift builds", okQ[cap[b12["BSMKFactorLift" -> True]]]];

(* ---- 13. the default of "EFTtruncation" is "Linear" ---- *)
report["the engine's default of \"EFTtruncation\" is \"Linear\" (Options[BuildLikelihood] after the load)",
  engineTrunc13 === {"EFTtruncation" -> "Linear"}, engineTrunc13];
SetOptions[BuildLikelihood, Sequence @@ engineTrunc13];   (* the engine's own default for this section *)
b13[n_, data_, opts___] := quiet[BuildLikelihood[n, data, "BuildPullTable" -> False, opts]];
hc13 = quiet[GetObservables["Current", "Higgs_LHC"]];
(* bit for bit: arrays, variables, symbolic chi2, options, and the chi2 of the arrays at a seeded point *)
same13[l1_, l2_] := Module[{v = l1["Variables"], pt}, SeedRandom[1313]; pt = RandomReal[{-0.5, 0.5}, Length[v]];
  l1["Arrays"] === l2["Arrays"] && v === l2["Variables"] && l1["Chi2"] === l2["Chi2"] && l1["Options"] === l2["Options"] &&
    Chi2Function[l1, v][pt] === Chi2Function[l2, v][pt]];
Do[Module[{d = c[[2]], l0, lL},
    l0 = b13[c[[1]], d]; lL = b13[c[[1]], d, "EFTtruncation" -> "Linear"];
    report["default build = explicit \"Linear\" build, to the last bit, stamped \"Linear\": " <> c[[1]],
      same13[l0, lL] && l0["Options"]["EFTtruncation"] === "Linear", {Length[l0["Variables"]], l0["Options"]["EFTtruncation"]}]],
  {c, {{"LEP", base}, {"Current Higgs_LHC", hc13}, {"Current Top_LHC tt", tt12}}}];
q13 = b13["tt quadratic", tt12, "EFTtruncation" -> "Quadratic"]; d13 = b13["tt", tt12];
report["control: the explicit \"Quadratic\" build differs (t tbar: 96 coordinates against 61)",
  Length[q13["Variables"]] === 96 && Length[d13["Variables"]] === 61, Length /@ {q13["Variables"], d13["Variables"]}];
(* the pull rows of a replay against those of a build with pull rows, at a seeded point in the quadratic coordinates *)
pt13 = (SeedRandom[1314]; Thread[q13["Variables"] -> RandomReal[{-0.3, 0.3}, Length[q13["Variables"]]]]);
ept13[l_] := SortBy[quiet[EvalPullTable[l, pt13]], First];
nearRows13[a_, b_] := Length[a] === Length[b] && a[[All, 1]] === b[[All, 1]] &&
  And @@ MapThread[near[#1, #2, 10.^-10] &, {Select[Flatten[Values /@ a], NumericQ], Select[Flatten[Values /@ b], NumericQ]}];
eL13 = ept13[quiet[BuildLikelihood["tt lin pulls", tt12, "EFTtruncation" -> "Linear"]]];
eQ13 = ept13[quiet[BuildLikelihood["tt quad pulls", tt12, "EFTtruncation" -> "Quadratic"]]];
report["BuildPullTable replays a default build as linear (its rows = those of an explicit \"Linear\" build)",
  nearRows13[ept13[quiet[BuildPullTable[d13]]], eL13] && !nearRows13[eL13, eQ13]];
s13 = LikelihoodObject[<|Normal[q13], "Options" -> KeyDrop[q13["Options"], "EFTtruncation"]|>];
report["a likelihood whose stamps lack \"EFTtruncation\" replays as quadratic",
  !KeyExistsQ[s13["Options"], "EFTtruncation"] && nearRows13[ept13[quiet[BuildPullTable[s13]]], eQ13]];
m13 = cap[MergeLikelihoods[{b13["Z", zp], b13["W", wp, "EFTtruncation" -> "Quadratic"]}]];
report["MergeLikelihoods: a default build with an explicit \"Quadratic\" one is the WARNING of mixed truncations",
  m13[[1]] =!= $Aborted && AnyTrue[m13[[2]], StringContainsQ[#, "WARNING"] && StringContainsQ[#, "mixed EFTtruncation"] &], m13[[2]]];
m13 = cap[MergeLikelihoods[{b13["Z", zp], b13["W", wp]}]];
report["control: two default builds merge without it, the merge stamped \"Linear\"",
  okQ[m13] && !said[m13[[2]], "mixed EFTtruncation"] && m13[[1]]["Options"]["EFTtruncation"] === "Linear", m13[[2]]];
(* the empty likelihood, the fold base, is stamped like the default *)
report["MergeLikelihoods[{}] is stamped \"Linear\"", quiet[MergeLikelihoods[{}]]["Options"]["EFTtruncation"] === "Linear"];
z13 = b13["Z", zp]; w13 = b13["W", wp];
f13 = cap[Fold[MergeLikelihoods[{#1, #2}] &, MergeLikelihoods[{}], {z13, w13}]];
d13m = quiet[MergeLikelihoods[{z13, w13}]];
report["a fold of default builds onto MergeLikelihoods[{}]: no WARNING, stamped \"Linear\", the chi^2 of the direct merge",
  okQ[f13] && !said[f13[[2]], "mixed EFTtruncation"] && f13[[1]]["Options"]["EFTtruncation"] === "Linear" &&
    Module[{v = d13m["Variables"], pt}, SeedRandom[1315]; pt = RandomReal[{-0.5, 0.5}, Length[v]];
      near[Chi2Function[f13[[1]], v][pt], Chi2Function[d13m, v][pt], 10.^-12]], f13[[2]]];
f13 = cap[Fold[MergeLikelihoods[{#1, #2}] &, MergeLikelihoods[{}],
  {b13["Z", zp, "EFTtruncation" -> "Quadratic"], b13["W", wp, "EFTtruncation" -> "Quadratic"]}]];
report["control: a fold of quadratic builds onto it is the WARNING of mixed truncations, tagged \"Quadratic\"",
  f13[[1]] =!= $Aborted && said[f13[[2]], "mixed EFTtruncation"] && f13[[1]]["Options"]["EFTtruncation"] === "Quadratic", f13[[2]]];
(* a likelihood without the stamp counts as quadratic in the tag of a merge too, not only in its WARNING *)
m13 = cap[MergeLikelihoods[{s13, z13}]];
report["MergeLikelihoods: an input without the stamp and a default build: the WARNING and the tag \"Quadratic\"",
  m13[[1]] =!= $Aborted && said[m13[[2]], "mixed EFTtruncation"] && m13[[1]]["Options"]["EFTtruncation"] === "Quadratic", m13[[2]]];
(SetOptions[BuildLikelihood, "EFTtruncation" -> "Quadratic"]; SetOptions[SingleOperatorBounds, "Details" -> True]);   (* back to this file's default *)

(* ---- 14. the point as the third argument; the constant Hessian ---- *)
v14 = {CuG[3, 3], CHG, CuH[3, 3]}; p14 = {0.01, -0.002, 0.3}; hf14 = quiet[GetObservables["Future", "Higgs_LHC"]];
l14 = b13["Higgs linear", hf14, "EFTtruncation" -> "Linear"]; q14 = b13["Higgs quadratic", hf14, "EFTtruncation" -> "Quadratic"];
fns14 = {Chi2Function, Chi2Gradient, Chi2Hessian};
h14 = Chi2Hessian[l14, v14]; qf14 = Chi2QuadraticForm[l14, v14];
report["a chi2 that is quadratic in the variables: Chi2Hessian[lik, vars] is a matrix, twice that of Chi2QuadraticForm",
  MatrixQ[h14, NumericQ] && Max[Abs[h14 - 2 qf14["Matrix"]]] <= 10.^-12 Max[Abs[h14]], h14];
report["... the same matrix at every point, also with a symbol in it", Chi2Hessian[l14, v14, p14] === h14 &&
  Chi2Hessian[l14, v14, {0, 0, 0}] === h14 && Chi2Hessian[l14, v14, {x14, 0, 0}] === h14];
report["... and D of Chi2Slice", Max[Abs[h14 - D[Chi2Slice[l14, v14], {v14, 2}]]] <= 10.^-12 Max[Abs[h14]]];
report["chi2 and gradient at a point = the quadratic form there",
  near[Chi2Function[l14, v14, p14], qf14["Constant"] + qf14["Linear"] . p14 + p14 . qf14["Matrix"] . p14] &&
  Max[Abs[Chi2Gradient[l14, v14, p14] - qf14["Linear"] - 2 qf14["Matrix"] . p14]] <= 10.^-9 Max[Abs[h14 . p14]]];
report["a quadratic truncation: Chi2Hessian without a point is a function, and changes from point to point",
  Head[Chi2Hessian[q14, v14]] === MaeliFunction && MatrixQ[Chi2Hessian[q14, v14, p14], NumericQ] &&
  Max[Abs[Chi2Hessian[q14, v14, p14] - Chi2Hessian[q14, v14, {0, 0, 0}]]] > 1.];
report["the point form = the call of the function, to the last bit (linear and quadratic truncation)",
  And @@ Flatten[Table[f[l, v14, p14] === If[Head[f[l, v14]] === MaeliFunction, f[l, v14][p14], f[l, v14]],
    {f, fns14}, {l, {l14, q14}}]]];
report["... with options, after the point or before it, and on a LikelihoodObject",
  Chi2Function[l14, {CuG[3, 3]}, {0.01}, "Fixed" -> {CHG -> 0.001}] === Chi2Function[l14, {CuG[3, 3]}, "Fixed" -> {CHG -> 0.001}][0.01] &&
  near[Chi2Function[l14, {CuG[3, 3]}, {0.01}, "Fixed" -> {CHG -> 0.001}], Chi2Function[l14, {CuG[3, 3], CHG}, {0.01, 0.001}]] &&
  Chi2Function[l14, {CuG[3, 3], Cnone14}, {0.01, 5.}, "AllowAbsent" -> True] === Chi2Function[l14, {CuG[3, 3]}, {0.01}] &&
  Chi2Function[l14, {CuG[3, 3]}, {"Fixed" -> {CHG -> 0.001}}][0.01] === Chi2Function[l14, {CuG[3, 3]}, {0.01}, "Fixed" -> {CHG -> 0.001}]];
report["the quadratic truncation with a fixed value: the Hessian at the point depends on it",
  Max[Abs[Chi2Hessian[q14, {CuG[3, 3]}, {0.}, "Fixed" -> {CHG -> 0.01}] - Chi2Hessian[q14, {CuG[3, 3]}, {0.}]]] > 1.];
report["a symbol among the values: unevaluated until it is a number",
  And @@ Table[Head[Head[f[q14, v14, {x14, 0, 0}]]] === MaeliFunction &&
    (f[q14, v14, {x14, 0, 0}] /. x14 -> 0.01) === f[q14, v14, {0.01, 0, 0}], {f, fns14}]];
Module[{s1, s2, g, w = {CHD, CHWB}, l = b13["LEP linear", base, "EFTtruncation" -> "Linear"], x, y, z},
  s1 = -Inverse[Chi2Hessian[l, w]] . Chi2Gradient[l, w, {0, 0}];
  s2 = Quiet[FindMinimum[Chi2Function[l, w, {x, y}], {{x, 0.}, {y, 0.}}]];
  g = Quiet[FindMinimum[Chi2Function[l, w][z], {z, {0., 0.}}, Gradient :> Chi2Gradient[l, w][z],
    Method -> {"Newton", "Hessian" :> Chi2Hessian[l, w, z]}]];
  report["one Newton step with the constant Hessian, FindMinimum on the point form and the minimizer of the User Guide: one minimum",
    Max[Abs[Chi2Gradient[l, w, s1]]] < 10.^-6 && near[s2[[1]], Chi2Function[l, w, s1], 10.^-8] && near[g[[1]], Chi2Function[l, w, s1], 10.^-10] &&
    Max[Abs[(z /. g[[2]]) - s1]] < 10.^-8, {s1, s2, g}]];
(* a model: constant when the rules are affine in the listed parameters *)
Module[{ml = b13["m", base, "EFTtruncation" -> "Linear", "Model" -> {CHD -> -a14, CHWB -> a14/10 + c14 d14}], h},
  h = Chi2Hessian[ml, {a14}];
  report["a model: the matrix when the rules are affine in the listed parameters (the others fixed), = 2 F of Chi2QuadraticForm",
    MatrixQ[h] && Max[Abs[h - 2 Chi2QuadraticForm[ml, {a14}]["Matrix"]]] <= 10.^-12 Max[Abs[h]] &&
    MatrixQ[Chi2Hessian[ml, {a14, c14}, "Fixed" -> {d14 -> 0.5}]] && Head[Chi2Hessian[ml, {a14, c14, d14}]] === MaeliFunction &&
    Chi2Hessian[ml, {a14, c14, d14}, {0.1, 0.2, 0.3}] === Chi2Hessian[ml, {a14, c14, d14}][0.1, 0.2, 0.3]]];
Do[With[{n = SymbolName[f]},
    report[n <> ": a wrong number of values is an ERROR", errQ[cap[f[l14, v14, {0.1, 0.2}]], "2 value(s) for 3 variable(s)"]];
    report[n <> ": a point given as rules is an ERROR that says how to give it", errQ[cap[f[l14, v14, {CHG -> 0.1}]], "has rules"] &&
      errQ[cap[f[l14, v14, {0.1, CHG -> 0.1, 0}]], "has rules"]];
    report[n <> ": values that are not real, finite numbers are an ERROR",
      AllTrue[{I, Infinity, Indeterminate, "a", {1, 2}}, errQ[cap[f[l14, v14, {0.1, #, 0}]], "real, finite"] &]];
    report[n <> ": a misspelt option is an ERROR with and without a point", errQ[cap[f[l14, v14, p14, "Fixd" -> {}]], "\"Fixed\""] &&
      errQ[cap[f[l14, v14, {"Fixd" -> {}}]], "\"Fixed\""]];
    report[n <> ": an unknown coefficient is an ERROR with a point too", errQ[cap[f[l14, {CHG, CHGG}, {0.1, 0.}]], "not variables"]]],
  {f, fns14}];

(* ---- 15. the short form of SingleOperatorBounds and the likelihood object ---- *)
l15 = quiet[BuildLikelihood["pole15", GetObservables["Current", "ZandWpole_ee"], "EFTtruncation" -> "Linear"]];
b15 = quiet[SingleOperatorBounds[l15, {CHD, CHWB}, "Details" -> False]];
d15 = quiet[SingleOperatorBounds[l15, {CHD, CHWB}, "Details" -> True]];
report["bounds: one likelihood gives an association keyed by the coefficient", AssociationQ[b15] && Keys[b15] === {CHD, CHWB}, b15];
report["bounds: a plain bound holds Interval, EffScale, Observables and no Status",
  Keys[b15[CHD]] === {"Interval", "EffScale", "Observables"}, Keys[b15[CHD]]];
report["bounds: the short entry agrees with the full row", AllTrue[Transpose[{Values[b15], d15}],
  #[[1]]["Interval"] === {#[[2]]["Lower"], #[[2]]["Upper"]} && #[[1]]["EffScale"] === #[[2]]["EffScale"] &&
  #[[1]]["Observables"] === {#[[2]]["ObservableLower"], #[[2]]["ObservableUpper"]} &]];
m15 = quiet[BuildLikelihood["mass15", GetObservables["Current", "ZandWpole_ee"], "Model" -> {CHD -> -(1000/mM)^2/4}]];
report["bounds: a limit on a mass names no observable at infinity: None in the short form, Missing[\"NoBound\"] in the full row",
  With[{s = quiet[SingleOperatorBounds[m15, {mM}, "Details" -> False]][mM], f = First[quiet[SingleOperatorBounds[m15, {mM}, "Details" -> True]]]},
   s["Interval"][[2]] === Infinity && s["Observables"] === {f["ObservableLower"], None} && StringQ[f["ObservableLower"]] &&
   f["ObservableUpper"] === Missing["NoBound"]]];
report["bounds: the full rows name the scales EffScale, EffScaleLower, EffScaleUpper",
  AllTrue[d15, SubsetQ[Keys[#], {"EffScale", "EffScaleLower", "EffScaleUpper"}] && !KeyExistsQ[#, "Scale"] &]];
two15 = quiet[SingleOperatorBounds[{l15, l15}, {CHD}, "Details" -> False]];
report["bounds: a list of likelihoods gives a list of associations",
  ListQ[two15] && Length[two15] === 2 && two15[[1]] === two15[[2]] === <|CHD -> b15[CHD]|>, two15];
q15 = quiet[BuildLikelihood["q15", GetObservables["Current", "ZandWpole_ee"], "EFTtruncation" -> "Quadratic"]];
report["bounds: a bound that is not plain carries its Status",
  quiet[SingleOperatorBounds[q15, {CHq1[1, 1]}, "Details" -> False]][CHq1[1, 1]]["Status"] === "disjoint"];
report["bounds: a coefficient without dependence gives its status alone",
  quiet[SingleOperatorBounds[l15, {CG}, "AllowAbsent" -> True, "Details" -> False]] === <|CG -> <|"Status" -> "no dependence"|>|>];
report["BoundTable: \"Quantity\" -> \"Scale\" (not a value; the name is \"EffScale\") is an ERROR",
  errQ[cap[BoundTable[l15, {CHD}, "Quantity" -> "Scale"]], "EffScale"]];
report["bounds: a value of \"Details\" that is not True or False is an ERROR",
  errQ[cap[SingleOperatorBounds[l15, {CHD}, "Details" -> 1]], "Details"]];
report["likelihood: Keys lists the fields a user reads",
  Keys[l15] === {"Name", "Chi2", "PullTable", "Variables", "Observables", "Options"}, Keys[l15]];
report["likelihood: the stored fields are still read by name and shown by Normal",
  AssociationQ[l15["Arrays"]] && ListQ[l15["Dataset"]] && KeyExistsQ[l15, "Arrays"] &&
  SubsetQ[Keys[Normal[l15]], {"Arrays", "PullArrays", "Dataset"}]];
report["likelihood: Values follow Keys", Length[Values[l15]] === 6 && First[Values[l15]] === "pole15"];
tree15 = l15["Observables"];
report["likelihood: Observables is class -> subclass -> block -> observables, from the stored blocks",
  Keys[tree15] === {"ZandWpole_ee"} && Sort[Keys[tree15["ZandWpole_ee"]]] === {"W_pole", "Z_pole"} &&
  Sort[Flatten[Values /@ Values[tree15["ZandWpole_ee"]]]] === Sort[Flatten[#["Observables"] & /@ l15["Dataset"]]], tree15];
report["likelihood: a part of the tree by its keys", l15["Observables", "ZandWpole_ee", "W_pole"] === <|"WUC-LEP" -> {"MW", "GamW"}|>];
m15 = quiet[MergeLikelihoods[{l15, quiet[BuildLikelihood["fcc15", GetObservables["Future", "ZandWpole_ee"], "EFTtruncation" -> "Linear"]]}]];
report["likelihood: the era is the first level when both eras are in the likelihood",
  Keys[m15["Observables"]] === {"Current", "Future"} && m15["Observables", "Future", "ZandWpole_ee", "W_pole"] === <|"WUC-FCCee1" -> {"MW", "GamW"}|>];
p15 = cap[PrintObservables[l15]];
report["PrintObservables[lik]: the counts, and a block of several observables named", okQ[p15] &&
  StringContainsQ[First[p15[[2]]], "21 in 8 blocks"] && MemberQ[p15[[2]], "    WUC-LEP: MW, GamW"], p15[[2]]];
p15 = cap[PrintObservables[quiet[BuildLikelihood["tt15", GetObservables["Current", "Top_LHC", "tt"], "EFTtruncation" -> "Linear"]]]];
report["PrintObservables[lik]: blocks of one observable of their own name on one line, without the block name",
  okQ[p15] && MemberQ[p15[[2]], "    CMS_tt_13TeV_137ifb_Mtt, CMS_tt_13TeV_137ifb_Ytt_shape, CMS_tt_13TeV_137ifb_cosTheta_shape"], p15[[2]]];
report["the summary line counts observables and blocks", StringContainsQ[ToString[ToBoxes[l15, StandardForm], InputForm], "observables in"]];

(* ---- 16. pull rows as associations, no rounding steps, BSMShift ---- *)
h16 = quiet[BuildLikelihood["h16", GetObservables["Current", "Higgs_LHC", "signal_strength"], "EFTtruncation" -> "Linear"]];
e16 = quiet[EvalPullTable[h16, {CHG -> 0.01}]];
report["EvalPullTable: one association per row, Observable, Bin, Experiment, Chi2, Chi2Ref, DeltaChi2, DeltaPull, Shift, Name",
  AllTrue[e16, AssociationQ] &&
  Keys[First[e16]] === {"Observable", "Bin", "Experiment", "Chi2", "Chi2Ref", "DeltaChi2", "DeltaPull", "Shift", "Name"}, First[e16]];
report["EvalPullTable: DeltaChi2 = Chi2 - Chi2Ref, DeltaPull = the change of Sqrt[chi2]; Shift = the Asimov Delta chi2, square-rooted",
  AllTrue[e16, Abs[#["DeltaChi2"] - (#["Chi2"] - #["Chi2Ref"])] < 10.^-9 (1 + #["Chi2"]) &&
    Abs[#["DeltaPull"] - (Sqrt[#["Chi2"]] - Sqrt[#["Chi2Ref"]])] < 10.^-9 &] &&
  With[{a16 = quiet[BuildLikelihood["a16", GetObservables["Current", "Higgs_LHC", "signal_strength"], "EFTtruncation" -> "Linear", "AsimovCentrals" -> True]]},
    With[{ea = quiet[EvalPullTable[a16, {CHG -> 0.01}]]},
      AllTrue[e16, Function[r, With[{m = SelectFirst[ea, #["Name"] === r["Name"] &]},
        Abs[m["Chi2"] - r["Shift"]^2] < 10.^-9 (1 + m["Chi2"]) && Abs[m["Shift"] - r["Shift"]] < 10.^-9 (1 + r["Shift"])]]]]]];
report["\"RankBy\": rows sorted by the rule, largest first; ConstrainingObs = the first row under the same rule; an invalid value is an ERROR",
  AllTrue[{"DeltaChi2", "DeltaPull", "Shift"}, Function[rule, With[{t = quiet[EvalPullTable[h16, {CHG -> 0.01}, "RankBy" -> rule]]},
    OrderedQ[-t[[All, Key[rule]]]] &&
    quiet[ConstrainingObs[h16, {CHG -> 0.01}, "RankBy" -> rule]] === {Lookup[t[[1]], "Bin", t[[1, "Observable"]]], t[[1, "Experiment"]]}]]] &&
  errQ[cap[EvalPullTable[h16, {CHG -> 0.01}, "RankBy" -> "Pull"]], "RankBy"] &&
  errQ[cap[ConstrainingObs[h16, {CHG -> 0.01}, "RankBy" -> 1]], "RankBy"] &&
  errQ[cap[SingleOperatorBounds[h16, {CHG}, "RankBy" -> "chi2"]], "RankBy"] && errQ[cap[BoundTable[h16, {CHG}, "RankBy" -> None]], "RankBy"]];
report["\"RankBy\" in the bounds: the edge observable is ConstrainingObs at the edge under the same rule",
  AllTrue[{"DeltaChi2", "DeltaPull", "Shift"}, Function[rule, With[{b = quiet[SingleOperatorBounds[l15, {CHD}, "RankBy" -> rule, "Details" -> True]][[1]]},
    b["ObservableUpper"] === First[quiet[ConstrainingObs[l15, {CHD -> b["Upper"]}, "RankBy" -> rule]]] &&
    b["ObservableLower"] === First[quiet[ConstrainingObs[l15, {CHD -> b["Lower"]}, "RankBy" -> rule]]]]]]];
report["EvalPullTable: \"Name\" is the registry name of the observable (the key of \"Overrides\"); a row of one bin has no \"Bin\"",
  AllTrue[e16, KeyExistsQ[ObsRegistry, #["Name"]] &] &&
  With[{r = First[quiet[EvalPullTable[l15, {CHD -> 0.05}]]]}, r["Name"] === "MW" && !KeyExistsQ[r, "Bin"]]];
report["EvalPullTable: sorted by DeltaChi2 (the default \"RankBy\"), unrounded; \"Digits\" -> 2 rounds to two significant figures",
  OrderedQ[-e16[[All, Key["DeltaChi2"]]]] &&
  With[{r2 = First[quiet[EvalPullTable[h16, {CHG -> 0.01}, "Digits" -> 2]]], r = First[e16]},
    r2["Chi2"] == N[Round[r["Chi2"], 10.^(Floor[Log10[Abs[r["Chi2"]]]] - 1)]] && r2["Name"] === r["Name"]]];
report["EvalPullTable, ConstrainingObs: a number as third argument is an ERROR; \"Digits\" -> 0 is an ERROR",
  errQ[cap[EvalPullTable[h16, {CHG -> 0.01}, 0.001]], "expected EvalPullTable[lik, point, opts]"] &&
  errQ[cap[ConstrainingObs[h16, {CHG -> 0.01}, 0.001]], "expected ConstrainingObs[lik, point, opts]"] &&
  errQ[cap[EvalPullTable[h16, {CHG -> 0.01}, "Digits" -> 0]], "Digits"]];
report["ConstrainingObs = the label and experiment of the first row, its bin named",
  quiet[ConstrainingObs[h16, {CHG -> 0.01}]] === {e16[[1, "Bin"]], e16[[1, "Experiment"]]}];
report["BSMShift: the stored shift per bin, NLO by default, LO on request; Quadratic present",
  BSMShift["MW"] === KeyTake[BSMShiftTable["MW"]["NLO"], {"Linear", "Quadratic"}] &&
  BSMShift["MW", "PertOrder" -> "LO"]["Linear"] === BSMShiftTable["MW"]["LO"]["Linear"] &&
  Length[BSMShift["CMS_muHiggs_138ifb"]["Linear"]] === 29];
report["BSMShift: an unknown observable (did you mean), a wrong PertOrder, wrong arguments: ERRORs",
  errQ[cap[BSMShift["MWW"]], "did you mean"] && errQ[cap[BSMShift["MW", "PertOrder" -> "NNLO"]], "PertOrder"] &&
  errQ[cap[BSMShift[1, 2]], "BSMShift"]];

(* ---- 17. further cases ---- *)
p17 = GetObservables["Current", "ZandWpole_ee"];
l17 = quiet[BuildLikelihood["P17", p17, "EFTtruncation" -> "Linear"]];
txt17[x_] := ObservableLabel[x, "Text"];
rules17 = {"DeltaChi2", "DeltaPull", "Shift"};
m17 = quiet[BuildLikelihood["m17", p17, "EFTtruncation" -> "Linear", "Model" -> {CHD -> g17, CHWB -> .01 + k17}]];
report["a model bound names the observables of the line with its constant term (= the coefficient scan), under each \"RankBy\"",
  AllTrue[rules17, Function[r,
    quiet[SingleOperatorBounds[m17, {g17}, "Details" -> False, "RankBy" -> r]][g17]["Observables"] ===
    quiet[SingleOperatorBounds[l17, {CHD}, "Fixed" -> {CHWB -> .01}, "Details" -> False, "RankBy" -> r]][CHD]["Observables"]]]];
report["\"RankBy\" picks three different observables at both edges of CHD with CHWB = 0.02",
  Map[txt17, quiet[SingleOperatorBounds[l17, {CHD}, "Fixed" -> {CHWB -> .02}, "Details" -> False, "RankBy" -> #]][CHD]["Observables"]] & /@ rules17 ===
    {{"A_\[Tau]", "A_\[Tau]"}, {"A_FB^0,e", "A_FB^0,e"}, {"m_W", "m_W"}}];
t17[sc_] := quiet[BuildLikelihood[sc, GetObservables["Future", "AbovePole_ee", "tt_threshold", EWPOTheory -> sc], "EFTtruncation" -> "Linear"]];
report["bounds of two likelihoods without coordinates: two empty associations, no message",
  Quiet[Check[quiet[SingleOperatorBounds[{t17["S0"], t17["S1"]}, "Details" -> False]], "message"]] === {<||>, <||>}];
n17 = quiet[BuildLikelihood["n17", p17, "EFTtruncation" -> "Linear", "Model" -> {CHD -> g17^2 k17, CHWB -> g17}]];
report["Chi2Hessian of a quadratic slice (a rule g^2 k with k = 0) is the matrix, with and without \"Fixed\"",
  With[{h1 = Chi2Hessian[n17, {g17}], h2 = Chi2Hessian[n17, {g17}, "Fixed" -> {k17 -> 0}], ref = 2 Chi2QuadraticForm[n17, {g17}]["Matrix"]},
    MatrixQ[h1, NumericQ] && MatrixQ[h2, NumericQ] && near[h1[[1, 1]], ref[[1, 1]], 1.*^-12] && near[h2[[1, 1]], ref[[1, 1]], 1.*^-12]]];
s17 = quiet[BuildLikelihood["s17", p17, "EFTtruncation" -> "Linear", "Model" -> {CHD -> Sqrt[(g17 + 1/100)^2], CHWB -> g17}]];
report["the Hessian across a kink of a rule (Sqrt[(g + 1/100)^2]) = differences of the gradient, on both sides",
  AllTrue[{-0.05, 0.05}, Function[x, With[{gr = Chi2Gradient[s17, {g17}]},
    near[Chi2Hessian[s17, {g17}, {x}][[1, 1]], First[(gr[{x + 1.*^-6}] - gr[{x - 1.*^-6}])/(2.*^-6)], 1.*^-6]]]]];
report["the short form has no \"Observables\" with \"ConstrainingObs\" -> False",
  !KeyExistsQ[quiet[SingleOperatorBounds[l17, {CHD}, "ConstrainingObs" -> False, "Details" -> False]][CHD], "Observables"] &&
  KeyExistsQ[quiet[SingleOperatorBounds[l17, {CHD}, "Details" -> False]][CHD], "Observables"]];
report["KeyExistsQ knows \"Observables\"; the empty merge has an empty tree, without a message",
  KeyExistsQ[l17, "Observables"] && KeyExistsQ[l17, "Arrays"] && !KeyExistsQ[l17, "Nothing17"] &&
  Quiet[Check[{quiet[MergeLikelihoods[{}]]["Observables"], Length[Values[quiet[MergeLikelihoods[{}]]]]}, "message"]] === {<||>, 6}];
c17 = cap[BuildLikelihood["P17b", p17, "EFTtruncation" -> "Linear", "Pulls" -> "bins", "SymbolicChi2" -> False]];
report["the header names \"Pulls\" -> \"bins\" and \"SymbolicChi2\"",
  said[c17[[2]], "pull rows per bin"] && said[c17[[2]], "SymbolicChi2 False"]];
quiet[BuildLikelihood["P17c", p17, "EFTtruncation" -> "Linear", "Verbose" -> False]];
report["a build without a progress line leaves no step text", $maeliStep === ""];
report["\"RankBy\" -> _ is an ERROR", errQ[cap[ConstrainingObs[l17, {CHD -> .01}, "RankBy" -> _]], "RankBy"]];
(* a listed mass gives no constant Hessian (its rule is not a number at the default point) *)
mm17 = quiet[BuildLikelihood["mm17", p17, "EFTtruncation" -> "Linear", "Model" -> {CHD -> -2 g17^2 (1000/M17)^2}]];
report["Chi2Hessian at a mass when the coupling is 0: the point form gives the matrix (0, or 2/sigma^2 with a prior on the mass)",
  With[{h1 = CheckAbort[quiet[Chi2Hessian[mm17, {M17}, {3000.}]], $Aborted],
        h2 = CheckAbort[quiet[Chi2Hessian[mm17, {M17}, {3000.}, "Fixed" -> {g17 -> 0.}]], $Aborted],
        h3 = CheckAbort[quiet[Chi2Hessian[AddPriors[mm17, {M17 -> {3000., 1000.}}], {M17}, {3000.}]], $Aborted]},
    MatrixQ[h1, NumericQ] && Abs[h1[[1, 1]]] < 1.*^-12 && MatrixQ[h2, NumericQ] && Abs[h2[[1, 1]]] < 1.*^-12 &&
    MatrixQ[h3, NumericQ] && near[h3[[1, 1]], 2.*^-6, 1.*^-10]]];
(* a default point singular only jointly (each parameter at 0 alone gives a number) *)
mj17 = quiet[BuildLikelihood["mj17", p17, "EFTtruncation" -> "Linear",
  "Model" -> {CHD -> -2 g17^2 1000^2/(M17^2 + (246 g17)^2)}]];
report["Chi2Hessian at a mass, default point singular only jointly: the matrix (0, or 2/sigma^2 with a prior)",
  With[{h1 = CheckAbort[quiet[Chi2Hessian[mj17, {M17}, {3000.}]], $Aborted],
        h2 = CheckAbort[quiet[Chi2Hessian[mj17, {M17}, {3000.}, "Fixed" -> {g17 -> 0.}]], $Aborted],
        h3 = CheckAbort[quiet[Chi2Hessian[AddPriors[mj17, {M17 -> {3000., 1000.}}], {M17}, {3000.}]], $Aborted]},
    MatrixQ[h1, NumericQ] && Abs[h1[[1, 1]]] < 1.*^-12 && MatrixQ[h2, NumericQ] && Abs[h2[[1, 1]]] < 1.*^-12 &&
    MatrixQ[h3, NumericQ] && near[h3[[1, 1]], 2.*^-6, 1.*^-10]]];
(* a finite rule whose derivative is singular at the default point *)
ms17 = quiet[BuildLikelihood["ms17", p17, "EFTtruncation" -> "Linear",
  "Model" -> {CHD -> -2 g17^2 (1000/(3000 + Sqrt[dm17^2 + (246 g17)^2]))^2}]];
report["Chi2Hessian at a point, derivative singular at the default point: the matrix; without a point a function",
  With[{h1 = CheckAbort[quiet[Chi2Hessian[ms17, {dm17}, {300.}]], $Aborted],
        h2 = CheckAbort[quiet[Chi2Hessian[ms17, {dm17}, {300.}, "Fixed" -> {g17 -> 0.}]], $Aborted],
        h3 = CheckAbort[quiet[Chi2Hessian[AddPriors[ms17, {dm17 -> {300., 1000.}}], {dm17}, {300.}]], $Aborted]},
    MatrixQ[h1, NumericQ] && Abs[h1[[1, 1]]] < 1.*^-12 && MatrixQ[h2, NumericQ] && Abs[h2[[1, 1]]] < 1.*^-12 &&
    MatrixQ[h3, NumericQ] && near[h3[[1, 1]], 2.*^-6, 1.*^-10] &&
    MatchQ[CheckAbort[quiet[Chi2Hessian[ms17, {dm17}]], $Aborted], _MaeliFunction]]];
report["Chi2Hessian of an affine model still the constant matrix", MatrixQ[quiet[Chi2Hessian[
  quiet[BuildLikelihood["ma17", p17, "EFTtruncation" -> "Linear", "Model" -> {CHD -> g17}]], {g17}]], NumericQ]];
report["PrintObservables of the empty merge: no message",
  Quiet[Check[cap[PrintObservables[quiet[MergeLikelihoods[{}]]]]; "ok", "message"]] === "ok"];

(* ---- 18. arguments and names a new user gets wrong ---- *)
lik18 = quiet[BuildLikelihood["lep18", GetObservables["Current", "ZandWpole_ee"], "EFTtruncation" -> "Linear"]];
report["AddPriors: a misspelt name is an ERROR with a hint", errQ[cap[AddPriors[lik18, {CHDD -> 1}]], "did you mean CHD"]];
report["AddPriors: a component of the WCxf form is an ERROR naming the independent one",
  errQ[cap[AddPriors[lik18, {Cll[2, 1, 1, 2] -> 0.001}]], "Cll[1, 2, 2, 1]"]];
report["control: a Wilson coefficient the likelihood does not have is accepted (a NOTE)",
  With[{c = cap[AddPriors[lik18, {SelectFirst[{CG, CHG, CuG[3, 3], Cqq1[1, 1, 2, 2]}, !MemberQ[lik18["Variables"], #] &] -> 1}]]},
    MatchQ[c[[1]], _LikelihoodObject] && AnyTrue[c[[2]], StringContainsQ[#, "NOTE"] &]]];
report["control: the SM-input prior sets are accepted", MatchQ[quiet[AddPriors[lik18, SMInputPriorsFCCee]], _LikelihoodObject]];
report["EvalPullTable: a list of values is an ERROR pointing to Thread", errQ[cap[EvalPullTable[lik18, {0.1, 0.2}]], "Thread"]];
report["ConstrainingObs: a list of values is an ERROR", errQ[cap[ConstrainingObs[lik18, {0.1}]], "list of rules"]];
report["EvalPullTable: a point as an Association or one rule = as a list",
  quiet[EvalPullTable[lik18, <|CHD -> 0.01|>]] === quiet[EvalPullTable[lik18, CHD -> 0.01]] ===
  quiet[EvalPullTable[lik18, {CHD -> 0.01}]]];
report["EvalPullTable: a number as the point is an ERROR", errQ[cap[EvalPullTable[lik18, 0.1]], "EvalPullTable"]];
report["BuildLikelihood: a class name instead of the blocks is an ERROR naming GetObservables",
  errQ[cap[BuildLikelihood["x18", "ZandWpole_ee"]], "GetObservables"]];
report["BuildLikelihood: one block without braces is taken as a list of one",
  Length[quiet[BuildLikelihood["x18", First[GetObservables[All, All, All, "Z1-LEP"]]]]["Variables"]] > 0];
o18 = {"PertOrder" -> "LO", "EFTtruncation" -> "Linear"};
report["BuildLikelihood: options spliced with Sequence @@ = the same options as a list",
  quiet[BuildLikelihood["s18", GetObservables["Current", "ZandWpole_ee"], Sequence @@ o18]]["Variables"] ===
  quiet[BuildLikelihood["s18", GetObservables["Current", "ZandWpole_ee"], o18]]["Variables"]];
report["BuildLikelihood: a misspelled option spliced with Sequence @@ (one rule) is an ERROR with a hint",
  errQ[cap[BuildLikelihood["t18", GetObservables["Current", "ZandWpole_ee"], Sequence @@ {"EFTTruncation" -> "Quadratic"}]],
    "did you mean \"EFTtruncation\""]];
n18 = 0; gen18 := (++n18; {"PertOrder" -> If[n18 == 1, "LO", "NLO"], "EFTtruncation" -> "Linear"});
report["BuildLikelihood: a spliced option list is evaluated once",
  With[{r = quiet[BuildLikelihood["g18", GetObservables["Current", "ZandWpole_ee"], Sequence @@ gen18]]},
    n18 === 1 && r["Options", "PertOrder"] === "LO"]];
report["AddPriors: an invalid \"AllowAbsent\" is an ERROR also with no rules", errQ[cap[AddPriors[lik18, {}, "AllowAbsent" -> 1]], "AllowAbsent"]];
report["BuildLikelihood: the blocks argument is evaluated once (one WARNING for one isolated observable)",
  Count[cap[BuildLikelihood["w18", GetObservables["Current", "ZandWpole_ee", All, All, "GamZ"]]][[2]],
    s_ /; StringContainsQ[s, "WARNING"]] === 1];
report["MergeLikelihoods without the braces is an ERROR", errQ[cap[MergeLikelihoods[lik18, lik18]], "in a list"]];
report["PrintDatasetSummary with an argument is an ERROR", errQ[cap[PrintDatasetSummary["Current"]], "no arguments"]];
report["a valid coefficient absent from a likelihood is named as such, not with another coefficient",
  errQ[cap[SingleOperatorBounds[lik18, {CuG[3, 3]}]], "does not depend on"]];
report["GetObservables: a real name outside the selection is said to exist",
  errQ[cap[GetObservables["Future", All, All, All, "LHC_tttt_13TeV_proj", EWPOTheory -> "S0", "Experiment" -> "FCCee0"]],
    "it exists"]];
report["a likelihood prints as a short line in a script", StringLength[ToString[lik18]] < 200];
report["every public function has a usage message", AllTrue[{BuildLikelihood, GetObservables, AddPriors,
  SingleOperatorBounds, BoundTable, HessianMarginalize, EvalPullTable, ConstrainingObs, Chi2Function, DeltaChi2Plot,
  MergeLikelihoods, ObservableLabel, BSMShift, PrintDatasetSummary}, StringQ[MessageName[#, "usage"]] &]];

(* ---- 19. scalar overrides; saved likelihoods with overrides the registry does not have; the unknown-name listers;
   the counts of PrintDatasetSummary ---- *)
w19 = quiet[GetObservables["Current", "ZandWpole_ee", All, All, "MW"]];
report["a scalar override on a one-bin observable = the one-element list",
  With[{a = bl["s", w19, "Overrides" -> {"MW" -> 0.4 CHD + 0.1 CHWB}], b = bl["l", w19, "Overrides" -> {"MW" -> {0.4 CHD + 0.1 CHWB}}]},
    a["Variables"] === b["Variables"] && near[Chi2Function[a, {CHD, CHWB}, {0.003, -0.002}], Chi2Function[b, {CHD, CHWB}, {0.003, -0.002}], 1.*^-14] &&
    !near[Chi2Function[a, {CHD, CHWB}, {0.003, -0.002}], Chi2Function[a, {CHD, CHWB}, {0., 0.}]] &&
    Sort[a["Variables"]] === Sort[{CHD, CHWB}] && near[Chi2Function[a, {CHD, CHWB}, {0.003, -0.002}], 0.20000000000096638, 1.*^-10]]];
(* a saved fit whose DataOverrides name measurements the registry does not have (constructed: the FCCee1 rules copied
   under an experiment XYZ1): the replay leaves them out with a NOTE and gives the pull rows of a new build; a new build
   with such a rule is an ERROR *)
f19 = quiet[GetObservables["Future", "ZandWpole_ee", All, {"Z1-FCCee1", "WUC-FCCee1"}]];
new19 = quiet[BuildLikelihood["fb", f19, "EFTtruncation" -> "Linear", "DataOverrides" -> FCCeeThErr2025]];
sav19 = LikelihoodObject[MapAt[Join[#, (#[[1]] /. "FCCee1" -> "XYZ1") -> #[[2]] & /@ Select[#, MemberQ[#[[1]], "FCCee1"] &]] &,
  First[bl["fb", f19, "DataOverrides" -> FCCeeThErr2025]], {Key["Options"], Key["DataOverrides"]}]];
With[{r = cap[BuildPullTable[sav19]]},
  report["the replay of a saved fit with overrides of measurements not in the registry: a NOTE, the pull rows of a new build; a new build with such a rule is an ERROR",
    Count[sav19["Options"]["DataOverrides"], _?(MemberQ[#[[1]], "XYZ1"] &)] > 0 && okQ[r] &&
    AnyTrue[r[[2]], StringContainsQ[#, "NOTE"] && StringContainsQ[#, "not in the registry"] &] &&
    EvalPullTable[r[[1]], {CHD -> 0.001}] === EvalPullTable[new19, {CHD -> 0.001}] &&
    errQ[cap[BuildLikelihood["x", f19, "DataOverrides" -> {{"GamZ", "Measurements", "XYZ1", "ThErr"} -> {0.1}}]], "no Measurements entry"]]];
report["the unknown-name ERRORs of a long level name a lister of the valid names",
  errQ[cap[GetObservables[All, All, All, All, "Rbbb"]], "Union @@ Lookup[GetObservables[era, ...], \"Observables\"] lists those of a selection"] &&
  errQ[cap[GetObservables[All, All, All, "Z9-LEP"]], "Lookup[GetObservables[era, ...], \"Name\"] lists those of a selection"] &&
  errQ[cap[GetObservables["Current", "Top_LH"]], "did you mean \"Top_LHC\""]];
report["PrintDatasetSummary counts S1 whatever the user's SetOptions[GetObservables, ...]",
  Module[{a, b}, a = cap[PrintDatasetSummary[]]; SetOptions[GetObservables, EWPOTheory -> "S3"];
    b = cap[PrintDatasetSummary[]]; SetOptions[GetObservables, EWPOTheory -> "S1"]; a[[2]] === b[[2]]]];
report["a Collider other than \"FCCee\" is not allowed",
  errQ[cap[GetObservables["Future", "ZandWpole_ee", Collider -> "CEPC"]], "the only value is \"FCCee\""]];

(* ---- 20. overrides are stored as the build used them; real points and overrides ---- *)
d20 = quiet[GetObservables["Current", "ZandWpole_ee"]];
ref20 = quiet[BuildLikelihood["reference", d20, "EFTtruncation" -> "Linear"]];
lazy20 = First@Table[quiet[BuildLikelihood["scan", d20, "EFTtruncation" -> "Linear", "BuildPullTable" -> False, "Overrides" -> {"MW" :> a20 BSMShift["MW"]["Linear"]}]], {a20, {1.}}];
late20 = quiet[BuildPullTable[lazy20]];
lab20[l_] := {ConstrainingObs[l, {CHD -> .01}], quiet[SingleOperatorBounds[l, {CHD}, "Details" -> False]][CHD]["Observables"]};
report["a delayed override in a loop: stored evaluated, with the name as a string", MatchQ[lazy20["Options"]["Overrides"], {"MW" -> _}] &&
  FreeQ[lazy20["Options"]["Overrides"], a20]];
report["... its replay gives the chi2, the constraining observable and both edge labels of the reference",
  near[Chi2Function[late20, {CHD}, {.01}], Chi2Function[ref20, {CHD}, {.01}], 1.*^-12] && lab20[late20] === lab20[ref20] &&
  FreeQ[late20["PullArrays"], a20], lab20[late20]];
f20 = FileNameJoin[{$TemporaryDirectory, "maeli_test_a2_" <> ToString[$ProcessID]}];
With[{ok = AllTrue[{".wxf", ".m"}, Function[ext, Module[{back},
    quiet[ExportLikelihood[lazy20, f20 <> ext]]; back = quiet[BuildPullTable[quiet[ImportLikelihood[f20 <> ext]]]];
    Quiet[DeleteFile[f20 <> ext]]; lab20[back] === lab20[ref20]]]]},
  report["... and after export and import (.wxf, .m)", ok]];
at20 = bl["Atau", quiet[GetObservables["Future", "ZandWpole_ee", All, All, "AtauLR"]]];
eager20 = quiet[BuildLikelihood["eager", d20, "EFTtruncation" -> "Linear", "BuildPullTable" -> False, "Overrides" -> {"MW" -> 1. BSMShift["MW"]["Linear"]}]];
With[{m = quiet[BuildPullTable[quiet[MergeLikelihoods[{lazy20, at20}]]]], me = quiet[BuildPullTable[quiet[MergeLikelihoods[{eager20, at20}]]]]},
  report["... and in a merge (= the merge of the same fit with an immediate rule)", FreeQ[m["PullArrays"], a20] &&
    ConstrainingObs[m, {CHD -> .01}] === ConstrainingObs[me, {CHD -> .01}] &&
    near[Chi2Function[m, {CHD}, {.01}], Chi2Function[me, {CHD}, {.01}], 1.*^-12]]];
(* a symbol key that has a value at the replay *)
MW = "GamZ";
report["a symbol key given a value later: the replay still overrides MW (the stored key is the string)",
  Module[{b = bl["k", d20, "Overrides" -> {"MW" -> 0.}]}, ClearAll[MW]; b = bl["k", d20, "Overrides" -> {MW -> 0.}]; MW = "GamZ";
    With[{late = quiet[BuildPullTable[b, "Pulls" -> "bins"]]}, ClearAll[MW];
      b["Options"]["Overrides"] === {"MW" -> 0.} && near[Chi2Function[late, {CHD}, {.01}], Chi2Function[b, {CHD}, {.01}], 1.*^-12]]]];
ClearAll[MW];
report["the first rule of a name wins, at the build and after a replay",
  Module[{b = bl["two", d20, "Overrides" -> {"MW" -> 0., "MW" -> 1.}]},
    b["Options"]["Overrides"] === {"MW" -> 0.} && near[Chi2Function[quiet[BuildPullTable[b, "Pulls" -> "bins"]], {CHD}, {.01}],
      Chi2Function[bl["one", d20, "Overrides" -> {"MW" -> 0.}], {CHD}, {.01}], 1.*^-12]]];
(* stamps that hold a delayed rule, which now depends on a free symbol *)
old20 = LikelihoodObject[MapAt[{"MW" :> b20 BSMShift["MW"]["Linear"]} &, First[lazy20], {Key["Options"], Key["Overrides"]}]];
report["a stored delayed override that now depends on a symbol that is not a variable -> ERROR on replay",
  errQ[cap[BuildPullTable[old20]], "delayed override"] && okQ[cap[BuildPullTable[lazy20]]]];
(* points and overrides that are not real *)
mw20 = quiet[GetObservables["Current", "ZandWpole_ee", All, All, "MW"]];
(* an override that is not real is built (it may be real on part of its domain only, e.g. Sqrt[(x - y)^2 - 1]); the
   accessors refuse a point where the chi2 is not real *)
With[{lc = bl["c", mw20, "Overrides" -> {"MW" -> I CHD}]},
  report["an imaginary override: Chi2Function and EvalPullTable at a real point -> ERROR (chi2 not real)",
    errQ[cap[Chi2Function[lc, {CHD}, {.01}]], "not a real"] &&
    errQ[cap[EvalPullTable[quiet[BuildPullTable[lc]], {CHD -> .01}]], "real"]]];
asi20 = quiet[BuildLikelihood["asimov", mw20, "EFTtruncation" -> "Linear", "AsimovCentrals" -> True]];
report["EvalPullTable and ConstrainingObs refuse complex and infinite values; real ones pass",
  errQ[cap[EvalPullTable[asi20, {CHD -> 0.01 I}]], "real, finite"] && errQ[cap[EvalPullTable[asi20, {CHD -> Infinity}]], "real, finite"] &&
  errQ[cap[ConstrainingObs[asi20, {CHD -> 0.01 I}]], "real, finite"] &&
  errQ[cap[EvalPullTable[asi20, {CHD -> 0.01}, "Reference" -> {CHD -> Indeterminate}]], "real, finite"] &&
  okQ[cap[EvalPullTable[asi20, {CHD -> 0.01}]]]];

(* ---- 21. "BSMKFactorLift" under "OrderMatched" is the identity, also for an observable without an NLO SM value
   (K = 1 there, not best/LO). Toy observable: SM LO 1, best 2,
   shift 0.3 CHD, data 1.5 +- 0.1: at CHD = 1 the chi2 is 4 without a lift and with the OrderMatched lift, 121 with the
   Best lift (K = 2), 64 under Best without it ---- *)
quiet[AssociateTo[BSMShiftTable, "GuardLiftObs" -> <|"LO" -> <|"Linear" -> {0.3 CHD}, "Quadratic" -> {0}|>|>]];
quiet[RegisterObs["GuardLiftObs", <|"Label" -> "GuardLiftObs", "Class" -> "GuardClass", "Subclass" -> "lift",
  "Subclasses" -> {"lift"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {1.0}, "best" -> {2.0}|>, "Scale" -> {125.},
  "ThCorrMat" -> {{1.}}, "BSMShift" -> BSMShiftTable["GuardLiftObs"],
  "Measurements" -> <|"GuardExpt" -> <|"Central" -> {1.5}, "ExpErr" -> {0.1}, "ThErr" -> {0.}|>|>|>]];
liftBlk21 = {<|"Era" -> "Current", "Class" -> "GuardClass", "Subclass" -> "lift", "Subclasses" -> {"lift"},
  "Name" -> "GuardLiftObs", "Observables" -> {"GuardLiftObs"}, "Experiment" -> "GuardExpt"|>};
liftChi21[sm_, po_, l_] := Quiet[Check[Chi2Function[quiet[BuildLikelihood["g", liftBlk21, "SMPredictions" -> sm,
  "PertOrder" -> po, "BSMKFactorLift" -> l, "BuildPullTable" -> False, "EFTtruncation" -> "Linear"]], {CHD}][1.], $Failed]];
With[{v = {liftChi21["OrderMatched", "NLO", True], liftChi21["OrderMatched", "NLO", False], liftChi21["OrderMatched", "LO", True],
     liftChi21["Best", "NLO", True], liftChi21["Best", "NLO", False]}},
  report["BSMKFactorLift with OrderMatched is the identity also without an NLO SM value (4, 4, 4); Best lifts by best/LO (121, 64)",
    VectorQ[v, NumericQ] && Max[Abs[v - {4., 4., 4., 121., 64.}]] < 1.*^-9, v]];

(* ---- 22. further inputs: FlavorRules, complex predictions, headers, the order of mass limits ---- *)
report["FlavorRules: an operator with numbers for indices that is no component is an ERROR (as in ImposeFlavorSymmetry), " <>
    "never left out silently",
  errQ[cap[FlavorRules["U3^5", {CHq1[1, 4]}]], "not components"] && errQ[cap[FlavorRules["U3^5", {CHq1[1]}]], "not components"] &&
  errQ[cap[FlavorRules["U3^5", {CHq1[1, 2.]}]], "not components"]];
report["FlavorRules: no index, an index that is a string or a symbol, indices on an operator without flavor: ERRORs",
  AllTrue[{CHq1[], CHq1[1, "2"], CHq1[1, zz22], CHD[1], CWtilde[1, 1]}, errQ[cap[FlavorRules["U2^5", {#}]], "not components"] &]];
report["... a string that names no parameter: an ERROR; the names of parameters get no rule",
  AllTrue[{CHq1["ij"], CHq1["1"], CHq1["11"]}, errQ[cap[FlavorRules["U2^5", {#}]], "not components"] &] &&
  cap[FlavorRules["U2^5", {CHq1["ii"], CHq1["pp"], Cqq1["i33i"], CHq1[3, 3]}]][[1]] === {CHq1[3, 3] -> CHq1[3, 3]}];
With[{c = cap[FlavorRules["U3^5", {CHq1[1, 1], CHq1[1, 2], CHD, xyz22}]]},
  report["control: FlavorRules of components, other symbols left out as before", okQ[c] && Length[c[[1]]] === 2]];
mw22 = quiet[GetObservables["Current", "ZandWpole_ee", All, All, "MW"]];
With[{lc = quiet[BuildLikelihood["complex", mw22, "Overrides" -> {"MW" -> I CHD}, "BuildPullTable" -> False]],
      lr = quiet[BuildLikelihood["real", mw22, "Overrides" -> {"MW" -> 0.5 CHD}, "BuildPullTable" -> False]]},
  report["a complex prediction: Chi2Hessian is an ERROR (its gradient is not real), with and without a point: " <>
      "no real matrix from a complex gradient",
    errQ[cap[Chi2Hessian[lc, {CHD}]], "not a real"] && errQ[cap[Chi2Hessian[lc, {CHD}, {0.1}]], "not a real"]];
  report["control: a real override gives the constant matrix", MatrixQ[Chi2Hessian[lr, {CHD}], NumericQ]]];
report["the header of a build without pull rows names the per-bin mode that a later BuildPullTable uses",
  said[cap[BuildLikelihood["h", mw22, "BuildPullTable" -> False, "Pulls" -> "bins"]][[2]], "per bin when made"]];
(* two likelihoods, each with a limit on a mass (upper end Infinity): the rows strongest first, not in the order given.
   CHWB is bounded more strongly than CHD on the LEP data *)
With[{lA = quiet[BuildLikelihood["A", GetObservables["Current", "ZandWpole_ee"], "Model" -> {CHD -> -(1000/M1g)^2}]],
      lB = quiet[BuildLikelihood["B", GetObservables["Current", "ZandWpole_ee"], "Model" -> {CHWB -> -(1000/M2g)^2}]]},
  report["BoundTable of two mass limits of two likelihoods: the stronger first",
    First[quiet[BoundTable[{lA, lB}, {M1g, M2g}, "ConstrainingObs" -> False]]][[2 ;;, 2]] === {M2g, M1g}]];

(* ---- 11. the loader (it loads Maeli again, so last) ---- *)
n11 = Length[quiet[GetObservables["Current", All]]];
loadClasses = {"ZandWpole_ee", "Top_LCH"};
(* each load below resets the options: the quadratic default of this file is set again after it *)
c11 = cap[Get["Maeli.m"]]; (SetOptions[BuildLikelihood, "EFTtruncation" -> "Quadratic"]; SetOptions[SingleOperatorBounds, "Details" -> True]);
report["loadClasses with a misspelled class is an ERROR, nothing loaded", errQ[c11, "did you mean \"Top_LHC\""]];
report["control: the earlier load is intact", Length[quiet[GetObservables["Current", All]]] === n11];
loadClasses = All; loadEras = {"Curent"};
report["loadEras with a misspelt era is an ERROR", errQ[cap[Get["Maeli.m"]], "loadEras"]];
(SetOptions[BuildLikelihood, "EFTtruncation" -> "Quadratic"]; SetOptions[SingleOperatorBounds, "Details" -> True]);
loadEras = {"Current", "Future"}; loadClasses = {"Higgs_LHC"};
c11 = cap[Get["Maeli.m"]]; (SetOptions[BuildLikelihood, "EFTtruncation" -> "Quadratic"]; SetOptions[SingleOperatorBounds, "Details" -> True]);
report["a load of fewer classes clears the stored pole bundles and display names of the earlier one", okQ[c11] &&
  !KeyExistsQ[DatasetRegistry, "LEP"] && !KeyExistsQ[ObsDisplayNames, "MW"] && KeyExistsQ[ObsRegistry, "CMS_muHiggs_138ifb"], c11[[2]]];
loadClasses = All;
c11 = cap[Get["Maeli.m"]]; (SetOptions[BuildLikelihood, "EFTtruncation" -> "Quadratic"]; SetOptions[SingleOperatorBounds, "Details" -> True]);
report["control: a full load again restores them", okQ[c11] && Length[GetObservables["Current", "ZandWpole_ee"]] === 8 && KeyExistsQ[ObsDisplayNames, "MW"] &&
  Length[quiet[GetObservables["Current", All]]] === n11];

(* the header of a build: "1 coefficient", "2 coefficients" *)
report["the header of a build: 1 coefficient, 2 coefficients",
  With[{h = Function[cs, cap[BuildLikelihood["hdr", GetObservables["Current", "ZandWpole_ee", "W_pole"], "Coefficients" -> cs]][[2]]]},
    AnyTrue[h[{CHD}], StringEndsQ[#, " 1 coefficient"] &] && AnyTrue[h[{CHD, CHWB}], StringEndsQ[#, " 2 coefficients"] &]]];

(* ---- the number of threads: at most $MaeliThreads while a function of Maeli runs, the number of the session before and after ---- *)
thr[] := "ParallelThreadNumber" /. ("ParallelOptions" /. SystemOptions["ParallelOptions"]);
setThr[n_] := SetSystemOptions["ParallelOptions" -> {"ParallelThreadNumber" -> n}];
thr0 = thr[]; def0 = $MaeliThreads; setThr[6];
wBlocks = quiet[GetObservables["Current", "ZandWpole_ee", "W_pole"]];
(* the number seen inside a build: the running function records it *)
seenIn[] := (seen = None; quiet[BuildLikelihood["thr", wBlocks, "HiScale" -> 1000., "RGEFunc" -> Function[{c, lo, hi}, seen = thr[]; c]]]; seen);
report["$MaeliThreads: the default is 4, or half the number of cores if that is less", def0 === Max[1, Min[4, Quotient[$ProcessorCount, 2]]]];
report["$MaeliThreads: a build runs with at most that many threads, and the number of the session is back after it",
  Table[Block[{$MaeliThreads = k}, {seenIn[], thr[]}], {k, {1, 3, 9, Automatic}}] === {{1, 6}, {3, 6}, {6, 6}, {6, 6}}];
report["$MaeliThreads: the number is only lowered (1 in the session, as in a parallel kernel, stays 1)", (setThr[1]; {seenIn[], thr[]}) === {1, 1}]; setThr[6];
report["$MaeliThreads: the number of the session is back after a running function that sets it, below and above the limit",
  Table[setThr[k]; quiet[BuildLikelihood["thr", wBlocks, "HiScale" -> 1000., "RGEFunc" -> Function[{c, lo, hi}, setThr[7]; c]]]; thr[], {k, {1, 2, 4, 6}}] === {1, 2, 4, 6}]; setThr[6];
report["$MaeliThreads: the number of the session is back after an ERROR and after an abort",
  Block[{$MaeliThreads = 2},
    errQ[cap[BuildLikelihood["thr", wBlocks, "PertOrder" -> "NNLO"]], "PertOrder"] && thr[] === 6 &&
    CheckAbort[quiet[BuildLikelihood["thr", wBlocks, "HiScale" -> 1000., "RGEFunc" -> Function[{c, lo, hi}, Abort[]]]], "aborted"] === "aborted" && thr[] === 6]];
report["$MaeliThreads: a value that is not a positive whole number or Automatic is an ERROR, also of the functions made before",
  Module[{lw = quiet[BuildLikelihood["thr", wBlocks]], f}, f = Chi2Function[lw, {CHD}];
    AllTrue[{0, 2.5, "four"}, Block[{$MaeliThreads = #}, errQ[cap[f[0.01]], "$MaeliThreads must be"] && errQ[cap[SingleOperatorBounds[lw, {CHD}]], "$MaeliThreads must be"]] &] &&
    NumericQ[f[0.01]] && Head[Head[f[zz]]] === MaeliFunction]];
report["$MaeliThreads: every function covered ends with an ERROR on a wrong call (no endless evaluation)",
  AllTrue[{BuildLikelihood, BuildPullTable, MergeLikelihoods, AddPriors, Chi2Function, Chi2Gradient, Chi2Hessian, Chi2Slice, Chi2QuadraticForm,
      HessianMarginalize, SingleOperatorBounds, BoundTable, DeltaChi2, DeltaChi2Plot, EvalPullTable, ConstrainingObs, ImposeFlavorSymmetry},
    TimeConstrained[CheckAbort[quiet[#[1, 2, 3, 4, 5]], "aborted"], 20, "endless"] === "aborted" &] && thr[] === 6];
report["$MaeliThreads: a load of Maeli keeps the value set before it",
  Block[{$MaeliThreads = 2}, cap[Get["Maeli.m"]]; $MaeliThreads === 2]];
setThr[thr0]; $MaeliThreads = def0;

Print[];
Print["test_guards: ", count - fails, " PASS, ", fails, " FAIL", If[skipped > 0, ", " <> ToString[skipped] <> " skipped", ""]];
Exit[If[fails === 0, 0, 1]],
Print["FAIL  unexpected abort"]; Exit[1]]
