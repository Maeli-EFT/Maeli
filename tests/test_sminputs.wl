(* ============================================================
   tests/test_sminputs.wl -- the option "SMInputPriors" of BuildLikelihood: the SM inputs integrated out.

   Run:  WolframKernel -script tests/test_sminputs.wl      (about a minute)
   Exit code 1 on any FAIL or an unexpected abort. Public data only.

   What is checked:
   1. The chi2 of a likelihood with "SMInputPriors" against the same likelihood with the inputs as variables
      ("ParametricSM" -> "Linear", AddPriors, "Profile" -> "SMInputs") at random points: LEP; FCC-ee pole data with the
      top threshold and e+e- -> ZH in every theory scenario; linear and quadratic; values, gradients, the symbolic
      chi2; the fitted inputs of "Details".
   2. The covariance written out: the weights = the inverse of Sigma + S P S^T with 60 digits; a pull row = the same for
      the observable's own covariance; wide priors: every direction that the data constrain, down to the weakest, in one
      build and in merges.
   3. Priors: a width, a mean that is not zero, a combination of inputs, an Association.
   4. Running (a number and a symbol for the high scale), a flavor symmetry, "Coefficients", a model (its high scale a
      number and a parameter), each against the profiled likelihood of the same build.
   5. Bounds, planes, HessianMarginalize against the profiled likelihood.
   6. Merges: in every order the same, equal to one build; with data that do not depend on the inputs; symbolic chi2;
      of models; the replay, files.
   7. The ERRORs. Without the option nothing changes (no stamp, no key of the arrays).
   ============================================================ *)
root = ParentDirectory[DirectoryName[$InputFileName]];
SetDirectory[root];
If[CheckAbort[Block[{Print}, Get["Maeli.m"]]; False, True],
  Print["FAIL  Maeli.m did not load (an ERROR at load; Get[\"Maeli.m\"] without Block[{Print}, ...] shows it)"]; Exit[1]];
CheckAbort[
fails = 0; count = 0;
report[name_, ok_, info___] := (count++; If[!TrueQ[ok], fails++];
  Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name, If[{info} === {} || TrueQ[ok], "", "   " <> ToString[{info}, InputForm]]]);
quiet[expr_] := Block[{Print}, expr]; SetAttributes[quiet, HoldFirst];
cap[e_] := Module[{r, l}, {r, l} = Reap[Block[{Print = (Sow[StringJoin[If[StringQ[#], #, ToString[#, InputForm]] & /@ {##}]] &)},
      CheckAbort[e, $Aborted]]]; {r, Flatten[l]}];
SetAttributes[cap, HoldFirst];
said[lines_, s_String] := AnyTrue[lines, StringContainsQ[#, s] &];
errQ[c_, s_String] := c[[1]] === $Aborted && AnyTrue[c[[2]], StringContainsQ[#, "ERROR"] && StringContainsQ[#, s] &];
near[a_?NumericQ, b_?NumericQ, t_ : 10.^-9] := Abs[a - b] <= t Max[1., Abs[b]];
near[__] := False;
nearL[a_List, b_List, t_ : 10.^-9] := Length[a] === Length[b] && And @@ MapThread[near[#1, #2, t] &, {a, b}];
nearL[__] := False;
SeedRandom[20261223];
shifts = SMInputShifts;
(* the likelihood with the inputs as variables and its priors; the one with the inputs integrated out *)
kept[blocks_, pri_, opts___] := quiet[AddPriors[BuildLikelihood["kept", blocks, "ParametricSM" -> "Linear", opts], pri, "AllowAbsent" -> True]];
gone[blocks_, pri_, opts___] := quiet[BuildLikelihood["gone", blocks, "SMInputPriors" -> pri, opts]];
point[vars_List, size_ : 0.02] := RandomReal[{-size, size}, Length[vars]];

(* ---------- 1. against "Profile" ---------- *)
lep = GetObservables["Current", "ZandWpole_ee"];
fcc[sc_] := Join[GetObservables["Future", "ZandWpole_ee", EWPOTheory -> sc],
  GetObservables["Future", "AbovePole_ee", {"tt_threshold", "Higgs"}, EWPOTheory -> sc]];
cases = {{"LEP, linear", lep, SMInputPriorsPDG2025, "Linear"}, {"LEP, quadratic", lep, SMInputPriorsPDG2025, "Quadratic"},
  {"FCC-ee S0", fcc["S0"], SMInputPriorsFCCee, "Linear"}, {"FCC-ee S1", fcc["S1"], SMInputPriorsFCCee, "Linear"},
  {"FCC-ee S2", fcc["S2"], SMInputPriorsFCCee, "Linear"}, {"FCC-ee S3 (with the angular ratios)", fcc["S3"], SMInputPriorsFCCee, "Linear"},
  {"FCC-ee S3, quadratic", fcc["S3"], SMInputPriorsFCCee, "Quadratic"}};
Scan[Function[c, Module[{k = kept[c[[2]], c[[3]], "EFTtruncation" -> c[[4]]], g = gone[c[[2]], c[[3]], "EFTtruncation" -> c[[4]]], v, x, fk, fg, a, b},
    v = g["Variables"];
    report[c[[1]] <> ": the shifts are no longer variables, every other variable is", v === Complement[k["Variables"], shifts]];
    fk = Chi2Function[k, v, "Profile" -> "SMInputs", "Details" -> True]; fg = Chi2Function[g, v, "Details" -> True];
    x = Table[point[v], {3}]; a = fk /@ x; b = fg /@ x;
    report[c[[1]] <> ": chi2 = that with \"Profile\" at three points", nearL[#["Chi2"] & /@ b, #["Chi2"] & /@ a, 1.*^-10], #["Chi2"] & /@ a, #["Chi2"] & /@ b];
    report[c[[1]] <> ": \"Details\" gives the same fitted inputs",
      And @@ MapThread[nearL[(shifts /. #1["Profiled"])/(Last /@ Normal[c[[3]]]), (shifts /. #2["Profiled"])/(Last /@ Normal[c[[3]]]), 1.*^-8] &, {b, a}]];
    report[c[[1]] <> ": the gradient", nearL[Chi2Gradient[g, v, First[x]], Chi2Gradient[k, v, First[x], "Profile" -> "SMInputs"], 1.*^-8]];
    If[!MissingQ[g["Chi2"]],
      report[c[[1]] <> ": lik[\"Chi2\"]", near[g["Chi2"] /. Thread[v -> First[x]], First[a]["Chi2"], 1.*^-10]]]]], cases];

(* ---------- 2. the covariance written out ---------- *)
k3 = kept[fcc["S3"], SMInputPriorsFCCee]; g3 = gone[fcc["S3"], SMInputPriorsFCCee]; ar = k3["Arrays"];
sp = 60;
bigInv[m_] := Inverse[SetPrecision[m, sp]];
resp = Normal[ar["A"]][[All, Flatten[Position[ar["Variables"], #] & /@ shifts]]];
pmat = DiagonalMatrix[SetPrecision[Last /@ (shifts /. (# -> {#, # /. Normal[SMInputPriorsFCCee]} & /@ shifts)), sp]^2];
nb = Length[ar["R0"]];
sigma = ConstantArray[0, {nb, nb}];
Scan[Function[b, With[{ix = Join @@ (Range @@@ Values[b["Observables"]])}, sigma[[ix, ix]] = bigInv[b["W"]]]], ar["Blocks"]];
full = bigInv[sigma + SetPrecision[resp, sp] . pmat . Transpose[SetPrecision[resp, sp]]];
mine = ConstantArray[0., {nb, nb}];
Scan[Function[b, With[{ix = Join @@ (Range @@@ Values[b["Observables"]])}, mine[[ix, ix]] = b["W"]]], g3["Arrays"]["Blocks"]];
report["FCC-ee S3: the weights = the inverse of Sigma + S P S^T (60 digits), in units of the diagonal",
  Max[Abs[Flatten[N[(mine - full)/Sqrt[Outer[Times, Diagonal[full], Diagonal[full]]]]]]] < 1.*^-9];
report["the blocks that depend on the inputs are one block, the others are unchanged",
  Count[g3["Arrays"]["Blocks"], b_ /; b["Name"] === "blocks that depend on the SM inputs"] === 1 &&
  SubsetQ[ar["Blocks"], DeleteCases[g3["Arrays"]["Blocks"], b_ /; b["Name"] === "blocks that depend on the SM inputs"]] &&
  Sort[Flatten[(Range @@@ Values[#["Observables"]]) & /@ g3["Arrays"]["Blocks"]]] === Range[nb]];
lk = kept[lep, SMInputPriorsPDG2025]; lg = gone[lep, SMInputPriorsPDG2025];
row = SelectFirst[EvalPullTable[lg, {CHD -> 0.01}], #["Name"] === "MW" &];
With[{ib = First[First[Select[Join @@ (#["Observables"] & /@ lk["Arrays"]["Blocks"]), First[#] === "MW" &]][[2]]], a = lk["Arrays"]},
  With[{s = Normal[a["A"]][[ib]][[Flatten[Position[a["Variables"], #] & /@ shifts]]],
        r = a["R0"][[ib]] - 0.01 Normal[a["A"]][[ib, First[Flatten[Position[a["Variables"], CHD]]]]],
        e = Norm[{0.008, 0.004}]},
    report["the pull row of m_W: its own error with the parametric one added in quadrature",
      near[row["Chi2"], r^2/(e^2 + Total[(s (Last /@ (shifts /. (# -> {#, # /. Normal[SMInputPriorsPDG2025]} & /@ shifts))))^2]), 1.*^-6], row["Chi2"]]]];

(* wide priors: the weakest directions that the data still constrain. Reference: the eigenvalues of J J^T with 70 digits,
   J = V^(-1/2) A and V = Sigma + S P S^T *)
wide = Thread[shifts -> 1.];
wp = {GetObservables["Future", "ZandWpole_ee", EWPOTheory -> "S3"], GetObservables["Future", "AbovePole_ee", "tt_threshold", EWPOTheory -> "S3"]};
Module[{raw = quiet[BuildLikelihood["raw", Join @@ wp, "ParametricSM" -> "Linear"]], a, c, sm, cov, j, ref, wc, one, l, r, low, x, vals},
  a = raw["Arrays"]; wc = Complement[a["Variables"], shifts];
  c[vs_] := SetPrecision[Normal[a["A"]][[All, First[FirstPosition[a["Variables"], #]] & /@ vs]], 70];
  sm = c[shifts]; cov = ConstantArray[0, {Length[sm], Length[sm]}];
  Scan[Function[b, With[{ix = Join @@ (Range @@@ Values[b["Observables"]])}, cov[[ix, ix]] = Inverse[SetPrecision[(b["W"] + Transpose[b["W"]])/2, 70]]]], a["Blocks"]];
  j = LinearSolve[Transpose[CholeskyDecomposition[cov + sm . Transpose[sm]]], c[wc]];
  ref = N[2/Sqrt[Select[Eigenvalues[j . Transpose[j]], # > 10^-18 &]]];
  {one, l, r} = gone[#, wide] & /@ {Join @@ wp, wp[[1]], wp[[2]]};
  Scan[Function[c0, With[{d = quiet[HessianMarginalize[c0[[2]], wc]]["Directions"]},
      report["priors of width 1, " <> c0[[1]] <> ": all " <> ToString[Length[ref]] <> " directions, the weakest " <> ToString[Last[ref]],
        nearL[(#["Interval"][[2]] - #["Interval"][[1]])/2 & /@ d, ref, 1.*^-7], (#["Interval"][[2]] - #["Interval"][[1]])/2 & /@ d]]],
    {{"one build", one}, {"merged", quiet[MergeLikelihoods[{l, r}]]}, {"merged in the other order", quiet[MergeLikelihoods[{r, l}]]}}];
  (* along the weakest direction, where chi^2 = 4 is left after cancellations: value, line, quadratic form, plane, symbolic chi^2 *)
  low = N[LinearSolve[Transpose[j] . j + 10^-40 IdentityMatrix[Length[wc]], Transpose[j] . Eigenvectors[j . Transpose[j]][[Length[ref]]]]];
  x = low Sqrt[4/(#.# &[j . SetPrecision[low, 70]])];
  vals = {Chi2Function[one, wc, x], Chi2Slice[one, Thread[wc -> t x]] /. t -> 1.};
  report["... chi^2 = 4 on it: Chi2Function", near[vals[[1]], 4., 1.*^-5], vals];
  report["... Chi2Slice", near[vals[[2]], 4., 1.*^-5], vals];
  (* the matrix of machine numbers is good to its rounding, as without the option *)
  With[{m = Chi2QuadraticForm[one, wc]["Matrix"]}, report["... the matrix of Chi2QuadraticForm, to ten times its rounding bound",
    Abs[x . m . x - 4.] < 10 2.^-53 Abs[x] . Abs[m] . Abs[x], {x . m . x, 2.^-53 Abs[x] . Abs[m] . Abs[x]}]]];
Module[{o = quiet[GetObservables["Future", "ZandWpole_ee", All, All, {"AeFB", "AmuFB", "AtauFB"}, EWPOTheory -> "S3"]], pr = Append[SMInputPriorsFCCee, SMP["dalphaMZ"] -> 1.], var},
  var = quiet[HessianMarginalize[gone[#, pr], {CHD}]]["Covariance"][[1, 1]] &;
  report["one wide prior, three asymmetries with one common slope: the variance of CHD in one build and in a merge, against the inputs kept",
    With[{ref = quiet[HessianMarginalize[kept[o, pr], Prepend[shifts, CHD]]]["Covariance"][[1, 1]]},
      near[var[o]/ref, 1., 1.*^-10] && near[quiet[HessianMarginalize[MergeLikelihoods[gone[{#}, pr] & /@ Reverse[o]], {CHD}]]["Covariance"][[1, 1]]/ref, 1., 1.*^-10]]]];

(* ---------- 3. the priors ---------- *)
pr = {SMP["dMZ"] -> 2.*^-5, SMP["dmt"] - 0.01736 SMP["dalphas"] -> {0.001, 0.0015}, SMP["dMH"] -> 0.001,
  SMP["dalphas"] -> {-0.002, 0.007}, SMP["dalphaMZ"] -> {1.*^-4, 1.*^-4}};
Module[{k = kept[lep, pr], g = gone[lep, pr], v, x},
  v = g["Variables"]; x = Table[point[v], {3}];
  report["priors with a mean and on a combination", nearL[Chi2Function[g, v] /@ x, Chi2Function[k, v, "Profile" -> "SMInputs"] /@ x, 1.*^-10]];
  report["... the fitted inputs", nearL[shifts /. Chi2Function[g, v, x[[1]], "Details" -> True]["Profiled"],
    shifts /. Chi2Function[k, v, x[[1]], "Profile" -> "SMInputs", "Details" -> True]["Profiled"], 1.*^-10]];
  report["the priors as an Association", near[Chi2Function[gone[lep, Association[SMInputPriorsPDG2025]], v, x[[2]]], Chi2Function[lg, v, x[[2]]], 1.*^-14]]];
Module[{a = gone[GetObservables["Future", "ZandWpole_ee", "Z_pole", EWPOTheory -> "S1"], SMInputPriorsFCCee],
    b = gone[GetObservables["Future", "ZandWpole_ee", "W_pole", EWPOTheory -> "S1"], Append[SMInputPriorsFCCee, SMP["dmt"] -> {0, SMInputPriorsFCCee[SMP["dmt"]]}]], m},
  m = cap[MergeLikelihoods[{a, b}]];
  report["the widths s and {0, s} are the same prior in a merge", near[Chi2Function[m[[1]], {CHD}, {0.0015}],
    Chi2Function[gone[GetObservables["Future", "ZandWpole_ee", EWPOTheory -> "S1"], SMInputPriorsFCCee], {CHD}, {0.0015}], 1.*^-12], m[[2]]]];
Module[{f = Chi2Function[gone[lep, (# -> 1.*^-12) & /@ shifts], {CHD, CHWB}], h = Chi2Function[quiet[BuildLikelihood["fixed", lep]], {CHD, CHWB}]},
  report["very narrow priors: the likelihood with the inputs held", near[f[0.01, -0.003], h[0.01, -0.003], 1.*^-8]]];

(* ---------- 4. running, symmetry, coefficients, models ---------- *)
few = {CHD, CHWB, CHq3[3, 3], CuG[3, 3], Cuu[3, 3, 3, 3]};
Module[{k = kept[fcc["S3"], SMInputPriorsFCCee, "HiScale" -> 3000.], g = gone[fcc["S3"], SMInputPriorsFCCee, "HiScale" -> 3000.], x = point[few]},
  report["running from 3 TeV", near[Chi2Function[g, few, x], Chi2Function[k, few, x, "Profile" -> "SMInputs"], 1.*^-10]]];
Module[{k = kept[lep, SMInputPriorsPDG2025, "HiScale" -> LL], g = gone[lep, SMInputPriorsPDG2025, "HiScale" -> LL], n = gone[lep, SMInputPriorsPDG2025, "HiScale" -> 5000.], x = point[few]},
  report["a symbolic high scale, at a number", near[Chi2Function[g, few, x, "Fixed" -> {LL -> 5000.}], Chi2Function[k, few, x, "Fixed" -> {LL -> 5000.}, "Profile" -> "SMInputs"], 1.*^-10]];
  report["... = the build at that number", near[Chi2Function[g, few, x, "Fixed" -> {LL -> 5000.}], Chi2Function[n, few, x], 1.*^-9]];
  report["... as a variable (the direct route)", near[Chi2Function[g, Append[few, LL], Append[x, 5000.]], Chi2Function[n, few, x], 1.*^-9]];
  report["... \"Details\" at a number", nearL[shifts /. Chi2Function[g, few, x, "Fixed" -> {LL -> 5000.}, "Details" -> True]["Profiled"],
    shifts /. Chi2Function[n, few, x, "Details" -> True]["Profiled"], 1.*^-8]]];
Module[{g = gone[lep, SMInputPriorsPDG2025, "FlavorSymmetry" -> "U3^5"], i, v, x, k = kept[lep, SMInputPriorsPDG2025, "FlavorSymmetry" -> "U3^5"]},
  i = quiet[ImposeFlavorSymmetry[lg, "U3^5"]]; v = g["Variables"]; x = point[v];
  report["a flavor symmetry in the build", near[Chi2Function[g, v, x], Chi2Function[k, v, x, "Profile" -> "SMInputs"], 1.*^-10]];
  report["... = the symmetry imposed on the likelihood", i["Variables"] === v && near[Chi2Function[i, v, x], Chi2Function[g, v, x], 1.*^-12]]];
Module[{g = gone[lep, SMInputPriorsPDG2025, "Coefficients" -> {CHD, CHWB}]},
  report["\"Coefficients\"", g["Variables"] === {CHD, CHWB} && near[Chi2Function[g, {CHD, CHWB}, {0.01, -0.004}], Chi2Function[lg, {CHD, CHWB}, {0.01, -0.004}], 1.*^-12]]];
rules = {CHq1[3, 3] -> yU^2 (1000/MU)^2/4, CHq3[3, 3] -> -yU^2 (1000/MU)^2/4, CHD -> -0.01 yU^2 (1000/MU)^2};
Module[{k = kept[fcc["S1"], SMInputPriorsFCCee, "Model" -> rules, "HiScale" -> MU], g = gone[fcc["S1"], SMInputPriorsFCCee, "Model" -> rules, "HiScale" -> MU], a, b},
  report["a model whose high scale is its mass", g["Variables"] === {MU, yU} &&
    near[Chi2Function[g, {yU, MU}, {1.2, 5000.}], Chi2Function[k, {yU, MU}, {1.2, 5000.}, "Profile" -> "SMInputs"], 1.*^-10]];
  report["... its gradient", nearL[Chi2Gradient[g, {yU, MU}, {1.2, 5000.}], Chi2Gradient[k, {yU, MU}, {1.2, 5000.}, "Profile" -> "SMInputs"], 1.*^-8]];
  report["... \"Details\"", nearL[shifts /. Chi2Function[g, {yU, MU}, {1.2, 5000.}, "Details" -> True]["Profiled"],
    shifts /. Chi2Function[k, {yU, MU}, {1.2, 5000.}, "Details" -> True, "Profile" -> "SMInputs"]["Profiled"], 1.*^-9]];
  a = First[SingleOperatorBounds[g, {MU}, "Fixed" -> {yU -> 1}, "Details" -> True]];
  b = a["Lower"];
  report["... the limit on its mass: the profiled chi2 is 4 above the SM there",
    near[Chi2Function[k, {yU, MU}, {1., b}, "Profile" -> "SMInputs"], 4., 1.*^-6], b]];
Module[{g = gone[lep, SMInputPriorsPDG2025, "Model" -> rules, "HiScale" -> 3000.], k = kept[lep, SMInputPriorsPDG2025, "Model" -> rules, "HiScale" -> 3000.]},
  report["a model with a number for its high scale", near[Chi2Function[g, {yU, MU}, {1.2, 5000.}], Chi2Function[k, {yU, MU}, {1.2, 5000.}, "Profile" -> "SMInputs"], 1.*^-10]]];

(* ---------- 5. bounds, planes, HessianMarginalize ---------- *)
g1 = gone[fcc["S1"], SMInputPriorsFCCee]; k1 = kept[fcc["S1"], SMInputPriorsFCCee];
Module[{cs = {CHD, CHWB, CHl3[1, 1], CHq3[3, 3], CH}, b, f},
  b = SingleOperatorBounds[g1, cs, "Details" -> True];
  report["bounds: the profiled chi2 is 4 above its minimum at both ends",
    And @@ MapThread[Function[{c, r}, f = Chi2Function[k1, {c}, "Profile" -> "SMInputs"];
      near[f[r["Lower"]] - r["Chi2Min"], 4., 1.*^-6] && near[f[r["Upper"]] - r["Chi2Min"], 4., 1.*^-6] && near[f[r["Minimum"]], r["Chi2Min"], 1.*^-8]], {cs, b}]];
  report["... wider than with the inputs held", And @@ MapThread[#1["Upper"] >= (1 - 1.*^-9) #2["Upper"] &,
    {b, SingleOperatorBounds[quiet[BuildLikelihood["fixed", fcc["S1"]]], cs, "Details" -> True]}]]];
Module[{a = quiet[DeltaChi2[lg, {CHD, CHWB}]], b = quiet[DeltaChi2[lk, {CHD, CHWB}, "Profile" -> "SMInputs"]]},
  report["a plane: minimum and values of the plane with \"Profile\"", near[a["Chi2Min"], b["Chi2Min"], 1.*^-9] &&
    near[a["Function"][0.01, -0.002], b["Function"][0.01, -0.002], 1.*^-8]]];
Module[{a = quiet[HessianMarginalize[lg, {CHD, CHWB, CHl3[1, 1]}]], b = quiet[HessianMarginalize[lk, Join[{CHD, CHWB, CHl3[1, 1]}, shifts]]]},
  report["HessianMarginalize = the marginal over the listed inputs", nearL[Flatten[a["Covariance"]], Flatten[b["Covariance"][[;; 3, ;; 3]]], 1.*^-8]]];
report["Chi2QuadraticForm and Chi2Hessian", near[{0.01, -0.002} . Chi2QuadraticForm[lg, {CHD, CHWB}]["Matrix"] . {0.01, -0.002},
  {0.01, -0.002} . Chi2Hessian[lg, {CHD, CHWB}] . {0.01, -0.002}/2, 1.*^-10]];

(* ---------- 6. merges, replay, files ---------- *)
parts = {GetObservables["Future", "ZandWpole_ee", EWPOTheory -> "S3"], GetObservables["Future", "AbovePole_ee", "tt_threshold", EWPOTheory -> "S3"],
  GetObservables["Future", "AbovePole_ee", "Higgs", EWPOTheory -> "S3"]};
pl = gone[#, SMInputPriorsFCCee] & /@ parts;
higgsPlain = quiet[BuildLikelihood["ZH, no option", parts[[3]]]];
v3 = g3["Variables"]; x3 = point[v3]; ref3 = Chi2Function[g3, v3, x3];
report["the pole data and the threshold scan give one block each", Length /@ (#["Arrays"]["Blocks"] & /@ pl[[;; 2]]) === {1, 1}];
Scan[Function[o, Module[{m = quiet[MergeLikelihoods[pl[[o]]]]},
    report["a merge in the order " <> ToString[o] <> " = one build", Sort[m["Variables"]] === Sort[v3] && near[Chi2Function[m, v3, x3], ref3, 1.*^-10], Chi2Function[m, v3, x3], ref3];
    report["... its symbolic chi2 and its stamp", near[m["Chi2"] /. Thread[v3 -> x3], ref3, 1.*^-9] && ListQ[m["Options"]["SMInputPriors"]]]]],
  {{1, 2, 3}, {2, 3, 1}, {3, 1, 2}}];
Module[{m = cap[MergeLikelihoods[{MergeLikelihoods[pl[[{2, 1}]]], higgsPlain}]], r, r0},
  report["a merge of a merge, with data that do not depend on the inputs built without the option, and no WARNING",
    near[Chi2Function[m[[1]], v3, x3], ref3, 1.*^-10] && !said[m[[2]], "WARNING"], m[[2]]];
  report["... that likelihood first", near[Chi2Function[quiet[MergeLikelihoods[{higgsPlain, pl[[1]], pl[[2]]}]], v3, x3], ref3, 1.*^-10]];
  r = quiet[EvalPullTable[m[[1]], {CHD -> 0.001}]]; r0 = quiet[EvalPullTable[g3, {CHD -> 0.001}]];
  report["... its pull rows", nearL[Sort[#["Chi2"] & /@ r], Sort[#["Chi2"] & /@ r0], 1.*^-9]];
  report["the replay of its pull rows", nearL[Sort[#["Chi2"] & /@ quiet[EvalPullTable[BuildPullTable[MergeLikelihoods[{MergeLikelihoods[
      gone[#, SMInputPriorsFCCee, "BuildPullTable" -> False] & /@ parts[[{2, 1}]]], higgsPlain}]], {CHD -> 0.001}]]], Sort[#["Chi2"] & /@ r0], 1.*^-9]]];
report["the fitted inputs after a merge", nearL[shifts /. Chi2Function[quiet[MergeLikelihoods[pl[[{3, 1, 2}]]]], v3, x3, "Details" -> True]["Profiled"],
  shifts /. Chi2Function[g3, v3, x3, "Details" -> True]["Profiled"], 1.*^-9]];
Module[{a = gone[#, SMInputPriorsFCCee, "Model" -> rules, "HiScale" -> MU] & /@ parts, m, w = gone[fcc["S3"], SMInputPriorsFCCee, "Model" -> rules, "HiScale" -> MU]},
  m = quiet[MergeLikelihoods[a]];
  report["a merge of models", near[Chi2Function[m, {yU, MU}, {1.1, 6000.}], Chi2Function[w, {yU, MU}, {1.1, 6000.}], 1.*^-9]]];
Module[{a = gone[#, SMInputPriorsFCCee, "HiScale" -> LL, "Coefficients" -> {CHD, CHWB}] & /@ parts, m, w = gone[fcc["S3"], SMInputPriorsFCCee, "HiScale" -> LL, "Coefficients" -> {CHD, CHWB}]},
  m = quiet[MergeLikelihoods[a]];
  report["a merge with a symbolic high scale", near[Chi2Function[m, {CHD, CHWB, LL}, {0.001, 0.0004, 6000.}], Chi2Function[w, {CHD, CHWB, LL}, {0.001, 0.0004, 6000.}], 1.*^-9]]];
Module[{n = gone[lep, SMInputPriorsPDG2025, "BuildPullTable" -> False], t},
  t = quiet[BuildPullTable[n]];
  report["BuildPullTable = the rows of the build", nearL[#["Chi2"] & /@ EvalPullTable[t, {CHWB -> 0.004}], #["Chi2"] & /@ EvalPullTable[lg, {CHWB -> 0.004}], 1.*^-12]];
  t = gone[lep, SMInputPriorsPDG2025, "Pulls" -> "bins"];
  report["pull rows per bin", near[SelectFirst[EvalPullTable[t, {CHD -> 0.01}], #["Name"] === "MW" &]["Chi2"], row["Chi2"], 1.*^-10]]];
ttLik = quiet[BuildLikelihood["tt", GetObservables["Current", "Top_LHC", "tt"]]];
(* data that do not depend on the inputs, built with the option and first, then the pole data with the inputs held *)
Module[{t = gone[GetObservables["Current", "Top_LHC", "tt"], SMInputPriorsPDG2025, "BuildPullTable" -> False],
    h = quiet[BuildLikelihood["held", lep, "BuildPullTable" -> False]], m, c},
  m = quiet[MergeLikelihoods[{t, h}]];
  report["a merge whose dependent data hold the inputs: the chi2 and the replayed pull rows are those with the inputs held",
    smInputStamp[m["Options"]] === None && near[Chi2Function[m, {CHD}, {0.01}], Chi2Function[t, {CHD}, {0.01}] + Chi2Function[h, {CHD}, {0.01}], 1.*^-11] &&
    near[SelectFirst[EvalPullTable[quiet[BuildPullTable[m]], {CHD -> 0.01}], #["Name"] === "MW" &]["Chi2"],
      SelectFirst[EvalPullTable[quiet[BuildPullTable[h]], {CHD -> 0.01}], #["Name"] === "MW" &]["Chi2"], 1.*^-12]]];
dir = CreateDirectory[];
Scan[Function[ext, Module[{f = FileNameJoin[{dir, "lik" <> ext}], l, u},
    quiet[ExportLikelihood[lg, f]]; l = quiet[ImportLikelihood[f]];
    report["a file " <> ext, near[Chi2Function[l, {CHD, CHWB}, {0.01, -0.004}], Chi2Function[lg, {CHD, CHWB}, {0.01, -0.004}], 1.*^-14] &&
      l["Options"]["SMInputPriors"] === lg["Options"]["SMInputPriors"]];
    u = quiet[MergeLikelihoods[{l, ttLik}]];
    report["... merged with other data", near[Chi2Function[u, {CHD, CuG[3, 3]}, {0.01, 0.1}],
      Chi2Function[lg, {CHD}, {0.01}] + Chi2Function[ttLik, {CHD, CuG[3, 3]}, {0.01, 0.1}], 1.*^-11]]]], {".wxf", ".m"}];
DeleteDirectory[dir, DeleteContents -> True];

(* ---------- 7. ERRORs; without the option ---------- *)
bl[opts___] := cap[BuildLikelihood["x", lep, opts, "Verbose" -> False]];
Scan[report["ERROR: " <> #[[1]], errQ[#[[2]], #[[3]]], #[[2, 2]]] &, {
  {"\"SMInputPriors\" -> a name", bl["SMInputPriors" -> "PDG2025"], "SMInputPriorsPDG2025"},
  {"an empty list", bl["SMInputPriors" -> {}], "SMInputPriors"},
  {"a prior on a coefficient", bl["SMInputPriors" -> Append[Normal[SMInputPriorsPDG2025], CHD -> 0.1]], "CHD"},
  {"a negative width", bl["SMInputPriors" -> {SMP["dmt"] -> -0.1}], "SMInputPriors"},
  {"an input without a prior", bl["SMInputPriors" -> DeleteCases[Normal[SMInputPriorsPDG2025], SMP["dmt"] -> _]], "no prior for SMP[\"dmt\"]"},
  {"two priors on one input", bl["SMInputPriors" -> Append[Normal[SMInputPriorsPDG2025], SMP["dmt"] -> 0.1]], "more than one prior"},
  {"one combination for two inputs", bl["SMInputPriors" -> {SMP["dMZ"] -> 1.*^-5, SMP["dMH"] -> 0.001, SMP["dalphaMZ"] -> 1.*^-4, SMP["dmt"] - SMP["dalphas"] -> 0.01}], "separately"},
  {"with \"ParametricSM\" -> \"Quadratic\"", bl["SMInputPriors" -> SMInputPriorsPDG2025, "ParametricSM" -> "Quadratic"], "linear in the inputs"},
  {"an override that is not linear in the inputs", bl["SMInputPriors" -> SMInputPriorsPDG2025, "Overrides" -> {"MW" -> CHD SMP["dmt"]}], "not linear in the SM inputs"},
  {"AddPriors on an input", cap[AddPriors[lg, {SMP["dmt"] -> 0.1}]], "integrated out"},
  {"... with \"AllowAbsent\"", cap[AddPriors[lg, {SMP["dmt"] -> 0.1}, "AllowAbsent" -> True]], "integrated out"},
  {"Chi2Function in an input", cap[Chi2Function[lg, {CHD, SMP["dmt"]}]], "integrated out"},
  {"an input in \"Fixed\"", cap[Chi2Function[lg, {CHD}, "Fixed" -> {SMP["dmt"] -> 0.1}]], "integrated out"},
  {"an input in a point", cap[EvalPullTable[lg, {SMP["dmt"] -> 0.1}]], "integrated out"},
  {"\"Profile\" -> \"SMInputs\"", cap[Chi2Function[lg, {CHD}, "Profile" -> "SMInputs"]], "integrated out already"},
  {"\"Profile\" of an input", cap[Chi2Function[lg, {CHD}, "Profile" -> {SMP["dmt"]}]], "integrated out"},
  {"\"Profile\" of the inputs and a coefficient, Chi2Function", cap[Chi2Function[lg, {CHD, CHWB}, "Profile" -> {"SMInputs", CHl3[1, 1]}]], "integrated out already"},
  {"... a plane", cap[DeltaChi2[lg, {CHD, CHWB}, "Profile" -> {"SMInputs", CHl3[1, 1]}]], "integrated out already"},
  {"... an entry of its own in a list of likelihoods", cap[DeltaChi2[{lg, lk}, {CHD, CHWB}, "Profile" -> {{SMP["dmt"]}, None}]], "integrated out"},
  {"... \"SMInputs\" in such an entry", cap[DeltaChi2[{lg, lk}, {CHD, CHWB}, "Profile" -> {"SMInputs", None}]], "integrated out already"},
  {"a merge with other priors", cap[MergeLikelihoods[{pl[[1]], gone[parts[[2]], SMInputPriorsPDG2025]}]], "do not treat the SM inputs in the same way"},
  {"a merge with inputs held", cap[MergeLikelihoods[{pl[[2]], BuildLikelihood["h", parts[[1]], "Verbose" -> False]}]], "do not treat the SM inputs in the same way"},
  {"a merge with inputs kept", cap[MergeLikelihoods[{pl[[2]], BuildLikelihood["h", parts[[1]], "ParametricSM" -> "Linear", "Verbose" -> False]}]], "do not treat the SM inputs in the same way"},
  {"\"Combine\" of two that depend on the inputs", cap[DeltaChi2[pl[[;; 2]], {CHD, CHWB}, "Combine" -> True]], "Merge them with MergeLikelihoods"}}];
With[{c = cap[BuildPullTable[lg, "SMInputPriors" -> None]]},
  report["ERROR: BuildPullTable with another \"SMInputPriors\"", c[[1]] === $Failed && said[c[[2]], "SMInputPriors"]]];
Module[{d = quiet[DeltaChi2[{lg, lk}, {CHD, CHWB}, "Profile" -> "SMInputs"]]},
  report["one \"Profile\" -> \"SMInputs\" for a likelihood with the inputs integrated out and one with them as variables: the same plane",
    near[d[[1]]["Chi2Min"], d[[2]]["Chi2Min"], 1.*^-9] && near[d[[1]]["Function"][0.01, -0.002], d[[2]]["Function"][0.01, -0.002], 1.*^-8]]];
Module[{g = quiet[BuildLikelihood["GamZ", GetObservables["Current", "ZandWpole_ee", All, All, "GamZ"]]], w = quiet[BuildLikelihood["MW", GetObservables["Current", "ZandWpole_ee", All, All, "MW"]]],
    t = gone[GetObservables["Current", "Top_LHC", "4top"], SMInputPriorsPDG2025], c},
  c = cap[DeltaChi2[{g, w, t}, {CHD, CHWB}, "Combine" -> True]];
  report["\"Combine\" of data with the inputs held and data that do not depend on them, built with the option", ListQ[c[[1]]], c[[2]]]];
Module[{c = quiet[DeltaChi2[{pl[[1]], higgsPlain}, {CHD, CHWB}, "Combine" -> True]], m = quiet[MergeLikelihoods[{pl[[1]], higgsPlain}]]},
  report["\"Combine\" with data that do not depend on the inputs", near[Last[c]["Function"][0.0004, 0.0002],
    Chi2Function[m, {CHD, CHWB}, {0.0004, 0.0002}] - Last[c]["Chi2Min"], 1.*^-8]]];
Module[{l = quiet[BuildLikelihood["plain", lep]]},
  report["without the option: no stamp and no key of the arrays", !KeyExistsQ[l["Options"], "SMInputPriors"] && !KeyExistsQ[l["Arrays"], "SMInputs"]]];
Module[{c = cap[BuildLikelihood["LHC", GetObservables["Current", "Top_LHC", "tt"], "SMInputPriors" -> SMInputPriorsPDG2025]], l = quiet[BuildLikelihood["LHC", GetObservables["Current", "Top_LHC", "tt"]]]},
  report["data that do not depend on the inputs: the same likelihood", c[[1]]["Arrays"]["Blocks"] === l["Arrays"]["Blocks"] && c[[1]]["Arrays"]["R0"] === l["Arrays"]["R0"]]];

Print[];
Print["test_sminputs: ", count - fails, " PASS, ", fails, " FAIL"];
Exit[If[fails === 0, 0, 1]],
Print["FAIL  unexpected abort"]; Exit[1]]
