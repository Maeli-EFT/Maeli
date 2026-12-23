(* ============================================================
   tests/test_hessian.wl -- HessianMarginalize, priors on a linear combination and "Profile".

   Run:  WolframKernel -script tests/test_hessian.wl      (a few minutes)
   Exit code 1 on any FAIL or an unexpected abort. Public data only.

   What is checked:
   1. A prior on a linear combination (AddPriors) on every route: Chi2Function, Chi2Gradient, Chi2Hessian,
      Chi2QuadraticForm, the symbolic chi2, Chi2Slice, a plane, SingleOperatorBounds, EvalPullTable, the replay
      (BuildPullTable), MergeLikelihoods, ExportLikelihood / ImportLikelihood: each against the likelihood
      without the prior plus the prior's term written by hand.
   2. Its ERRORs: a constant, a nonlinear term, a complex or zero coefficient, a symbol that is no variable, a
      combination that holds a parameter of a model, a likelihood with a symbolic high scale, a change of coordinates
      that replaces one of its variables.
   3. HessianMarginalize on a Gaussian likelihood with priors: covariance, best fit, minimum = a 40-digit inverse of
      the quadratic form; marginalized intervals = profiling (Newton with the exact gradient and Hessian) to 1e-8;
      individual intervals; "EffScale"; weak directions = the eigenvectors of the covariance.
   4. Flat directions: the counts (FCC-ee pole data S1: NLO 160 of 178, LO 7 of 23); a
      variable the chi2 does not depend on is flat and leaves the others' intervals as they were (pseudo-inverse); a
      combination prior on a flat direction removes it.
   5. A reference: C_HD = -kappa^2/M^2 at mu = M, FCC-ee pole S0 + top threshold, LO, one-loop
      running, priors on the SM inputs with the PS top mass as a combination; limit on M at kappa = 1 and
      Delta chi2 = 2.71: 25.5936 TeV profiled, 34.0704 TeV with alpha_em fixed (from an independent
      profiling outside Maeli).
   6. BoundTable of a result (also the directions); the ERRORs of HessianMarginalize (a chi2 that is not quadratic, "Model", options).
   7. A prior on a combination on a likelihood built with "Model": value, gradient, Hessian, slice, quadratic form,
      the replay, a merge, a file, against the likelihood in coefficients with the same prior.
   8. "Profile" in Chi2Function and Chi2Gradient on the three routes (coefficients, a model, a model whose high scale
      is tied to a parameter): the value and the profiled variables = Newton with the exact gradient and Hessian, the
      gradient = finite differences, "Details"; the reference of section 5 again through a model likelihood with
      "Profile" (25.5936 / 34.0704 TeV).
   9. "Profile" in DeltaChi2 and DeltaChi2Plot: the four kinds of plane (a polynomial plane of coefficients, the
      option "Model", a plane of a model likelihood on the exact and the numerical route, on real and on Asimov data)
      against Chi2Function with "Profile"; "Combine" = the profile of the merged likelihood; one entry per likelihood;
      the key "Profile", absent without the option.
  10. The ERRORs of "Profile": an axis or a "Fixed" variable profiled, a parameter of a model, a quadratic term, no SM
      input shift, a variable no likelihood has, a variable twice, a wrong spec, "Details", Chi2Hessian, "Combine"
      with different specs, a flat direction.
  11. Further cases: the order of calls on a running model (the cache of
      its scale), an ill-conditioned profile against a 60-digit minimum (accessor and plane), the minimum of
      HessianMarginalize from the residual, the SM-side reference of a profiled quartic plane, a component along a
      flat direction, a merge of model likelihoods with one prior on both, a prior-only variable in the SM point of a
      model, the four Current classes, a plane with 14 profiled variables in 128 MB, a rule without a derivative, the
      flat combination in the variables' units, a fixed variable that only a prior holds.
  12. Difficult profiled planes: a profiled variable held by a much narrower prior
      than its own (the expression of the plane loses its digits; it must not be used), a model that is not real
      in part of the plane in one of two combined likelihoods, and a model likelihood whose slice with the
      profiled variables at 0 is constant while the profiled chi2 is not; a control that real
      data keep the exact route.
  13. The search lines of a profiled model plane from numbers: no profiled variable as a symbol, the
      minimum against direct minimizations, the coefficients of a line, the check for quadratic terms.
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
okQ[c_] := c[[1]] =!= $Aborted && !said[c[[2]], "ERROR"];
near[a_?NumericQ, b_?NumericQ, t_ : 10.^-9] := Abs[a - b] <= t Max[1., Abs[b]];
near[__] := False;
nearL[a_List, b_List, t_ : 10.^-9] := Length[a] === Length[b] && And @@ MapThread[near[#1, #2, t] &, {a, b}];
nearL[__] := False;

(* ---------- 1. a prior on a combination, on every route ---------- *)
lik0 = quiet[BuildLikelihood["lep", GetObservables["Current", "ZandWpole_ee"], "ParametricSM" -> "Linear"]];
key = SMP["dmt"] - 0.01736 SMP["dalphas"]; mu = 0.0003; sg = 0.001449;
lik = AddPriors[lik0, {key -> {mu, sg}, CHD -> 0.05}];
vs = {CHD, CHWB, SMP["dmt"], SMP["dalphas"], SMP["dMZ"]};
pt = {0.01, -0.02, 0.002, 0.003, 0.0001};
term[x_] := ((x[[3]] - 0.01736 x[[4]] - mu)/sg)^2 + (x[[1]]/0.05)^2;
ref[x_] := Chi2Function[lik0, vs][x] + term[x];
report["combination prior: stored as given", MemberQ[lik["Options"]["Priors"], key -> {mu, sg}]];
report["combination prior: Chi2Function", near[Chi2Function[lik, vs][pt], ref[pt], 1.*^-13]];
gfd = (ref[pt + 1.*^-6 UnitVector[5, #]] - ref[pt - 1.*^-6 UnitVector[5, #]])/2.*^-6 & /@ Range[5];
report["combination prior: Chi2Gradient = finite differences", Max[Abs[Chi2Gradient[lik, vs, pt] - gfd]] <= 1.*^-6 Max[Abs[gfd]]];
qf = Chi2QuadraticForm[lik, vs];
report["combination prior: Chi2Hessian = 2 x the matrix of Chi2QuadraticForm",
  Max[Abs[Chi2Hessian[lik, vs, pt] - 2 qf["Matrix"]]] <= 1.*^-12 Max[Abs[qf["Matrix"]]]];
report["combination prior: Chi2QuadraticForm", near[qf["Constant"] + qf["Linear"] . pt + pt . qf["Matrix"] . pt, ref[pt], 1.*^-12]];
report["combination prior: the symbolic chi2",
  near[lik["Chi2"] /. Join[Thread[vs -> pt], Thread[Complement[lik["Variables"], vs] -> 0]], ref[pt], 1.*^-12]];
report["combination prior: Chi2Slice", near[Chi2Slice[lik, {SMP["dmt"], SMP["dalphas"] -> 0.003}] /. SMP["dmt"] -> 0.002,
  Chi2Function[lik, {SMP["dmt"], SMP["dalphas"]}][{0.002, 0.003}], 1.*^-12]];
dp = quiet[DeltaChi2[lik, {SMP["dmt"], -0.004, 0.004}, {SMP["dalphas"], -0.004, 0.004}, "Minimum" -> "SM"]];
report["combination prior: a plane of its two variables",
  near[dp["Function"][0.002, 0.003],
    Chi2Function[lik, {SMP["dmt"], SMP["dalphas"]}][{0.002, 0.003}] - Chi2Function[lik, {}][], 1.*^-9]];
b1 = quiet[SingleOperatorBounds[lik, {SMP["dmt"], SMP["dalphas"]}]];
b0 = quiet[SingleOperatorBounds[AddPriors[lik0, {SMP["dmt"] -> {mu, sg}, CHD -> 0.05}], {SMP["dmt"]}]];
report["combination prior: on the line of SMP[\"dmt\"] (dalphas at 0) = the prior on SMP[\"dmt\"] alone",
  nearL[b1[SMP["dmt"]]["Interval"], b0[SMP["dmt"]]["Interval"], 1.*^-10]];
alphaLine = Chi2Function[lik, {SMP["dalphas"]}];
report["combination prior: the bound on the line of SMP[\"dalphas\"] reaches the level 4",
  And @@ (near[alphaLine[#] - Min[alphaLine /@ Range[-0.05, 0.05, 0.0005]], 4., 1.*^-3] & /@ b1[SMP["dalphas"]]["Interval"])];
pr = Select[quiet[EvalPullTable[lik, Thread[vs -> pt]]], #["Experiment"] === "prior" &];
report["combination prior: its pull row (name and value)",
  MemberQ[pr[[All, "Name"]], "-0.01736 dalphas + dmt_prior"] &&
  near[SelectFirst[pr, #["Name"] === "-0.01736 dalphas + dmt_prior" &]["Chi2"], ((0.002 - 0.01736 0.003 - mu)/sg)^2, 1.*^-12],
  pr[[All, "Name"]]];
lr = quiet[BuildPullTable[lik]];
report["combination prior: the replay (BuildPullTable)", near[Chi2Function[lr, vs][pt], ref[pt], 1.*^-13]];
dy = quiet[BuildLikelihood["dy", GetObservables["Future", "ZandWpole_ee", All, "Z3-FCCee1"]]];
mg = quiet[MergeLikelihoods[{lik, dy}]];
report["combination prior: MergeLikelihoods keeps it",
  MemberQ[First /@ mg["Options"]["Priors"], key] &&
  near[Chi2Function[mg, vs][pt], ref[pt] + Chi2Function[dy, {CHD, CHWB}, "AllowAbsent" -> True][pt[[{1, 2}]]], 1.*^-12]];
tmp = FileNameJoin[{$TemporaryDirectory, "test_hessian_" <> ToString[$ProcessID] <> ".wxf"}];
quiet[ExportLikelihood[lik, tmp]]; li = quiet[ImportLikelihood[tmp]]; Quiet[DeleteFile[tmp]];
report["combination prior: ExportLikelihood / ImportLikelihood", near[Chi2Function[li, vs][pt], ref[pt], 1.*^-13]];

(* ---------- 2. its ERRORs ---------- *)
report["ERROR: a combination with a constant", errQ[cap[AddPriors[lik0, {CHD + 0.1 -> 0.05}]], "invalid prior rule"]];
report["ERROR: a nonlinear combination", errQ[cap[AddPriors[lik0, {CHD^2 + CHWB -> 0.05}]], "invalid prior rule"]];
report["ERROR: a complex coefficient", errQ[cap[AddPriors[lik0, {CHD + I CHWB -> 0.05}]], "invalid prior rule"]];
report["ERROR: an SM-input shift that is not one of the five in a combination",
  errQ[cap[AddPriors[lik0, {SMP["dmt"] + SMP["dfoo"] -> 0.05}]], "invalid prior rule"]];
uRules = {CHD -> -yy^2 (1/MM)^2};
mlik = quiet[BuildLikelihood["model", GetObservables["Current", "ZandWpole_ee", "W_pole"], "Model" -> uRules, "ParametricSM" -> "Linear"]];
report["ERROR: a combination prior that holds a parameter of the model",
  errQ[cap[AddPriors[mlik, {SMP["dmt"] - 0.01 yy -> 0.001}]], "parameter of the model"]];
slik = quiet[BuildLikelihood["scale", GetObservables["Current", "ZandWpole_ee", "W_pole"], "HiScale" -> LL, "Coefficients" -> {CHD, CHWB},
  "ParametricSM" -> "Linear"]];
report["ERROR: a combination prior on a likelihood with a symbolic high scale",
  errQ[cap[AddPriors[slik, {SMP["dmt"] - 0.01 SMP["dalphas"] -> 0.001}]], "not available"]];
fl = quiet[BuildLikelihood["rb", GetObservables["Current", "ZandWpole_ee"]]];
report["ERROR: a change of coordinates that replaces a variable of a combination prior",
  errQ[cap[ImposeFlavorSymmetry[AddPriors[fl, {CHl3[1, 1] - CHl3[2, 2] -> 0.01}], "U3^5"]], "prior"]];
report["control: a single-variable prior is unchanged in form", lik["Options"]["Priors"][[2]] === (CHD -> {0, 0.05})];

(* ---------- 3. HessianMarginalize on a Gaussian likelihood ---------- *)
lepPole = GetObservables["Current", "ZandWpole_ee"];
likP = AddPriors[lik0, Join[Normal[KeyDrop[SMInputPriorsFCCee, SMP["dmt"]]], {key -> 0.00144877}]];
hv = {CHD, CHWB, CHl3[1, 1], CHl3[2, 2], Cll[1, 2, 2, 1], SMP["dMZ"], SMP["dmt"], SMP["dMH"], SMP["dalphas"], SMP["dalphaMZ"]};
hm = HessianMarginalize[likP, hv];
q = Chi2QuadraticForm[likP, hv]; fh = SetPrecision[q["Matrix"], 40]; bh = SetPrecision[q["Linear"], 40];
cv = Inverse[fh]; vex = -cv . bh/2;
report["HessianMarginalize: covariance = a 40-digit inverse", Max[Abs[(Diagonal[hm["Covariance"]] - Diagonal[cv])/Diagonal[cv]]] < 1.*^-9];
report["HessianMarginalize: best fit = the 40-digit solution", Max[Abs[hm["BestFit"] - vex]/(Abs[vex] + 1.*^-12)] < 1.*^-6];
report["HessianMarginalize: the minimum", near[hm["Chi2Min"], q["Constant"] + bh . vex + vex . fh . vex, 1.*^-12] &&
  near[Chi2Function[likP, hv][hm["BestFit"]], hm["Chi2Min"], 1.*^-12]];
report["HessianMarginalize: marginalized = best fit +- Sqrt[4 (F^-1)_ii]",
  And @@ Table[nearL[hm["Bounds"][hv[[i]]]["Marginalized"], N[vex[[i]] + {-1, 1} Sqrt[4 cv[[i, i]]]], 1.*^-9], {i, Length[hv]}]];
report["HessianMarginalize: individual = -b_i/(2 F_ii) +- Sqrt[4/F_ii]",
  And @@ Table[nearL[hm["Bounds"][hv[[i]]]["Individual"],
    -q["Linear"][[i]]/(2 q["Matrix"][[i, i]]) + {-1, 1} Sqrt[4/q["Matrix"][[i, i]]], 1.*^-12], {i, Length[hv]}]];
(* profiling with Newton steps on the exact gradient and Hessian *)
profAt[i_, x_] := Module[{others = Delete[Range[Length[hv]], i], z, full, k},
  z = hm["BestFit"][[others]];
  full[w_] := Insert[w, x, i];
  Do[z = z - LinearSolve[Chi2Hessian[likP, hv, full[z]][[others, others]], Chi2Gradient[likP, hv, full[z]][[others]]], {k, 3}];
  Chi2Function[likP, hv][full[z]]];
report["HessianMarginalize: the profiled chi2 at both edges is the minimum + 4 (CHD, CHWB, Cll, SMP[\"dmt\"])",
  And @@ Flatten[Table[near[profAt[i, #] - hm["Chi2Min"], 4., 1.*^-8] & /@ hm["Bounds"][hv[[i]]]["Marginalized"], {i, {1, 2, 5, 7}}]]];
report["HessianMarginalize: EffScale = 1/Sqrt[max |edge|] for coefficients, missing for SM-input shifts",
  near[hm["Bounds"][CHD]["EffScale"], 1/Sqrt[Max[Abs[hm["Bounds"][CHD]["Marginalized"]]]], 1.*^-14] &&
  MissingQ[hm["Bounds"][SMP["dmt"]]["EffScale"]]];
report["HessianMarginalize: no flat direction here", hm["FlatDirections"] === {}];
hmW = HessianMarginalize[likP, hv, "WeakScale" -> 10.];
report["HessianMarginalize: weak directions = eigenvectors of the coefficients' covariance, weaker than \"WeakScale\"",
  hmW["WeakDirections"] =!= {} && And @@ Map[Function[w, With[{u = Values[w["Combination"]], idx = Flatten[Position[hv, #] & /@ Keys[w["Combination"]]]},
    near[(w["Interval"][[2]] - w["Interval"][[1]])/2, Sqrt[4 u . hmW["Covariance"][[idx, idx]] . u], 1.*^-6] && w["EffScale"] < 10.]],
    hmW["WeakDirections"]]];
(* the directions: the eigenvectors of F for the coefficients, with the listed shifts marginalized *)
dirVec[d_, vs_] := Lookup[Association[d["Combination"]], vs, 0.];
report["HessianMarginalize, \"Directions\": the inverse of the coefficients' covariance is diagonal in them, with 4/(half-width)^2; orthonormal, strongest first, the largest component first and positive",
  With[{ds = hm["Directions"], k = Range[5]}, With[{U = dirVec[#, hv[[k]]] & /@ ds, G = N[Inverse[cv[[k, k]]]], hw = (#["Interval"][[2]] - #["Interval"][[1]])/2 & /@ ds},
    Length[ds] === 5 && Max[Abs[U . Transpose[U] - IdentityMatrix[5]]] < 1.*^-12 && OrderedQ[hw] &&
    Max[Abs[(Diagonal[U . G . Transpose[U]] hw^2/4) - 1]] < 1.*^-8 &&
    Max[Abs[Flatten[Table[If[i === j, 0., (U[[i]] . G . U[[j]]) hw[[i]] hw[[j]]/4], {i, 5}, {j, 5}]]]] < 1.*^-8 &&
    AllTrue[ds, #["Combination"][[1, 2]] === Max[Abs[Values[#["Combination"]]]] &&
      near[#["EffScale"], 1/Sqrt[Max[Abs[#["Interval"]]]], 1.*^-12] &]]]];
(* the center against 80 digits: a direction u has the center u.(J^T y)/lambda, no best fit in between. With extremely
   weak directions (pole data, U(2)^5: best-fit components of 10^13) the centers of the strong ones, taken from the best
   fit, would be off by up to 0.37 half-widths (the strongest: [-0.00544169, 0.00036721]) *)
report["HessianMarginalize: the centers and widths of the directions = an 80-digit eigensystem, with 74 flat and one extremely weak direction (pole data, U(2)^5)",
  Module[{l = quiet[BuildLikelihood["u2", lepPole, "FlavorSymmetry" -> "U2^5"]], h, v, rr, jh, yh, es, ok},
    h = cap[HessianMarginalize[l]]; v = l["Variables"];
    rr = quadraticFormParts["test_hessian", l[[1]], v, False, {}, ""];
    {jh, yh} = SetPrecision[hmWhitened[rr["R"], Length[v], rr["Present"]], 80];
    es = Eigensystem[Transpose[jh] . jh];
    ok = Map[Function[d, Module[{u = dirVec[d, v], ov, n, w, s},
        ov = Abs[N[es[[2]]] . u]/(Norm /@ N[es[[2]]]); n = First[Ordering[ov, -1]]; w = es[[2, n]]/Norm[es[[2, n]]]; s = Sign[u . w];
        {Abs[Mean[d["Interval"]] - s w . (Transpose[jh] . yh)/es[[1, n]]] Sqrt[es[[1, n]]]/2,
         Abs[(d["Interval"][[2]] - d["Interval"][[1]])/4 Sqrt[es[[1, n]]] - 1]}]], h[[1]]["Directions"]];
    Length[ok] === 19 && Max[ok[[;; 12]]] < 10.^-8 && Max[Most[ok]] < 10.^-3 && nearL[h[[1]]["Directions"][[1]]["Interval"], {-0.004372787651866, 0.001436114516884}, 1.*^-9] &&
    said[h[[2]], "0 of 93 coefficients"] && said[h[[2]], "7 independent combinations"] && said[h[[2]], "1 of the 19 constrained directions is weaker than about a millionth"]]];
report["the NOTE on directions that are orders of magnitude only is printed when it is the only thing to say (a prior of 10^-16)",
  said[cap[HessianMarginalize[AddPriors[quiet[BuildLikelihood["p", lepPole]], {CHD -> 1.*^-16}], {CHD, CHWB}]][[2]],
    "1 of the 2 constrained directions is weaker than about a millionth"]];
report["HessianMarginalize: the center of each direction is the best fit along it",
  And @@ Map[near[Mean[#["Interval"]], dirVec[#, hv[[1 ;; 5]]] . hm["BestFit"][[1 ;; 5]], 1.*^-9] &, hm["Directions"]]];
report["HessianMarginalize: \"WeakDirections\" = the directions below \"WeakScale\", weakest first; \"Directions\" does not depend on it",
  hmW["WeakDirections"] === Reverse[Select[hmW["Directions"], #["EffScale"] < 10. &]] && hmW["Directions"] === hm["Directions"]];
report["HessianMarginalize: Automatic = the coordinates that are not SM-input shifts",
  HessianMarginalize[likP]["Variables"] === Select[likP["Variables"], !MatchQ[#, SMP[_]] &]];

(* ---------- 4. flat directions ---------- *)
fcc = quiet[BuildLikelihood["fcc", GetObservables["Future", "ZandWpole_ee", EWPOTheory -> "S1"]]];
fccLO = quiet[BuildLikelihood["fcc", GetObservables["Future", "ZandWpole_ee", EWPOTheory -> "S1"], "PertOrder" -> "LO"]];
c1 = cap[HessianMarginalize[fcc]]; c2 = cap[HessianMarginalize[fccLO]];
report["flat: FCC-ee pole data S1 NLO, 160 of 178, with a NOTE",
  {Length[c1[[1]]["Variables"]], Length[c1[[1]]["FlatDirections"]]} === {178, 160} && said[c1[[2]], "NOTE"]];
report["flat: LO, 7 of 23", {Length[c2[[1]]["Variables"]], Length[c2[[1]]["FlatDirections"]]} === {23, 7}];
report["flat: every flat combination is in the null space of the quadratic form",
  With[{F = Chi2QuadraticForm[fccLO]["Matrix"], v = c2[[1]]["Variables"]},
    And @@ Map[Function[d, With[{x = Lookup[Association[d["Combination"]], v, 0.]}, Abs[x . F . x] < 1.*^-9 Max[Abs[F]]]], c2[[1]]["FlatDirections"]]]];
report["flat: the constrained directions are given too (16 of 23, 18 of 178), orthogonal to the flat ones, with the individual bound along each = its interval",
  With[{r = c2[[1]], q0 = Chi2QuadraticForm[fccLO]}, With[{v = r["Variables"]},
    With[{U = dirVec[#, v] & /@ r["Directions"], N0 = dirVec[#, v] & /@ r["FlatDirections"]},
      Length[r["Directions"]] === 16 && Length[c1[[1]]["Directions"]] === 18 && Max[Abs[U . Transpose[N0]]] < 1.*^-10 &&
      And @@ Map[Function[d, With[{x = dirVec[d, v]}, near[(d["Interval"][[2]] - d["Interval"][[1]])/2, 2/Sqrt[x . q0["Matrix"] . x], 1.*^-6]]], r["Directions"]]]]]];
report["flat: the NOTE names \"FlatDirections\" and \"Directions\"", said[c1[[2]], "\"FlatDirections\""] && said[c1[[2]], "\"Directions\""]];
report["weak: the NOTE gives the number of coefficients and of independent combinations below \"WeakScale\"",
  With[{w = cap[HessianMarginalize[likP, hv, "WeakScale" -> 10.]]},
    With[{nc = Count[hv[[1 ;; 5]], c_ /; w[[1]]["Bounds"][c]["EffScale"] < 10.], nd = Length[w[[1]]["WeakDirections"]]},
      said[w[[2]], ToString[nc] <> " of 5 coefficients"] && said[w[[2]], ToString[nd] <> " independent combination"]]]];
oneFlat = First[c2[[1]]["FlatDirections"]]["Combination"];
pf = AddPriors[fccLO, {Total[(#[[2]] #[[1]]) & /@ oneFlat] -> 0.01}];
report["flat: a combination prior on a flat direction removes it (7 -> 6)", Length[quiet[HessianMarginalize[pf]]["FlatDirections"]] === 6];
hA = HessianMarginalize[likP, {CHD, CHWB, CHl3[1, 1]}];
hB = quiet[HessianMarginalize[likP, {CHD, CHWB, CHl3[1, 1], CHG}, "AllowAbsent" -> True]];
report["flat: a variable the chi2 does not depend on is flat, the others keep their intervals (pseudo-inverse)",
  Length[hB["FlatDirections"]] === 1 && hB["Bounds"][CHG]["Marginalized"] === {-Infinity, Infinity} &&
  And @@ (nearL[hB["Bounds"][#]["Marginalized"], hA["Bounds"][#]["Marginalized"], 1.*^-10] & /@ {CHD, CHWB, CHl3[1, 1]})];

(* ---------- 5. a reference ---------- *)
mt0 = 172560.; as0 = 0.1177; bB = 25446.917;
pri = {SMP["dMZ"] -> 0.1/91188., SMP["dalphas"] -> 1.*^-4/as0, SMP["dalphaMZ"] -> 3.*^-5,
       SMP["dmt"] - bB as0/mt0 SMP["dalphas"] -> 250./mt0};
obs = Join[GetObservables["Future", "ZandWpole_ee", EWPOTheory -> "S0"], GetObservables["Future", "AbovePole_ee", "tt_threshold", EWPOTheory -> "S0"]];
reachAt[m_, vars_] := Module[{l, h},
  l = AddPriors[quiet[BuildLikelihood["ref", obs, "HiScale" -> 1000. m, "Coefficients" -> {CHD}, "PertOrder" -> "LO",
     "RGLoopOrder" -> 1, "ParametricSM" -> "Linear", "BuildPullTable" -> False]], pri];
  h = HessianMarginalize[l, vars, "DeltaChi2" -> 2.71];
  1/Sqrt[-h["Bounds"][CHD]["Marginalized"][[1]]]];
fixPt[vars_, m0_] := Nest[reachAt[#, vars] &, m0, 3];
report["reference: the limit on M with the SM inputs marginalized = 25.5936 TeV (the independent profiling)",
  near[fixPt[{CHD, SMP["dMZ"], SMP["dmt"], SMP["dalphas"], SMP["dalphaMZ"]}, 25.6], 25.59355758561893, 1.*^-5]];
report["reference: with alpha_em fixed = 34.0704 TeV", near[fixPt[{CHD, SMP["dMZ"], SMP["dmt"], SMP["dalphas"]}, 34.], 34.070438969248374, 1.*^-5]];

(* ---------- 6. BoundTable and the ERRORs of HessianMarginalize ---------- *)
bt = BoundTable[hm];
report["BoundTable of a result: the coefficients, strongest marginalized first",
  Head[bt] === Column && Length[First[bt]] === 2 && Head[First[bt][[1]]] === Grid && Length[First[First[bt][[1]]]] === 6 &&
  First[First[bt][[1]]][[2, 2]] === CHWB];
report["BoundTable of a result: the directions in a second table, one limit each, three terms at most",
  With[{g = First[First[bt][[2]]], ds = hm["Directions"]},
    Length[g] === 6 && g[[1, 2]] === "Direction" && g[[2 ;;, 3]] === (sigString[#["EffScale"], 3] & /@ ds) &&
    g[[2 ;;, 2]] === (hmDirectionRow[#["Combination"]] & /@ ds) &&
    AllTrue[g[[2 ;;, 2]], Count[First[#], _String?(StringMatchQ[#, NumberString] &)] <= 3 && StringFreeQ[First[First[#]], "-"] &]]];
report["BoundTable of a result: beside each other in a notebook; \"Directions\" -> False, one coefficient, or a result without them: the first table alone",
  With[{nb = Block[{$Notebooks = True}, BoundTable[hm]], one = BoundTable[hm, "Directions" -> False]},
    Head[nb] === Grid && Dimensions[First[nb], 2] === {1, 2} && First[nb][[1, 1]] === one && Head[one] === Grid && Length[First[one]] === 6 &&
    BoundTable[KeyDrop[hm, "Directions"]] === one && Head[BoundTable[HessianMarginalize[likP, {CHD}]]] === Grid]];
report["BoundTable of a result: the last row of the directions counts the flat ones",
  With[{g = First[First[BoundTable[c2[[1]]]][[2]]]}, Length[g] === 18 && Last[g] === {"", "7 flat directions", "flat"}]];
report["BoundTable of a result, literally: signs, two decimals, three terms and the ellipsis (pole data, U(2)^5)",
  With[{g = First[First[BoundTable[quiet[HessianMarginalize[quiet[BuildLikelihood["u2", lepPole, "FlavorSymmetry" -> "U2^5"]]]]]][[2]]]},
    (StringReplace[StringJoin[ToString /@ First[#]], "\"" -> ""] & /@ g[[{2, 3, 4}, 2]]) ===
      {"0.75 CHWB + 0.51 CHl3[ii] + 0.30 CHD + \[Ellipsis]", "0.71 CHl1[ii] - 0.47 CHe[ii] + 0.32 CHl3[ii] + \[Ellipsis]",
       "0.57 CHq3[ii] - 0.37 CHl3[ii] + 0.36 CHWB + \[Ellipsis]"} && g[[{2, 3, 4}, 3]] === {"15.1", "10.0", "8.15"} && Last[g][[2]] === "74 flat directions"]];
(* flat directions of the SM-input shifts alone are not directions of the coefficients *)
wPar = quiet[BuildLikelihood["w", GetObservables["Current", "ZandWpole_ee", "W_pole"], "ParametricSM" -> "Linear"]];
report["BoundTable of a result: only the flat directions of the coefficients are counted (three joint ones, none of them; four, one)",
  With[{a = cap[HessianMarginalize[AddPriors[wPar, {CHD -> .1, CHWB -> .2}], Join[{CHWB, CHD}, SMInputShifts]]],
        b = quiet[HessianMarginalize[AddPriors[wPar, {CHD - CHWB -> .1}], Join[{CHWB, CHD}, SMInputShifts]]]},
    Length[a[[1]]["FlatDirections"]] === 3 && Length[First[First[BoundTable[a[[1]]]][[2]]]] === 3 && said[a[[2]], "of the coefficients alone, 0 of 2"] &&
    Length[b["FlatDirections"]] === 4 && Last[First[First[BoundTable[b]][[2]]]] === {"", "1 flat direction", "flat"}]];
report["weak: the NOTE gives a count that is 0 too", said[cap[HessianMarginalize[quiet[BuildLikelihood["p", lepPole]], {CHD, CHWB}, "WeakScale" -> 5.6]][[2]],
  "0 of 2 coefficients have a marginalized bound below 5.6 TeV. 1 independent combination"]];
report["BoundTable of a result: \"Directions\" that is not True or False is an ERROR", errQ[cap[BoundTable[hm, "Directions" -> 3]], "Directions"]];
report["BoundTable of a result: \"Quantity\" -> \"Coefficient\"",
  With[{g = First[BoundTable[hm, "Quantity" -> "Coefficient", "Digits" -> 4]]}, First[g[[1]]][[1, 3]] === Subscript["|c|", "indiv"] &&
    First[g[[2]]][[2, 3]] === sigString[Max[Abs[hm["Directions"][[1]]["Interval"]]], 4]]];
report["BoundTable of a result: an unknown option is an ERROR", errQ[cap[BoundTable[hm, "Sides" -> "Both"]], "Sides"]];
lq = quiet[BuildLikelihood["q", GetObservables["Current", "ZandWpole_ee"], "EFTtruncation" -> "Quadratic"]];
report["ERROR: HessianMarginalize on a chi2 that is not quadratic, with the hint", errQ[cap[HessianMarginalize[lq, {CHD, CeW[1, 1]}]], "EFTtruncation"]];
report["ERROR: HessianMarginalize on a likelihood built with \"Model\"", errQ[cap[HessianMarginalize[mlik, {yy}]], "Model"]];
report["ERROR: HessianMarginalize, an unknown variable", errQ[cap[HessianMarginalize[likP, {CHDD}]], "CHDD"]];
report["ERROR: HessianMarginalize, \"DeltaChi2\" -> -1", errQ[cap[HessianMarginalize[likP, hv, "DeltaChi2" -> -1]], "DeltaChi2"]];
report["ERROR: HessianMarginalize, an unknown option", errQ[cap[HessianMarginalize[likP, hv, "Profile" -> True]], "Profile"]];
report["HessianMarginalize: a symbolic high scale with \"Fixed\" -> {scale -> number}",
  okQ[cap[HessianMarginalize[slik, {CHD, CHWB, SMP["dmt"]}, "Fixed" -> {LL -> 3000.}]]] &&
  errQ[cap[HessianMarginalize[slik, {CHD, CHWB}]], "symbolic high scale"]];

(* ---------- 7. a combination prior on a model likelihood ---------- *)
mt0 = 172560.; as0 = 0.1177; bB = 25446.917;
pr4 = {SMP["dMZ"] -> 0.1/91188., SMP["dmt"] - bB as0/mt0 SMP["dalphas"] -> 250./mt0, SMP["dalphas"] -> 1.*^-4/as0, SMP["dalphaMZ"] -> 3.*^-5};
ps4 = {SMP["dMZ"], SMP["dmt"], SMP["dalphas"], SMP["dalphaMZ"]};
fxH = {SMP["dMH"] -> 0};
lepObs = GetObservables["Current", "ZandWpole_ee"];
likC = AddPriors[quiet[BuildLikelihood["c", lepObs, "ParametricSM" -> "Linear"]], pr4];
likM = AddPriors[quiet[BuildLikelihood["m", lepObs, "ParametricSM" -> "Linear", "Model" -> {CHD -> aa^2/3, CHWB -> aa bb}]], pr4];
vM = Join[{aa, bb}, ps4]; vC = Join[{CHD, CHWB}, ps4];
xm = {0.07, -0.11, 0.0012, -0.0009, 0.00002, 0.00004}; xc = Join[{0.07^2/3, -0.07 0.11}, Drop[xm, 2]];
f1 = Chi2Function[likM, vM, xm];
report["model, combination prior: the value = the likelihood in coefficients", near[f1, Chi2Function[likC, vC, xc], 1.*^-13]];
fdm = (Chi2Function[likM, vM, xm + 1.*^-7 Max[1.*^-4, Abs[xm[[#]]]] UnitVector[6, #]] -
       Chi2Function[likM, vM, xm - 1.*^-7 Max[1.*^-4, Abs[xm[[#]]]] UnitVector[6, #]])/(2.*^-7 Max[1.*^-4, Abs[xm[[#]]]]) & /@ Range[6];
report["model, combination prior: the gradient = finite differences", Max[Abs[Chi2Gradient[likM, vM, xm] - fdm]] <= 1.*^-6 Max[Abs[fdm]]];
fdh = (Chi2Gradient[likM, vM, xm + 1.*^-6 Max[1.*^-4, Abs[xm[[#]]]] UnitVector[6, #]] -
       Chi2Gradient[likM, vM, xm - 1.*^-6 Max[1.*^-4, Abs[xm[[#]]]] UnitVector[6, #]])/(2.*^-6 Max[1.*^-4, Abs[xm[[#]]]]) & /@ Range[6];
report["model, combination prior: the Hessian = finite differences of the gradient",
  Max[Abs[Chi2Hessian[likM, vM, xm] - fdh]] <= 1.*^-8 Max[Abs[fdh]]];
report["model, combination prior: Chi2Slice", near[Chi2Slice[likM, Thread[vM -> xm]], f1, 1.*^-13]];
qfm = Chi2QuadraticForm[likM, ps4, "Fixed" -> {aa -> 0.07, bb -> -0.11}];
report["model, combination prior: Chi2QuadraticForm",
  near[qfm["Constant"] + qfm["Linear"] . Drop[xm, 2] + Drop[xm, 2] . qfm["Matrix"] . Drop[xm, 2], f1, 1.*^-12]];
report["model, combination prior: the replay", near[Chi2Function[quiet[BuildPullTable[likM]], vM, xm], f1, 1.*^-13]];
likDM = quiet[BuildLikelihood["m2", GetObservables["Future", "ZandWpole_ee", All, "Z3-FCCee1"], "ParametricSM" -> "Linear", "Model" -> {CHD -> aa^2/3, CHWB -> aa bb}]];
report["model, combination prior: a merge counts it once",
  near[Chi2Function[quiet[MergeLikelihoods[{likM, likDM}]], vM, xm], f1 + Chi2Function[likDM, vM, xm, "AllowAbsent" -> True], 1.*^-13]];
fl = FileNameJoin[{$TemporaryDirectory, "maeli_test_hessian_model.wxf"}];
quiet[ExportLikelihood[likM, fl]];
report["model, combination prior: a file", near[Chi2Function[quiet[ImportLikelihood[fl]], vM, xm], f1, 1.*^-13]];
Quiet[DeleteFile[fl]];

(* ---------- 8. "Profile" in Chi2Function and Chi2Gradient ---------- *)
newton[l_, vars_, x_, ps_, fx_] := Module[{p = ConstantArray[0., Length[ps]], u = Join[vars, ps], g, h, k = Length[vars]},
  Do[g = Chi2Gradient[l, u, Join[x, p], "Fixed" -> fx][[k + 1 ;;]];
     h = Chi2Hessian[l, u, Join[x, p], "Fixed" -> fx][[k + 1 ;;, k + 1 ;;]];
     p = p - LinearSolve[h, g], {3}];
  {Chi2Function[l, u, Join[x, p], "Fixed" -> fx], p}];
fdg[f_, x_] := (f[x + 1.*^-6 Max[1.*^-3, Abs[x[[#]]]] UnitVector[Length[x], #]] -
                f[x - 1.*^-6 Max[1.*^-3, Abs[x[[#]]]] UnitVector[Length[x], #]])/(2.*^-6 Max[1.*^-3, Abs[x[[#]]]]) & /@ Range[Length[x]];
thrObs = GetObservables["Future", "AbovePole_ee", "tt_threshold", EWPOTheory -> "S0"];
likS = AddPriors[quiet[BuildLikelihood["ref", Join[GetObservables["Future", "ZandWpole_ee", EWPOTheory -> "S0"], thrObs],
   "Model" -> {CHD -> -kp^2/MM^2}, "HiScale" -> 1000 MM, "PertOrder" -> "LO", "RGLoopOrder" -> 1, "ParametricSM" -> "Linear",
   "BuildPullTable" -> False]], pr4];
routes = {{"coefficients", likC, {CHD, CHWB}, {0.03, -0.02}}, {"model", likM, {aa, bb}, {0.3, -0.07}},
          {"model with the scale tied to its mass", likS, {kp, MM}, {1., 20.}}};
Do[Module[{nm = rt[[1]], l = rt[[2]], vars = rt[[3]], x = rt[[4]], f, nw, dt},
   f = Chi2Function[l, vars, "Profile" -> "SMInputs", "Fixed" -> fxH];
   nw = newton[l, vars, x, ps4, fxH];
   dt = Chi2Function[l, vars, x, "Profile" -> "SMInputs", "Fixed" -> fxH, "Details" -> True];
   report["Profile, " <> nm <> ": the value = Newton", near[f[x], nw[[1]], 1.*^-12], f[x], nw[[1]]];
   report["Profile, " <> nm <> ": \"Details\", the profiled variables = Newton",
     Keys[dt] === {"Chi2", "Profiled"} && near[dt["Chi2"], nw[[1]], 1.*^-12] && Keys[dt["Profiled"]] === ps4 &&
     Max[Abs[Values[dt["Profiled"]] - nw[[2]]]] <= 1.*^-9 Max[Abs[nw[[2]]]]];
   report["Profile, " <> nm <> ": the gradient = finite differences",
     With[{g = Chi2Gradient[l, vars, x, "Profile" -> "SMInputs", "Fixed" -> fxH], fd = fdg[f, x]}, Max[Abs[g - fd]] <= 1.*^-6 Max[Abs[fd]]]]],
  {rt, routes}];
reachM[f_] := Module[{a = Log[5.], b = Log[60.], m}, Do[m = (a + b)/2; If[f[1., Exp[m]] >= 2.71, a = m, b = m], {50}]; Exp[(a + b)/2]];
report["Profile: the reference through the model likelihood, 25.5936 TeV",
  near[reachM[Chi2Function[likS, {kp, MM}, "Profile" -> "SMInputs", "Fixed" -> fxH]], 25.59355758561893, 1.*^-7]];
report["Profile: the reference with alpha_em fixed, 34.0704 TeV",
  near[reachM[Chi2Function[likS, {kp, MM}, "Profile" -> Most[ps4], "Fixed" -> Join[fxH, {SMP["dalphaMZ"] -> 0}]]], 34.070438969248374, 1.*^-7]];
report["Profile: shown with the number of profiled variables",
  ToString[Chi2Function[likC, {CHD}, "Profile" -> "SMInputs", "Fixed" -> fxH]] === "MaeliFunction[Chi2Function, <1 variable, 4 profiled>]"];
report["Profile: \"Details\" without profiled variables",
  With[{d = Chi2Function[likC, {CHD}, {0.01}, "Details" -> True]}, Keys[d] === {"Chi2", "Profiled"} && d["Profiled"] === {} &&
    near[d["Chi2"], Chi2Function[likC, {CHD}, {0.01}], 1.*^-14]]];
(* against the arrays directly (an explicit None and no option share their code) *)
report["Profile: None is the function without profiling",
  near[Chi2Function[likC, {CHD}, "Profile" -> None][0.01], arraysChi2[likC["Arrays"], {CHD -> 0.01}], 1.*^-12]];

(* ---------- 9. "Profile" in a plane ---------- *)
fC = Chi2Function[likC, {CHD, CHWB}, "Profile" -> "SMInputs", "Fixed" -> fxH];
p1 = quiet[DeltaChi2[likC, {CHD, -0.05, 0.05}, {CHWB, -0.05, 0.05}, "Profile" -> "SMInputs", "Fixed" -> fxH]];
report["plane of coefficients, profiled: a polynomial, its minimum = FindMinimum of Chi2Function with \"Profile\"",
  p1["Method"] === "linear solve" && near[p1["Chi2Min"], First[FindMinimum[fC[a1, b1], {{a1, 0.}, {b1, 0.}}]], 1.*^-9]];
report["plane of coefficients, profiled: \"Function\" and \"DeltaChi2\" = Chi2Function with \"Profile\"",
  near[p1["Function"][0.01, -0.02] + p1["Chi2Min"], fC[0.01, -0.02], 1.*^-12] &&
  near[p1["DeltaChi2"] /. {CHD -> 0.01, CHWB -> -0.02}, p1["Function"][0.01, -0.02], 1.*^-9]];
p0 = quiet[DeltaChi2[likC, {CHD, -0.05, 0.05}, {CHWB, -0.05, 0.05}, "Fixed" -> fxH]];
report["plane: the key \"Profile\" only with the option", p1["Profile"] === ps4 && !KeyExistsQ[p0, "Profile"] &&
  Keys[p0] === Keys[KeyDrop[p1, "Profile"]]];
p2 = quiet[DeltaChi2[likC, {aa, 0.01, 0.4}, {bb, -0.3, 0.3}, "Model" -> {CHD -> aa^2/3, CHWB -> aa bb}, "Profile" -> "SMInputs", "Fixed" -> fxH]];
fM = Chi2Function[likM, {aa, bb}, "Profile" -> "SMInputs", "Fixed" -> fxH];
report["plane with the option \"Model\", profiled: the function and the SM point = the model likelihood",
  near[p2["Function"][0.2, 0.1] + p2["Chi2Min"], fM[0.2, 0.1], 1.*^-12] && near[p2["Chi2SM"], fM[0., 0.], 1.*^-12]];
p3 = quiet[DeltaChi2[likM, {aa, 0.01, 0.4}, {bb, -0.3, 0.3}, "Profile" -> "SMInputs", "Fixed" -> fxH]];
report["plane of a model likelihood, profiled: the minimum = the one of the option \"Model\", exact in a parameter",
  near[p3["Chi2Min"], p2["Chi2Min"], 1.*^-10] && StringContainsQ[p3["Method"], "exact"] && near[p3["Chi2SM"], fM[0., 0.], 1.*^-12] &&
  near[p3["Function"][0.2, 0.1] + p3["Chi2Min"], fM[0.2, 0.1], 1.*^-12]];
p3n = Block[{$dcRoute = "Numerical"}, quiet[DeltaChi2[likM, {aa, 0.01, 0.4}, {bb, -0.3, 0.3}, "Profile" -> "SMInputs", "Fixed" -> fxH]]];
report["plane of a model likelihood, profiled: the numerical route (with the profiled gradient) agrees",
  p3n["Status"] === "numerical" && near[p3n["Chi2Min"], p3["Chi2Min"], 1.*^-6]];
p4 = quiet[DeltaChi2[likS, {kp, 0.1, 3.}, {MM, 2., 60.}, "Profile" -> "SMInputs", "Fixed" -> fxH]];
report["plane of the reference model (Asimov data), profiled: the SM point, the level 2.71 at 25.5936 TeV",
  p4["Chi2Min"] == 0 && near[p4["Function"][1., 25.59355758561893], 2.71, 1.*^-7]];
pl = quiet[DeltaChi2Plot[{likS, likS}, {kp, 0.1, 3.}, {MM, 2., 60.}, "Profile" -> {None, "SMInputs"}, "Fixed" -> fxH,
  "DeltaChi2" -> 2.71, ScalingFunctions -> {"Log", "Log"}]];
report["DeltaChi2Plot: one entry per likelihood (inputs fixed and profiled in one figure)", Head[pl] === Graphics];
likD = AddPriors[quiet[BuildLikelihood["d", GetObservables["Future", "ZandWpole_ee", All, "Z3-FCCee1"], "ParametricSM" -> "Linear"]], pr4];
pc = quiet[DeltaChi2[{likC, likD}, {CHD, -0.05, 0.05}, {CHWB, -0.05, 0.05}, "Profile" -> "SMInputs", "Fixed" -> fxH, "Combine" -> True]];
(* the merged likelihood profiled: the plane's minimum is its value at the reported position, and no higher than a direct
   search (FindMinimum stops short in the flat valley of these data, about 2e-9 relative above it) *)
With[{fM = Chi2Function[quiet[MergeLikelihoods[{likC, likD}]], {CHD, CHWB}, "Profile" -> "SMInputs", "Fixed" -> fxH]},
  report["\"Combine\" with \"Profile\": one minimum over the profiled variables = the merged likelihood profiled",
    near[Last[pc]["Chi2Min"], fM @@ Last[pc]["Minimum"], 1.*^-12] &&
    near[Last[pc]["Chi2Min"], First[FindMinimum[fM[a1, b1], {{a1, 0.}, {b1, 0.}}]], 1.*^-8] &&
    Last[pc]["Chi2Min"] <= First[FindMinimum[fM[a1, b1], {{a1, 0.}, {b1, 0.}}]] + 1.*^-12]];
pp = quiet[DeltaChi2[{likC, likD}, {CHD, -0.05, 0.05}, {CHWB, -0.05, 0.05}, "Profile" -> {None, "SMInputs"}, "Fixed" -> fxH]];
report["one entry per likelihood: the first as without \"Profile\", the second profiled",
  pp[[1]]["Profile"] === {} && near[pp[[1]]["Chi2Min"], p0["Chi2Min"], 1.*^-12] && pp[[2]]["Profile"] === ps4];

(* ---------- 10. the ERRORs of "Profile" ---------- *)
report["ERROR: Profile, an axis profiled", errQ[cap[Chi2Function[likC, {CHD, SMP["dmt"]}, "Profile" -> {SMP["dmt"]}]], "both a variable"]];
report["ERROR: Profile, profiled and in \"Fixed\"", errQ[cap[Chi2Function[likC, {CHD}, "Profile" -> {SMP["dmt"]}, "Fixed" -> {SMP["dmt"] -> 0.}]], "both profiled"]];
report["ERROR: Profile, a parameter of a model", errQ[cap[Chi2Function[likM, {bb}, "Profile" -> {aa}]], "parameter of the model"]];
report["ERROR: Profile, a quadratic term", errQ[cap[Chi2Function[lq, {CHD}, "Profile" -> {CHWB}]], "quadratic term"]];
report["ERROR: Profile, \"SMInputs\" without SM input shifts", errQ[cap[Chi2Function[lq, {CHD}, "Profile" -> "SMInputs"]], "ParametricSM"]];
report["ERROR: Profile, a variable the likelihood does not have", errQ[cap[Chi2Function[likC, {CHD}, "Profile" -> {foo}]], "foo"]];
report["Profile: \"AllowAbsent\" -> True drops it", okQ[cap[Chi2Function[likC, {CHD}, "Profile" -> {foo}, "AllowAbsent" -> True]]]];
report["ERROR: Profile, a variable twice", errQ[cap[Chi2Function[likC, {CHD}, "Profile" -> {SMP["dmt"], SMP["dmt"]}]], "twice"]];
report["ERROR: Profile, a wrong spec", errQ[cap[Chi2Function[likC, {CHD}, "Profile" -> 3]], "\"Profile\" must be"]];
report["ERROR: \"Details\" not True or False", errQ[cap[Chi2Function[likC, {CHD}, "Details" -> 1]], "Details"]];
report["ERROR: Chi2Hessian has no \"Profile\"", errQ[cap[Chi2Hessian[likC, {CHD}, "Profile" -> "SMInputs"]], "unknown option"]];
report["ERROR: \"Combine\" with one \"Profile\" per likelihood",
  errQ[cap[DeltaChi2[{likC, likD}, {CHD, -0.05, 0.05}, {CHWB, -0.05, 0.05}, "Profile" -> {None, "SMInputs"}, "Combine" -> True]], "one \"Profile\""]];
report["ERROR: a plane, an axis profiled", errQ[cap[DeltaChi2[likC, {CHD, -0.05, 0.05}, {CHWB, -0.05, 0.05}, "Profile" -> {CHD}]], "both a variable"]];
report["ERROR: a plane, a profiled variable no likelihood has",
  errQ[cap[DeltaChi2[{likC, likD}, {CHD, -0.05, 0.05}, {CHWB, -0.05, 0.05}, "Profile" -> {foo}]], "no likelihood"]];
lLO = quiet[BuildLikelihood["lo", GetObservables["Future", "ZandWpole_ee"], "PertOrder" -> "LO"]];
report["ERROR: Profile, a flat direction of the profiled variables",
  errQ[cap[Chi2Function[lLO, {CHD, CHWB}, "Profile" -> Complement[lLO["Variables"], {CHD, CHWB}]]], "flat direction"]];

(* ---------- 11. further cases ---------- *)
mt = SMP["dmt"]; as = SMP["dalphas"];
(* profiling a running model must not write its priors into the cache of the scale, or later plain calls would change *)
Do[Module[{l, b, plain, after, sm},
  l = quiet[BuildLikelihood["run", lepObs, "ParametricSM" -> "Linear", "Model" -> {CHD -> -kap^2/mass^2},
                            "HiScale" -> 1000 mass, "RGLoopOrder" -> 1]];
  b = AddPriors[l, {mt - .01736 as -> {.004, .0002}, as -> .0008}];
  sm[o_, ps_] := quiet[DeltaChi2[o, {kap, 0., 1.}, {mass, 1., 10.}, "Minimum" -> "SM", "Profile" -> ps]]["Chi2SM"];
  plain = Chi2Function[l, {kap}, {0.}, "Fixed" -> {mass -> 1.}];
  If[first, sm[b, {mt, as}]; sm[l, None], sm[l, None]; sm[b, {mt, as}]];
  after = {Chi2Function[l, {kap}, {0.}, "Fixed" -> {mass -> 1.}], sm[b, {mt, as}],
           Chi2Function[b, {kap, mass}, {0., 1.}, "Profile" -> {mt, as}]};
  report["a profiled plane of a running model leaves the likelihood as it was (" <> If[first, "profiled first", "plain first"] <> ")",
    near[after[[1]], plain, 1.*^-14] && near[after[[2]], after[[3]], 1.*^-9]]], {first, {True, False}}];
(* an ill-conditioned profile (eight CHd, CHq1, CHu on the Current above-pole data) against 60 digits *)
ee = quiet[BuildLikelihood["ee", GetObservables["Current", "AbovePole_ee"]]];
vEE = Cases[ee["Variables"], _CHd | _CHq1 | _CHu];
minEE = Module[{ar = ee["Arrays"], idx, hp, ab, tt, cv, r0},
  idx = First[FirstPosition[ar["Variables"], #]] & /@ vEE; hp[m_] := SetPrecision[Normal[m], 60];
  ab = hp[Transpose[Append[Transpose[Normal[ar["A"]][[All, idx]]], ar["R0"]]]];
  tt = Total[Map[Function[bl, With[{u = ab[[Join @@ (Range @@@ Values[bl["Observables"]])]], w = hp[bl["W"]]},
    Transpose[u] . ((w + Transpose[w])/2) . u]], ar["Blocks"]]];
  cv = Inverse[tt[[;; -2, ;; -2]]]; r0 = Append[cv . tt[[;; -2, -1]], -1]; N[r0 . tt . r0]];
report["Profile, an ill-conditioned set: the accessor = the 60-digit minimum",
  near[Chi2Function[ee, {CHD}, {0.}, "Profile" -> vEE], minEE, 1.*^-8], minEE];
report["Profile, an ill-conditioned set: the plane at the SM = the 60-digit minimum",
  near[quiet[DeltaChi2[ee, {CHD, CHWB}, "Profile" -> vEE, "Minimum" -> "SM"]]["Chi2SM"], minEE, 1.*^-10]];
hEE = quiet[HessianMarginalize[ee, vEE]];
report["HessianMarginalize, the minimum from the residual = the 60-digit minimum and chi2 at the best fit",
  near[hEE["Chi2Min"], minEE, 1.*^-8] && near[Chi2Function[ee, vEE, hEE["BestFit"]], minEE, 1.*^-8]];
topL = quiet[BuildLikelihood["top", GetObservables["Current", "Top_LHC"]]];
report["HessianMarginalize on Current Top_LHC: 0 <= the minimum <= chi2 at 0",
  With[{m = quiet[HessianMarginalize[topL]]["Chi2Min"]}, 0 <= m <= Chi2Function[topL, {}][]]];
(* the SM-side reference of a profiled quartic plane = the plane profiled by hand *)
qL = quiet[BuildLikelihood["q", lepObs, "EFTtruncation" -> "Quadratic", "ParametricSM" -> "Linear"]];
profQ = With[{e = Chi2Slice[qL, {CHD, CHWB, mt}]}, Expand[e /. First[Solve[D[e, mt] == 0, mt]]]];
minQ = FindMinimum[profQ, {{CHD, 0.}, {CHWB, 0.}}];
dQ = quiet[DeltaChi2[qL, {CHD, CHWB}, "Profile" -> {mt}]];
report["a quartic plane, profiled, \"Region\" -> \"SM\": its minimum = the plane profiled by hand",
  near[dQ["Chi2Min"], First[minQ], 1.*^-9] && Abs[dQ["Function"] @@ dQ["Minimum"]] < 1.*^-8 &&
  near[dQ["Function"][0.01, -0.002] + dQ["Chi2Min"], profQ /. {CHD -> 0.01, CHWB -> -0.002}, 1.*^-9]];
(* a component of 3.4e-7 along a flat direction; CH does not move chi2 from -100 to 100 *)
higgsL = quiet[BuildLikelihood["h", GetObservables["Current", "Higgs_LHC"]]];
hH = quiet[HessianMarginalize[higgsL, {CH, CHbox, CHe[1, 1], CHe[2, 2], CHe[3, 3]}]];
report["a variable with a small component along a flat direction gets an infinite interval",
  hH["Bounds"][CH]["Marginalized"] === {-Infinity, Infinity} && hH["Bounds"][CHbox]["Marginalized"] === {-Infinity, Infinity} &&
  hH["Covariance"][[1, 1]] === Infinity];
(* a merge of model likelihoods with the same combination prior in both *)
shared = {mt - .01736 as -> {.0004, .001449}};
mkM[sel_] := AddPriors[quiet[BuildLikelihood[sel, GetObservables["Current", "ZandWpole_ee", sel],
  "Model" -> {CHD -> kap, CHWB -> be}]], shared];
mgM = quiet[MergeLikelihoods[{mkM["Z_pole"], mkM["W_pole"]}]];
report["a merge of model likelihoods: the variables of a combination prior, not the combination",
  Sort[mgM["Variables"]] === Sort[{be, kap, as, mt}]];
report["... its two prior rows after the replay",
  With[{rows = Select[EvalPullTable[quiet[BuildPullTable[mgM]], {mt -> .002, as -> .003}], #["Experiment"] === "prior" &]},
    nearL[Lookup[rows, "Chi2"], ConstantArray[((.002 - .01736*.003 - .0004)/.001449)^2, 2], 1.*^-12]]];
(* the SM point of a model whose profiled variables only priors hold *)
lpM = AddPriors[quiet[BuildLikelihood["mdl", GetObservables["Current", "Higgs_LHC"], "Model" -> {CHD -> kap, CHWB -> be},
                                     "ParametricSM" -> "Linear"]], Join[shared, {as -> .0008}]];
report["the SM point of a model, profiled variables held only by priors",
  near[quiet[DeltaChi2[lpM, {kap, -.01, .01}, {be, -.01, .01}, "Minimum" -> "SM", "Profile" -> {mt, as}]]["Chi2SM"],
       Chi2Function[lpM, {kap, be}, {0., 0.}, "Profile" -> {mt, as}], 1.*^-12]];
(* the default fit of the four Current classes *)
allL = quiet[BuildLikelihood["all", GetObservables["Current", {"ZandWpole_ee", "Higgs_LHC", "Top_LHC", "AbovePole_ee"}]]];
(* 89 flat directions in a copy with development-only data, 96 in this release (no ttV data): pinned in the former only *)
report["HessianMarginalize on the four Current classes: no implicit truncation, the flat directions = the singular values below the tolerance",
  With[{hA = quiet[HessianMarginalize[allL]]},
    AssociationQ[hA] && Length[hA["FlatDirections"]] > 0 &&
    Length[hA["FlatDirections"]] === Count[hA["Spectrum"], x_ /; x < 1.*^-13] &&
    (!DirectoryQ[FileNameJoin[{root, "code", "Datasets", "Current", "Diboson_LHC"}]] || Length[hA["FlatDirections"]] === 89)]];
(* a plane with 14 profiled variables in 128 MB *)
poleL = AddPriors[quiet[BuildLikelihood["pole", lepObs, "ParametricSM" -> "Linear"]], SMInputPriorsPDG2025];
ps14 = Join[Cases[poleL["Variables"], _SMP], Cases[poleL["Variables"], _CHl1 | _CHl3 | _CHe]];
report["a plane with 14 profiled variables in 128 MB",
  Length[ps14] === 14 && near[MemoryConstrained[quiet[DeltaChi2[poleL, {CHD, CHWB}, "Profile" -> ps14]]["Chi2SM"], 128000000, 0.],
    Chi2Function[poleL, {CHD, CHWB}, {0., 0.}, "Profile" -> ps14], 1.*^-9]];
(* a value needs no derivative of a rule *)
adM = quiet[BuildLikelihood["abs", lepObs, "ParametricSM" -> "Linear", "Model" -> {CHD -> Abs[ka], CHWB -> be}]];
report["Profile and \"Details\" on a rule without a derivative (Abs)",
  near[Chi2Function[adM, {ka, be}, {.02, .01}, "Profile" -> {mt}],
       First[FindMinimum[Chi2Function[adM, {ka, be, mt}][.02, .01, y], {y, 0.}]], 1.*^-9] &&
  near[Chi2Function[adM, {ka, be}, {.02, .01}, "Details" -> True]["Chi2"], Chi2Function[adM, {ka, be}, {.02, .01}], 1.*^-14]];
(* the flat combination in the variables' own units *)
mwL = quiet[BuildLikelihood["w", GetObservables["Current", "ZandWpole_ee", "W_pole", All, "MW"], "PertOrder" -> "LO"]];
report["the flat combination in the ERROR, in the variables' units",
  errQ[cap[Chi2Function[mwL, {}, "Profile" -> {CHD, CHWB}][]], "{CHD -> -1., CHWB -> 0.456}"] &&
  near[Coefficient[Chi2Slice[mwL, {CHD -> -t, CHWB -> 0.45616 t}], t, 2], 0., 1.*^-3]];
(* a fixed variable that only a prior holds, in the SM point of a model *)
Do[Module[{l, lik, fx},
  l = quiet[BuildLikelihood["mdl", lepObs, "ParametricSM" -> "Linear", "Model" -> {CHD -> kap^2/mass^2}, "HiScale" -> hi,
                            "RGLoopOrder" -> 1]];
  lik = quiet[AddPriors[l, {mt - aux -> {.004, .0002}}, "AllowAbsent" -> True]]; fx = {aux -> .01};
  report["the SM point with a fixed variable that only a prior holds (HiScale " <> ToString[hi, InputForm] <> ")",
    near[quiet[DeltaChi2[lik, {kap, 0., 1.}, {mass, 1., 10.}, "Minimum" -> "SM", "Profile" -> {mt}, "Fixed" -> fx]]["Chi2SM"],
         Chi2Function[lik, {kap, mass}, {0., 2.}, "Profile" -> {mt}, "Fixed" -> fx], 1.*^-12]]], {hi, {None, 1000 mass}}];
(* a combination whose second likelihood has none of the plane's coordinates keeps its chi2 *)
lepA = quiet[BuildLikelihood["LEP", GetObservables["Current", "ZandWpole_ee"]]];
topA = quiet[BuildLikelihood["Top", GetObservables["Current", "Top_LHC"]]];
dA = Last[quiet[DeltaChi2[{lepA, topA}, {CHe[1, 1], CHl1[1, 1]}, "Combine" -> True, "Profile" -> {CHe[2, 2]}]]];
report["a combined profiled plane: a likelihood without the plane's coordinates keeps its constant chi2",
  near[dA["Chi2SM"], Chi2Function[lepA, {CHe[1, 1], CHl1[1, 1]}, {0., 0.}, "Profile" -> {CHe[2, 2]}] + Chi2Function[topA, {}][], 1.*^-10] &&
  near[dA["Function"][.001, .002] + dA["Chi2Min"],
       Chi2Function[lepA, {CHe[1, 1], CHl1[1, 1]}, {.001, .002}, "Profile" -> {CHe[2, 2]}] + Chi2Function[topA, {}][], 1.*^-10]];

(* ---- a profiled plane with a coefficient fixed at a nonzero value: a quadratic term of a
   fixed and a profiled coefficient (here CuW[3,3] x CHq3[3,3] in the W helicities) is linear in the profiled one and
   must be in the plane as it is in Chi2Function ---- *)
a1bs = Join[GetObservables["Current", "ZandWpole_ee", All, "WUC-LEP"], GetObservables["Current", "Top_LHC", All, "LHC_Whel_8_13TeV"],
  GetObservables["Current", "ZandWpole_ee", All, "ZUC-LEP"]];
a1l = AddPriors[quiet[BuildLikelihood["W", a1bs, "EFTtruncation" -> "Quadratic"]], {CHq3[3, 3] -> 1.}];
a1v = {CHD, CHWB}; a1pts = {{0., .025}, {.01, -.003}, {-.02, .01}, {0., 0.}};
Do[With[{opts = {"Fixed" -> {CuW[3, 3] -> cw}, "Profile" -> {CHq3[3, 3]}}},
  With[{d = quiet[DeltaChi2[a1l, a1v, Sequence @@ opts]], fd = Chi2Function[a1l, a1v, Sequence @@ opts]},
    report["profiled plane, CuW[3,3] fixed at " <> ToString[cw] <> ": the plane = Chi2Function with the same options at four points",
      AllTrue[a1pts, near[d["Function"] @@ # + d["Chi2Min"], fd @@ #, 1.*^-10] &]];
    report["profiled plane, CuW[3,3] fixed at " <> ToString[cw] <> ": its minimum = a direct minimization",
      near[d["Chi2Min"], First[FindMinimum[fd[x, y], {{x, .01}, {y, -.003}}]], 1.*^-8]]]], {cw, {0., 0.3}}];
(* the numbers of an independent calculation: direct minimum 11.95714796 at (+0.01248727, -0.00358178); 16.99010826 at (0, 0.025) *)
With[{d = quiet[DeltaChi2[a1l, a1v, "Fixed" -> {CuW[3, 3] -> .3}, "Profile" -> {CHq3[3, 3]}]]},
  report["profiled plane, CuW[3,3] = 0.3: the minimum and the value at (0, 0.025) of an independent calculation",
    near[d["Chi2Min"], 11.95714796, 1.*^-9] && Max[Abs[d["Minimum"] - {0.01248727, -0.00358178}]] < 1.*^-7 &&
    near[d["Function"][0., .025] + d["Chi2Min"], 16.99010826, 1.*^-9]]];
(* the drawn region: its edge at Delta chi2 = 5.99 of the direct function *)
With[{g = quiet[DeltaChi2Plot[a1l, {CHD, -.06, .08}, {CHWB, -.03, .04}, "Fixed" -> {CuW[3, 3] -> .3}, "Profile" -> {CHq3[3, 3]},
      "Filling" -> False]], fd = Chi2Function[a1l, a1v, "Fixed" -> {CuW[3, 3] -> .3}, "Profile" -> {CHq3[3, 3]}]},
  (* the points of the outline more than 1% of the panel away from the frame (where the region is cut, the outline is
     not a contour) *)
  With[{pts = Select[Join @@ Join @@ Cases[First[g], Line[p_ /; ListQ[p] && p =!= {} && AllTrue[p, MatrixQ[#, NumericQ] &]] :> p, Infinity],
      Min[Abs[#[[1]] - {-.06, .08}]] > .0014 && Min[Abs[#[[2]] - {-.03, .04}]] > .0007 &]},
    report["profiled plane, CuW[3,3] = 0.3: the drawn edge lies at Delta chi2 = 5.99 of the direct function (within 0.05)",
      Length[pts] > 20 && Max[Abs[(fd @@ # - 11.95714796) - 5.99] & /@ pts] < .05, {Length[pts], MinMax[(fd @@ # - 11.95714796) & /@ pts]}]]];
(* without a prior, FCC-ee S1 pole data and the HL-LHC helicities; and the same as a combination of two likelihoods *)
a1f = quiet[BuildLikelihood["Wf", Join[GetObservables["Future", "ZandWpole_ee", All, {"Z3-FCCee1", "WUC-FCCee1"}],
  GetObservables["Future", "Top_LHC", All, All, "LHC_Whel_8_13TeV_proj"]], "EFTtruncation" -> "Quadratic"]];
With[{opts = {"Fixed" -> {CuW[3, 3] -> .3}, "Profile" -> {CHq3[3, 3]}}},
  With[{d = quiet[DeltaChi2[a1f, a1v, Sequence @@ opts]], fd = Chi2Function[a1f, a1v, Sequence @@ opts]},
    report["profiled plane without a prior (FCC-ee S1 + HL-LHC helicities, CuW[3,3] = 0.3) = Chi2Function",
      AllTrue[{{0., .002}, {.001, -.001}, {-.002, .0005}}, near[d["Function"] @@ # + d["Chi2Min"], fd @@ #, 1.*^-10] &]]]];
a1z = quiet[BuildLikelihood["Z", GetObservables["Current", "ZandWpole_ee", All, "ZUC-LEP"], "EFTtruncation" -> "Quadratic"]];
a1w = AddPriors[quiet[BuildLikelihood["Wh", Join[GetObservables["Current", "ZandWpole_ee", All, "WUC-LEP"],
  GetObservables["Current", "Top_LHC", All, "LHC_Whel_8_13TeV"]], "EFTtruncation" -> "Quadratic"]], {CHq3[3, 3] -> 1.}];
With[{d = Last[quiet[DeltaChi2[{a1w, a1z}, a1v, "Combine" -> True, "Fixed" -> {CuW[3, 3] -> .3}, "Profile" -> {CHq3[3, 3]}]]]},
  report["the same as \"Combine\" of two likelihoods = Chi2Function of the single likelihood",
    AllTrue[a1pts, near[d["Function"] @@ # + d["Chi2Min"], Chi2Function[a1l, a1v, #, "Fixed" -> {CuW[3, 3] -> .3}, "Profile" -> {CHq3[3, 3]}], 1.*^-10] &]]];

(* ---------- 12. difficult profiled planes ---------- *)
blankP = quiet[MergeLikelihoods[{}]];
mkP[rs_] := quiet[AddPriors[blankP, rs, "AllowAbsent" -> True]];
(* CHD + CHG -> {1, s}, CHWB + CHW -> {1, s}, CHG and CHW with unit priors; profiled chi2 = |x - (1, 1)|^2/(1 + s^2). For s
   = 2^-24 and below c0 - b.F^-1.b/4 in machine numbers loses the parameters (1.734 for 1.7 at (0.3, -0.1); for s = 2^-26
   and 2^-30 it is a constant plane, which would give "no dependence" and Delta chi2 = -2 at the minimum) *)
Do[With[{sc = 2.^-n}, Module[{lk = mkP[{CHD + CHG -> {1., sc}, CHWB + CHW -> {1., sc}, CHG -> 1., CHW -> 1.}], ex, d1, dd},
  ex = Function[q, ((q[[1]] - 1)^2 + (q[[2]] - 1)^2)/(1 + sc^2)];
  d1 = quiet[DeltaChi2[lk, {pa, -2., 2.}, {pb, -2., 2.}, "Model" -> {CHD -> pa, CHWB -> pb}, "Profile" -> {CHG, CHW}]];
  report["profiled plane of the option \"Model\", prior width 2^-" <> ToString[n] <> ": minimum 0 at (1, 1), the function and " <>
      "the expression = the profiled chi2",
    d1["Status"] =!= "no dependence" && Abs[d1["Chi2Min"]] < 1.*^-9 && Max[Abs[d1["Minimum"] - {1., 1.}]] < 1.*^-6 &&
    AllTrue[{{0.3, -0.1}, {0., 0.}, {-1.5, 1.2}}, near[d1["Function"] @@ # + d1["Chi2Min"], ex[#], 1.*^-9] &&
      near[(d1["DeltaChi2"] /. Thread[{pa, pb} -> #]) + d1["Chi2Min"], ex[#], 1.*^-9] &],
    KeyTake[d1, {"Status", "Chi2Min", "Minimum", "Method"}]];
  (* the same data in two likelihoods, combined: the summed entry *)
  dd = quiet[DeltaChi2[{mkP[{CHD + CHG -> {1., sc}, CHWB + CHW -> {1., sc}}], mkP[{CHG -> 1., CHW -> 1.}]}, {pa, -2., 2.},
    {pb, -2., 2.}, "Model" -> {CHD -> pa, CHWB -> pb}, "Profile" -> {CHG, CHW}, "Combine" -> True]];
  report["the same, the data in two likelihoods with \"Combine\": the summed entry",
    Length[dd] === 3 && Abs[Last[dd]["Chi2Min"]] < 1.*^-9 &&
    AllTrue[{{0.3, -0.1}, {0., 0.}}, near[Last[dd]["Function"] @@ # + Last[dd]["Chi2Min"], ex[#], 1.*^-9] &]]]],
  {n, {24, 26, 30}}];
With[{d1 = quiet[DeltaChi2[mkP[{CHD + CHG -> {1., 2.^-10}, CHWB + CHW -> {1., 2.^-10}, CHG -> 1., CHW -> 1.}], {pa, -2., 2.},
    {pb, -2., 2.}, "Model" -> {CHD -> pa, CHWB -> pb}, "Profile" -> {CHG, CHW}]]},
  report["control: prior width 2^-10, the exact route", StringContainsQ[d1["Method"], "exact"] &&
    Abs[d1["Chi2Min"]] < 1.*^-12 && near[d1["Function"][0.3, -0.1], 1.7/(1 + 2.^-20), 1.*^-9]]];
report["control: real data (Current LEP, SM inputs profiled, the option \"Model\"): the exact route",
  StringContainsQ[p2["Method"], "exact"]];
(* CHWB -> Sqrt[pa] + pb is not real for pa < 0; likelihood A has the data on CHD, B on CHWB. With and without "Profile"
   every likelihood of the combination is outside there (Infinity): A alone would show Delta chi2 = -1 at (-1, 0) *)
With[{cA = mkP[{CHD -> {-1., 1.}, CHG -> 1.}], cB = mkP[{CHWB -> 1.}]},
  Do[With[{t = quiet[DeltaChi2[{cA, cB}, {pa, -2., 2.}, {pb, -2., 2.}, "Model" -> {CHD -> pa, CHWB -> Sqrt[pa] + pb},
        "Profile" -> lab, "Combine" -> True]]},
    report["a model not real in part of the plane, two likelihoods combined, \"Profile\" -> " <> ToString[lab, InputForm] <>
        ": the point is outside for each entry",
      Length[t] === 3 && AllTrue[t, #["Function"][-1., 0.] === Infinity &] && near[t[[1]]["Function"][0.25, -0.5], 0.5625, 1.*^-12] &&
      AllTrue[t, #["Chi2Min"] >= -1.*^-12 &]]],
    {lab, {None, {CHG}}}]];
(* three unit-error bins, residuals (8 Sqrt[1 - s] - p, -8 x, -8 y), s = x^2 + y^2, a unit prior on p; at
   p = 0 the chi2 is 64 everywhere, the profiled chi2 32 + 32 s, minimum 32 at the origin *)
Module[{zero = {0., 0., 0.}, obs = "PerfPanelB3", sel, mkB},
  RegisterObs[obs, <|"NBins" -> 3, "Scale" -> {100., 100., 100.}, "SMValue" -> <|"LO" -> zero, "NLO" -> zero, "best" -> zero|>,
    "BSMShift" -> <|"LO" -> <|"Linear" -> zero, "Quadratic" -> zero|>, "NLO" -> <|"Linear" -> zero, "Quadratic" -> zero|>|>,
    "CorrMat" -> IdentityMatrix[3], "ThCorrMat" -> IdentityMatrix[3],
    "Measurements" -> <|"Syn" -> <|"Central" -> {24., 0., 0.}, "ExpErr" -> {1., 1., 1.}, "ThErr" -> zero|>|>|>];
  sel = {<|"Name" -> "PerfPanelB3B", "Observables" -> {obs}, "Experiment" -> "Syn"|>};
  mkB[b_] := quiet[AddPriors[BuildLikelihood["panel B", sel, "Model" -> {CHD -> 24 - 8 Sqrt[1 - px^2 - py^2], CHWB -> 8 px,
    CHbox -> 8 py}, "Overrides" -> {obs -> {CHD + pq + b, CHWB, CHbox}}], {pq -> {-b, 1.}}]];
  Do[With[{d = quiet[DeltaChi2[mkB[b], {px, 0., .5}, {py, 0., .5}, "Profile" -> {pq}]]},
    report["a model likelihood whose slice at the profiled variable 0 is constant (nuisance origin " <> ToString[b] <>
        "): minimum 32 at the origin, Delta chi2 = 32 s",
      d["Status"] =!= "no dependence" && near[d["Chi2Min"], 32., 1.*^-9] && Max[Abs[d["Minimum"] - {0., 0.}]] < 1.*^-6 &&
      AllTrue[{{0.25, 0.25}, {0.125, 0.375}, {0.5, 0.5}}, near[d["Function"] @@ #, 32. (# . #), 1.*^-9] &],
      KeyTake[d, {"Status", "Chi2Min", "Minimum"}]]],
    {b, {0., 1.}}]];

(* ---------- 13. the search lines of a profiled model plane from numbers ---------- *)
Module[{sel, lk, po, d, f, grid, seen = {}, fm, ps13 = {SMP["dMZ"], SMP["dmt"], SMP["dalphas"], SMP["dalphaMZ"]}, ru, dm, ql, n, z13},
  (* real data with quadratic terms, four SM inputs profiled, rules quadratic in both parameters *)
  sel = Join[quiet[GetObservables["Current", "ZandWpole_ee"]], quiet[GetObservables["Current", "Higgs_LHC", "signal_strength"]]];
  ru = {CHD -> 0.02 xa13^2 - 0.01 xb13, CHWB -> 0.01 xa13 xb13, CHl3[1, 1] -> 0.005 xb13^2, CHG -> 0.001 xa13, CuH[3, 3] -> 0.2 xb13 - 0.1 xa13^2,
        CHe[1, 1] -> 0.01 xa13};
  lk = quiet[AddPriors[BuildLikelihood["m13", sel, "Model" -> ru, "EFTtruncation" -> "Quadratic", "SymbolicChi2" -> False,
    "ParametricSM" -> "Linear"], {SMP["dMZ"] -> 1.*^-6, SMP["dmt"] -> 0.0015, SMP["dalphas"] -> 0.001, SMP["dalphaMZ"] -> 3.*^-5}]];
  po = Sequence["Profile" -> "SMInputs", "Fixed" -> {SMP["dMH"] -> 0.}];
  Internal`InheritedBlock[{Chi2Slice},
    DownValues[Chi2Slice] = Prepend[DownValues[Chi2Slice], HoldPattern[Chi2Slice[_, sp_List, ___]] :> Null /; (AppendTo[seen, sp]; False)];
    d = quiet[DeltaChi2[lk, {xa13, -1.5, 1.5}, {xb13, -2., 2.}, po]]];
  f = Chi2Function[lk, {xa13, xb13}, po];
  report["a profiled plane of a model on real data: lines were formed, none with a profiled variable as a symbol and none in both parameters",
    Length[seen] > 20 && FreeQ[Last /@ Cases[Flatten[seen], _Rule], Alternatives @@ ps13] && FreeQ[Cases[Flatten[seen], Except[_Rule]], Alternatives @@ Join[ps13, {xa13, xb13}]],
    {Length[seen], Short[seen, 3]}];
  grid = Flatten[Table[{a, b}, {a, -1.5, 1.5, 0.15}, {b, -2., 2., 0.2}], 1];
  fm = First[SortBy[Table[Quiet[FindMinimum[{f[qa, qb], -1.5 <= qa <= 1.5, -2. <= qb <= 2.}, {{qa, st[[1]]}, {qb, st[[2]]}}]],
    {st, SortBy[grid, f @@ # &][[{1, 40, 120}]]}], First]];
  report["its minimum = the lowest of three direct minimizations of the profiled Chi2Function, exact route",
    StringContainsQ[d["Method"], "exact"] && near[d["Chi2Min"], First[fm], 1.*^-7] && d["Chi2Min"] <= First[fm] + 1.*^-7 First[fm],
    {KeyTake[d, {"Chi2Min", "Minimum", "Method"}], fm}];
  report["its function = the profiled Chi2Function minus the minimum, never below 0 on the grid",
    AllTrue[grid[[1 ;; ;; 17]], near[d["Function"] @@ # + d["Chi2Min"], f @@ #, 1.*^-11] &] && Min[d["Function"] @@@ grid] > -1.*^-7];
  (* the line itself: c0(z) - |q(z)|^2 for polynomials with known coefficients, a range far from 0 included *)
  dm = {{1, -2, 3}, {0, 5, -1}, {2, 0, 0}};
  ql = Function[z, dm . {1., z, z^2}];
  n = CoefficientList[7 + 2 z13 + 60 z13^2 + z13^3 + 11 z13^4 - Total[(dm . {1, z13, z13^2})^2], z13];
  report["the coefficients of a profiled line: an example with known coefficients, in [-1, 1] and in [500, 5000]",
    Max[Abs[dcProfiledLine[{7., 2., 60., 1., 11.}, ql, {-1., 1.}] - n]] < 1.*^-12 && Max[Abs[dcProfiledLine[{7., 2., 60., 1., 11.}, ql, {500., 5000.}] - n]/{1.*^7, 1.*^4, 10., 1.*^-2, 1.*^-6}] < 1.*^-3 &&
      dcProfiledLine["outside", ql, {0., 1.}] === "outside" && dcProfiledLine[{1., 0., 1.}, $Failed &, {0., 1.}] === $Failed,
    {n, N[dcProfiledLine[{7., 2., 60., 1., 11.}, ql, {500., 5000.}]]}];
  (* a residual that is no polynomial while the chi2 at the profiled variable 0 is one: residual Sqrt[1 - y^2] - nu, priors
     nu = -2 +- 1 and y = 0 +- 1; the profiled chi2 (Sqrt[1 - y^2] + 2)^2/2 + y^2 has its minimum 3 at y = +-1 *)
  Module[{z1 = {0.}, l, e},
    RegisterObs["Sec13Root", <|"NBins" -> 1, "Scale" -> {100.}, "SMValue" -> <|"LO" -> z1, "NLO" -> z1, "best" -> z1|>,
      "BSMShift" -> <|"LO" -> <|"Linear" -> z1, "Quadratic" -> z1|>, "NLO" -> <|"Linear" -> z1, "Quadratic" -> z1|>|>, "CorrMat" -> {{1}},
      "ThCorrMat" -> {{1}}, "Measurements" -> <|"Syn" -> <|"Central" -> z1, "ExpErr" -> {1.}, "ThErr" -> z1|>|>|>];
    l = quiet[AddPriors[BuildLikelihood["root", {<|"Name" -> "Sec13RootB", "Observables" -> {"Sec13Root"}, "Experiment" -> "Syn"|>},
      "Model" -> {CHD -> x13}, "Overrides" -> {"Sec13Root" -> {Sqrt[1 - y13^2] - nu13}}], {nu13 -> {-2., 1.}, y13 -> 1.}, "AllowAbsent" -> True]];
    e = quiet[DeltaChi2[l, {x13, -1., 1.}, {y13, -1., 1.}, "Profile" -> {nu13}]];
    report["a profiled line whose residual is no polynomial: the minimum 3 at y = +-1, by the numerical route",
      near[e["Chi2Min"], 3., 1.*^-6] && e["Function"][0., 1.] > -1.*^-6 && near[e["Function"][0., 0.], 1.5, 1.*^-6], KeyTake[e, {"Chi2Min", "Minimum", "Method"}]]];
  (* the check for quadratic terms: a product of a profiled variable with a coordinate that is not listed is seen *)
  report["ERROR: Profile, a product of the profiled variable with a coefficient that is neither listed nor fixed at 0",
    errQ[cap[Chi2Function[quiet[BuildLikelihood["w", GetObservables["Current", "Top_LHC", All, "LHC_Whel_8_13TeV"], "EFTtruncation" -> "Quadratic"]],
      {CuW[3, 3]}, "Profile" -> {CHq3[3, 3]}]], "quadratic term"]]];

Print[];
Print["test_hessian: ", count - fails, " PASS, ", fails, " FAIL"];
Exit[If[fails === 0, 0, 1]],
Print["FAIL  unexpected abort"]; Exit[1]]
