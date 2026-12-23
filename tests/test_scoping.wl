(* ::Package:: *)
(* ============================================================
   tests/test_scoping.wl -- a user's symbol never takes the value of a loop variable of the engine.

   The engine is loaded in Global`. Table, Do, Sum, FindRoot, FindMinimum, ... give their variable its values through Block,
   so inside such a loop a user's symbol of the same name would have the loop's value: a model parameter named k would make
   the limit on a mass (SingleOperatorBounds, BoundTable) ignore "Fixed" -> {k -> ...} and give the limit at k = 1.
   Therefore every such variable of the engine is local to its definition.

   Run:  WolframKernel -script tests/test_scoping.wl      (about four minutes)
   Exit code 1 on any FAIL or an unexpected abort.

   What is checked:
   1. statically, with CodeParser: in code/Functions.m, code/FlavorSymmetry.m and code/MaeliUpdate.m no variable of Table, Do, Sum, Product,
      their parallel and numerical forms, the plotting functions, FindRoot, FindMinimum, NMinimize, NDSolve, ... and no
      variable of Block given a value is left without a lexical binding (Module, With, Function, a pattern);
   2. dynamically: a model whose coupling is named like loop variables of the engine (and a few common
      names) gives, in every function, the numbers of the same model with a coupling of a safe name that sorts next to it
      (Chi2Function, Chi2Gradient, Chi2Hessian, Chi2Slice, SingleOperatorBounds on the mass and on the coupling, with and
      without running, BoundTable, EvalPullTable, AddPriors, DeltaChi2 and DeltaChi2Plot of the model likelihood and with
      the option "Model", a prior and a "Fixed" value of a user symbol on a likelihood in coefficients).
   ============================================================ *)
root = ParentDirectory[DirectoryName[$InputFileName]];
SetDirectory[root];
Needs["CodeParser`"];
(* a failed load (an ERROR at load is an Abort) must not end the script with exit code 0; the load stays a statement
   of its own, outside the CheckAbort below, so that the package symbols of the body are read after it *)
If[CheckAbort[Block[{Print}, Get["Maeli.m"]]; False, True],
  Print["FAIL  Maeli.m did not load (an ERROR at load; Get[\"Maeli.m\"] without Block[{Print}, ...] shows it)"]; Exit[1]];
(* the numbers pinned in this file are those of "EFTtruncation" -> "Quadratic", set as the default here (the default of
   Maeli is "Linear"; a load of Maeli.m resets it) *)
(SetOptions[BuildLikelihood, "EFTtruncation" -> "Quadratic"]; SetOptions[SingleOperatorBounds, "Details" -> True]);
CheckAbort[
fails = 0; count = 0;
report[name_, ok_, info___] := (count++; If[!TrueQ[ok], fails++];
  Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name, If[{info} === {} || TrueQ[ok], "", "   " <> ToString[{info}, InputForm]]]);
quiet[expr_] := Block[{Print}, expr]; SetAttributes[quiet, HoldFirst];

(* ---------- 1. the static scan ---------- *)
loopHeads = {"Table", "Do", "Sum", "Product", "ParallelTable", "ParallelDo", "ParallelSum", "NSum", "NProduct", "NIntegrate",
   "Plot", "ParametricPlot", "ContourPlot", "RegionPlot", "Plot3D", "LogPlot", "LogLogPlot", "LogLinearPlot",
   "FindRoot", "FindMinimum", "FindMaximum", "NMinimize", "NMaximize", "Minimize", "Maximize", "NDSolve", "NDSolveValue"};
symName[LeafNode[Symbol, s_String, _]] := s;
symName[_] := None;
src[n_] := n[[-1]][Source];
head[CallNode[h_LeafNode, _, _]] := symName[h];
head[_] := None;
args[CallNode[_, a_List, _]] := a;
args[_] := {};
isList[n_] := head[n] === "List";
varNames[lst_] := DeleteCases[Replace[args[lst], {s : LeafNode[Symbol, _, _] :> symName[s],
     c_CallNode /; MemberQ[{"Set", "SetDelayed"}, head[c]] :> symName[First[args[c]]], _ -> None}, {1}], None];
varInits[lst_] := Cases[args[lst], c_CallNode /; MemberQ[{"Set", "SetDelayed"}, head[c]] :> args[c][[2]]];
patNames[n_] := Cases[n, CallNode[LeafNode[Symbol, "Pattern", _], {s : LeafNode[Symbol, _, _], ___}, _] :> symName[s], {0, Infinity}];
iterVars[h_, a_List] := Flatten[Map[Function[sp, Which[
      isList[sp] && Length[args[sp]] >= 1 && MatchQ[First[args[sp]], LeafNode[Symbol, _, _]] &&
        !MemberQ[{"NMinimize", "NMaximize", "Minimize", "Maximize"}, h], {symName[First[args[sp]]]},
      isList[sp] && AllTrue[args[sp], isList[#] &], Map[If[MatchQ[First[args[#]], LeafNode[Symbol, _, _]], symName[First[args[#]]], Nothing] &, args[sp]],
      isList[sp] && AllTrue[args[sp], MatchQ[#, LeafNode[Symbol, _, _]] &], symName /@ args[sp],
      MatchQ[sp, LeafNode[Symbol, _, _]] && MemberQ[{"NMinimize", "NMaximize", "Minimize", "Maximize", "FindRoot", "FindMinimum", "FindMaximum"}, h], {symName[sp]},
      True, {}]], Rest[a]]];
scanFile[file_] := Module[{ast = CodeParse[File[file], SourceConvention -> "LineColumn"], loops = {}, blocks = {}, walk},
  walk[n_, bound_] := Module[{h = head[n], a = args[n], vs},
    Which[
     !MatchQ[n, _CallNode], Null,
     MemberQ[{"Module", "With"}, h] && Length[a] >= 2 && isList[First[a]],
      vs = varNames[First[a]];
      Scan[walk[#, bound] &, varInits[First[a]]];
      Scan[walk[#, Union[bound, vs]] &, Rest[a]],
     h === "Function" && Length[a] >= 2,
      vs = If[isList[First[a]], symName /@ args[First[a]], {symName[First[a]]}];
      Scan[walk[#, Union[bound, vs]] &, Rest[a]],
     MemberQ[{"SetDelayed", "Set", "RuleDelayed", "Rule", "TagSetDelayed", "UpSetDelayed", "Condition"}, h] && Length[a] >= 2,
      walk[First[a], bound]; Scan[walk[#, Union[bound, patNames[First[a]]]] &, Rest[a]],
     h === "Block" && Length[a] >= 2 && isList[First[a]],
      Scan[If[MemberQ[{"Set", "SetDelayed"}, head[#]] && !MemberQ[bound, symName[First[args[#]]]] &&
          !StringStartsQ[symName[First[args[#]]], "$"], AppendTo[blocks, {symName[First[args[#]]], src[#][[1, 1]]}]] &, args[First[a]]];
      Scan[walk[#, bound] &, a],
     MemberQ[loopHeads, h] && Length[a] >= 2,
      vs = Select[DeleteDuplicates[iterVars[h, a]], StringQ[#] && !MemberQ[bound, #] && !StringStartsQ[#, "$"] &];
      If[vs =!= {}, AppendTo[loops, {h, vs, src[n][[1, 1]]}]];
      Scan[walk[#, bound] &, a],
     True, walk[n[[1]], bound]; Scan[walk[#, bound] &, a]]];
  Scan[walk[#, {}] &, ast[[2]]];
  {loops, blocks}];
Do[With[{r = scanFile[FileNameJoin[{root, "code", f}]]},
   report["static scan of code/" <> f <> ": every loop variable and every Block variable with a value is bound lexically",
     r === {{}, {}}, "loops (head, variables, line)", r[[1]], "Block (variable, line)", r[[2]]]],
  {f, {"Functions.m", "FlavorSymmetry.m", "MaeliUpdate.m"}}];

(* ---------- 2. the names ---------- *)
(* names of loop variables of the engine (code/Functions.m, code/FlavorSymmetry.m) and a few common parameter names *)
names = {"a", "ap", "assign", "b", "c", "cl", "d", "e", "expt", "f", "fa", "fb", "g", "h", "i", "int", "j", "k", "leaf", "lev",
   "li", "m", "name", "o", "obs", "obsName", "p", "pr", "q", "r", "run", "s", "side", "sys", "t", "w", "x", "xe", "ye",
   "eps", "lam", "kappa", "z"};
data = quiet[GetObservables["Current", "ZandWpole_ee"]];
likC = quiet[BuildLikelihood["lep", data]];
shapes[gr_] := Flatten[{Cases[gr, FilledCurve[c_] :> c, Infinity], Cases[gr, Line[c_] :> c, Infinity]}];
fingerprint[nm_String] := With[{p = Symbol[nm]}, Module[{rules, lm, ln, lo, r = <||>},
   rules = {CHD -> -2 p^2 (1000/M)^2, CHbox -> -p^2/2 (1000/M)^2};
   lm = quiet[BuildLikelihood["m", data, "HiScale" -> M, "Model" -> rules]];
   ln = quiet[BuildLikelihood["m", data, "Model" -> rules]];
   lo = quiet[BuildLikelihood["o", data, "Overrides" -> {"MW" -> First[BSMShiftTable["MW"]["NLO"]["Linear"]] + 0.01 p}]];
   r["Chi2Function"] = Chi2Function[lm, {M, p}][7000., 0.7];
   r["Chi2Gradient"] = Chi2Gradient[lm, {M, p}][7000., 0.7];
   r["Chi2Hessian"] = Chi2Hessian[lm, {M, p}][7000., 0.7];
   r["Chi2Slice"] = Chi2Slice[lm, {p, M -> 7000.}] /. p -> 0.7;
   r["limit on M"] = Lookup[First[quiet[SingleOperatorBounds[lm, {M}, "Fixed" -> {p -> 0.5}, "ConstrainingObs" -> False]]], {"Lower", "Status"}];
   r["bound on the coupling"] = Lookup[First[quiet[SingleOperatorBounds[lm, {p}, "Fixed" -> {M -> 7000.}]]], {"Lower", "Upper", "Observable"}];
   r["bound, no running"] = Lookup[First[quiet[SingleOperatorBounds[ln, {p}, "Fixed" -> {M -> 7000.}, "ConstrainingObs" -> False]]], {"Lower", "Upper"}];
   r["BoundTable"] = Last[First[quiet[BoundTable[lm, {M}, "Fixed" -> {p -> 0.5}, "ConstrainingObs" -> False, "Quantity" -> "Coefficient"]]][[2]]];
   r["EvalPullTable"] = quiet[EvalPullTable[lm, {M -> 7000., p -> 0.7}]][[All, Key["Experiment"]]];
   r["AddPriors"] = Chi2Function[AddPriors[lm, {p -> {0.3, 0.2}}], {M, p}][7000., 0.7];
   r["DeltaChi2"] = Lookup[quiet[DeltaChi2[lm, {M, 2000., 30000.}, {p, 0., 2.}]], {"Chi2Min", "Status", "Minimum"}];
   r["DeltaChi2Plot"] = shapes[quiet[DeltaChi2Plot[lm, {M, 2000., 30000.}, {p, 0.05, 2.}, "TeX" -> False, ScalingFunctions -> {"Log", None},
      PlotLegends -> None]]];
   r["DeltaChi2, option Model"] = Lookup[quiet[DeltaChi2[likC, {M, 2., 30.}, {p, 0., 2.}, "Model" -> {CHD -> -2 p^2/M^2, CHbox -> -p^2/2/M^2}]],
     {"Chi2Min", "Status", "Minimum"}];
   r["DeltaChi2Plot, option Model"] = shapes[quiet[DeltaChi2Plot[likC, {M, 2., 30.}, {p, 0.05, 2.}, "Model" -> {CHD -> -2 p^2/M^2, CHbox -> -p^2/2/M^2},
      "TeX" -> False, PlotLegends -> None]]];
   r["override symbol: Fixed and prior"] = {Chi2Function[AddPriors[lo, {p -> 0.1}], {CHD}, "Fixed" -> {p -> 0.3}][0.01],
      Lookup[First[quiet[SingleOperatorBounds[lo, {CHD}, "Fixed" -> {p -> 0.3}, "ConstrainingObs" -> False]]], {"Lower", "Upper"}]};
   r]];
(* the safe name sorts on the same side of M as the tested one (the order of the variables changes the traced points
   of a figure): m sorts before M, mzzSafe after it *)
beforeM[nm_String] := First[Sort[{Symbol[nm], M}]] =!= M;
safeOf[nm_] := If[beforeM[nm] === beforeM[nm <> "zzSafe"], nm <> "zzSafe", If[beforeM[nm], "lzzSafe", "nzzSafe"]];
(* numbers to 1e-12 (relative to their size, at least 1), anything else exactly, lists element by element *)
sameQ[a_?NumericQ, b_?NumericQ] := Abs[a - b] <= 10.^-12 Max[1., Abs[a]];
sameQ[a_List, b_List] := Length[a] === Length[b] && And @@ MapThread[sameQ, {a, b}];
sameQ[a_, b_] := a === b;
Do[Module[{got = Quiet[CheckAbort[fingerprint[nm], $Aborted]], ref = Quiet[CheckAbort[fingerprint[safeOf[nm]], $Aborted]], bad},
    bad = If[got === $Aborted || ref === $Aborted, {"aborted"}, Select[Keys[ref], !sameQ[got[#], ref[#]] &]];
    report["a model parameter named " <> nm <> ": every function gives the numbers of the same model with the parameter named " <>
      safeOf[nm], bad === {}, bad]], {nm, names}];

Print[];
Print["test_scoping: ", count - fails, " PASS, ", fails, " FAIL"];
Exit[If[fails === 0, 0, 1]],
Print["FAIL  unexpected abort"]; Exit[1]]
