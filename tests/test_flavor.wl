(* ::Package:: *)
(* ============================================================
   tests/test_flavor.wl -- the flavor-symmetry generator (code/FlavorSymmetry.m): FlavorSymmetry, FlavorInvariants, FlavorRules, a
   parameter such as CHq1["ii"] as a coordinate of a likelihood (flavorInvariantQ), and
   ImposeFlavorSymmetry.

   Run:  WolframKernel -script tests/test_flavor.wl      (about 3 minutes)
   Exit code 1 on any FAIL or an unexpected abort. The checks that need files not included in
   this release (a list of names written by a separate program, further classes of data) print
   SKIP where those are missing. Without code/FlavorSymmetry.m the script prints SKIP and exits 0.

   What is checked:
   - counts per operator class against Table 2 of arXiv:2512.04159, four columns, and the other
     presets and "None" (1350 + 1149);
   - the names of the five presets = those written by a separate program (its file is not
     included in this release);
   - every parameter tensor is unchanged by random finite transformations of the group;
   - antisymmetric invariants: the special doublet charge (187 + 17), two different SU(2) factors,
     a pair shared by l and q, nothing new in Cqq1;
   - the rules of the symmetric basis, and (if DsixTools is installed) the unit current squares
     converted by DsixTools' ToSymmetric;
   - the engine: which expressions are parameter names; a parameter in an override is a
     coordinate, with the same chi2, bounds (with a scale), priors, files, merge, replay, labels and
     figures as a plain symbol; a string key inside an override stays data;
   - ImposeFlavorSymmetry: for the five presets on the pole set, the Current bundle and
     the quadratic FCC-ee e+e- -> f fbar blocks, the chi2, the pull rows and the symbolic chi2 of
     the result equal the original at the mapped point (the map taken from the public FlavorRules);
     canceling coefficients, remainders, a restriction that does not exist; zeroed
     coefficients and the NOTEs; contexts; priors before and after; a forced replay, merges in
     both orders, files; running with complete rows (a fixture; no test of a truncating
     running function);
   - further cases: a response behind a
     cancellation, remainders that cancel, turn complex or keep a domain, contexts, the names the
     generator writes and no others, FlavorRules by name, the order of the factors;
   - invalid inputs are ERRORs; random charge vectors and vectorial multiplets pass the
     generator's internal comparison of its two routes.
   Every call of FlavorInvariants compares the contractions with the exact solution of the
   invariance conditions, operator by operator, and aborts on a difference: a PASS of a count is
   also a PASS of that comparison.
   ============================================================ *)
CheckAbort[
root = ParentDirectory[DirectoryName[$InputFileName]];
SetDirectory[root];
(* a copy with development-only data has an export folder; this release does not *)
dev = DirectoryQ[FileNameJoin[{root, "export"}]];
If[!FileExistsQ[FileNameJoin[{root, "code", "FlavorSymmetry.m"}]],
  Print["SKIP  test_flavor: code/FlavorSymmetry.m is not in this copy"]; Exit[0]];
(* DsixTools is NOT loaded here: this file's coefficient names are read (as Global` symbols) before
   anything runs, so Maeli must be loaded without it. It is loaded at the very end, for one
   comparison of plain numbers. *)
Block[{Print}, Get["Maeli.m"]];
(* the numbers pinned in this file are those of "EFTtruncation" -> "Quadratic", set as the default here (the default of
   Maeli is "Linear"; a load of Maeli.m resets it) *)
(SetOptions[BuildLikelihood, "EFTtruncation" -> "Quadratic"]; SetOptions[SingleOperatorBounds, "Details" -> True]);
fails = 0; count = 0;
report[name_, ok_, info___] := (count++; If[!TrueQ[ok], fails++];
  Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name, If[{info} === {} || TrueQ[ok], "", "   " <> ToString[{info}, InputForm]]]);
SetAttributes[errQ, HoldFirst];
errQ[expr_] := Module[{out}, out = Reap[CheckAbort[Block[{Print = Sow[StringJoin[ToString /@ {##}]] &}, expr; "no abort"], $Aborted]];
   out[[1]] === $Aborted && AnyTrue[Flatten[out[[2]]], StringStartsQ[#, "ERROR"] &]];
classes = {"psi2H3", "psi2XH", "psi2H2D", "LLLL", "RRRR", "LLRR", "LRRL", "LRLR"};
cnt[inv_] := {inv["Counts"] /@ classes, inv["Counts"]["Total"]};
bench[xq_] := {FlavorSU["q", {1, 2}], FlavorU1[{{"q", 1} -> xq, {"q", 2} -> xq, {"d", 1} -> -15, {"u", 1} -> -15, {"d", 2} -> 8, {"u", 2} -> 2,
     {"d", 3} -> 10, {"q", 3} -> 17, {"u", 3} -> 17, {"l", 1} -> -2, {"l", 2} -> -3, {"l", 3} -> -1, {"e", 1} -> -23, {"e", 2} -> -17, {"e", 3} -> -8}]};

(* ---------- 1. counts ---------- *)
ref = <|
   "U3^5" -> {{{0, 0}, {0, 0}, {7, 0}, {8, 0}, {9, 0}, {8, 0}, {0, 0}, {0, 0}}, {41, 6}},
   "U2^5" -> {{{3, 3}, {8, 8}, {15, 1}, {23, 0}, {29, 0}, {32, 0}, {1, 1}, {4, 4}}, {124, 23}},
   "U2^2xU3^3" -> {{{1, 1}, {3, 3}, {10, 0}, {16, 0}, {15, 0}, {18, 0}, {0, 0}, {0, 0}}, {72, 10}},
   "MFPcore" -> {{{1, 1}, {3, 3}, {19, 0}, {31, 0}, {60, 0}, {57, 0}, {0, 0}, {0, 0}}, {180, 10}},
   "U1^14" -> {{{1, 1}, {3, 3}, {21, 0}, {45, 0}, {60, 0}, {72, 0}, {0, 0}, {0, 0}}, {211, 10}},
   "None" -> {{{27, 27}, {72, 72}, {51, 30}, {171, 126}, {255, 195}, {360, 288}, {81, 81}, {324, 324}}, {1350, 1149}}|>;
Do[inv[nm] = FlavorInvariants[nm];
  report["counts per class, " <> nm <> ": " <> ToString[ref[nm][[2]]], cnt[inv[nm]] === ref[nm], cnt[inv[nm]]], {nm, Keys[ref]}];
b0 = FlavorInvariants[bench[0]]; b1 = FlavorInvariants[bench[1]];
report["SU(2)_q x U(1)_X, benchmark charges of arXiv:2512.04159 (Table 2, fourth column): 185 + 15",
  cnt[b0] === {{{1, 1}, {3, 3}, {20, 1}, {32, 1}, {61, 1}, {58, 1}, {1, 1}, {0, 0}}, {185, 15}}, cnt[b0]];
report["the same with doublet charge 1: two antisymmetric invariants more, 187 + 17",
  cnt[b1] === {{{1, 1}, {3, 3}, {20, 1}, {32, 1}, {61, 1}, {58, 1}, {1, 1}, {2, 2}}, {187, 17}} &&
   Select[b1["Parameters"], MemberQ[{Cquqd1, Cquqd8}, Head[#]] &] === {Cquqd1["i3j1|[ij]"], Cquqd8["i3j1|[ij]"]}, cnt[b1]];
report["\"Parameters\" has as many entries as the fermionic CP-even count, all different",
  AllTrue[Keys[ref], Length[inv[#]["Parameters"]] === ref[#][[2, 1]] - 9 && DuplicateFreeQ[inv[#]["Parameters"]] &]];

(* ---------- 2. names = those of a separate program ---------- *)
previewFile = FileNameJoin[{root, "docs", "flavor_symmetry", "invariants_preview.md"}];
If[FileExistsQ[previewFile],
prev = Import[previewFile, "Text"];
secs = StringSplit[prev, "\n## "];
secOf = <|"U3^5" -> "U(3)^5", "U2^5" -> "U(2)^5", "U2^2xU3^3" -> "U(2)_q x U(2)_u", "MFPcore" -> "MFP core", "U1^14" -> "U(1)^14"|>;
norm[s_String] := StringReplace[s, " " -> ""];
Do[Module[{sec = SelectFirst[secs, StringStartsQ[#, secOf[nm]] &], names},
   names = norm /@ Flatten[StringCases[#, "`" ~~ x : Except["`"] .. ~~ "`" :> x] & /@ Select[StringSplit[sec, "\n"], StringStartsQ[#, "| `"] &]];
   names = Select[names, StringContainsQ[#, "["] &];
   report["names of " <> nm <> " = those of a separate program (" <> ToString[Length[names]] <> ")",
     Sort[names] === Sort[norm[ToString[#, InputForm]] & /@ inv[nm]["Parameters"]]]], {nm, Keys[secOf]}],
  Print["SKIP  names = those of a separate program: its file is not included in this release"]];
report["examples of names: Cqq1 under U(2)^5",
  Select[inv["U2^5"]["Parameters"], Head[#] === Cqq1 &] === {Cqq1["iijj"], Cqq1["ii33"], Cqq1["ijji"], Cqq1["i33i"], Cqq1[3, 3, 3, 3]}];
report["examples of names: pairs and triplets together (U(2)^2 x U(3)^3)",
  SubsetQ[inv["U2^2xU3^3"]["Parameters"], {Cqd1["iipp"], Cqd1["33pp"], Clu["ppii"], Clu["pp33"], CHl1["pp"], CuH[3, 3]}]];

(* ---------- 3. finite transformations ---------- *)
SeedRandom[20261120];
rndH[n_] := With[{m = RandomReal[{-1, 1}, {n, n}] + I RandomReal[{-1, 1}, {n, n}]}, (m + ConjugateTranspose[m])/2];
groupElement[factors_] := Module[{u = AssociationMap[IdentityMatrix[3] &, {"q", "u", "d", "l", "e"}]},
   Do[Switch[x,
      (FlavorU | FlavorSU)[_, _],
        Module[{fs = Flatten[{x[[1]]}], g = Sort[x[[2]]], h, w, big},
         h = rndH[Length[g]]; If[Head[x] === FlavorSU, h = h - Tr[h]/Length[g] IdentityMatrix[Length[g]]];
         w = MatrixExp[I h]; big = N[IdentityMatrix[3]] + 0. I; big[[g, g]] = w;
         Do[u[f] = big . u[f], {f, fs}]],
      FlavorU1[_],
        With[{al = RandomReal[{-1, 1}]}, Do[With[{f = r[[1, 1]], g = r[[1, 2]]},
           u[f] = DiagonalMatrix[ReplacePart[{1, 1, 1}, g -> Exp[I al r[[2]]]]] . u[f]], {r, x[[1]]}]],
      _, Null], {x, factors}];
   u];
(* C'_{a'} = sum_a C_a prod_k W_k[a_k, a'_k], W = U for an unbarred index, Conjugate[U] for a barred one *)
transform[t_, slots_, u_] := Module[{c = t, n = Length[slots]},
   Do[With[{w = If[slots[[k, 2]], Conjugate[u[slots[[k, 1]]]], u[slots[[k, 1]]]]},
     c = Transpose[Transpose[c, Join[Range[k - 1], {n}, Range[k, n - 1]]] . w, Join[Range[k - 1], Range[k + 1, n], {k}]]], {k, n}];
   c];
invariantQ[sym_] := Module[{iv = FlavorInvariants[sym], u},
   u = groupElement[iv["Factors"]];
   Max[KeyValueMap[Function[{p, t}, Max[Abs[transform[N[t], $FlavorOperators[Head[p]]["Slots"], u] - t]]], iv["Tensors"]]]];
Do[With[{d = invariantQ[nm]}, report["every parameter tensor of " <> nm <> " is unchanged by a random group element", d < 10^-10, d]],
  {nm, {"U3^5", "U2^5", "U2^2xU3^3", "MFPcore", "U1^14"}}];
With[{d = invariantQ[bench[1]]}, report["... also with the antisymmetric invariants (doublet charge 1)", d < 10^-10, d]];
(* the test can fail: a tensor that is not invariant *)
With[{u = groupElement[FlavorSymmetry["U2^5"]], t = N[Normal[SparseArray[{{1, 1} -> 1}, {3, 3}]]]},
  report["a tensor that is NOT invariant fails that test (CHq1[1,1] alone under U(2)^5)",
    Max[Abs[transform[t, $FlavorOperators[CHq1]["Slots"], u] - t]] > 10^-3]];

(* ---------- 4. antisymmetric invariants in general inputs ---------- *)
two = FlavorInvariants[{FlavorSU["q", {1, 2}], FlavorSU[{"u", "d"}, {1, 2}]}];
report["SU(2)_q with an SU(2) shared by u and d: four invariants of Cquqd1, with their names",
  Select[two["Parameters"], Head[#] === Cquqd1 &] === {Cquqd1[3, 3, 3, 3], Cquqd1["i3j3|[ij]"], Cquqd1["3i3j|[ij]"], Cquqd1["ikjl|[ij][kl]"]}];
With[{d = invariantQ[{FlavorSU["q", {1, 2}], FlavorSU[{"u", "d"}, {1, 2}]}]}, report["... and they are invariant", d < 10^-10, d]];
lq = FlavorInvariants[{FlavorSU[{"l", "q"}, {1, 2}]}];
report["a pair shared by l and q: Clq1 has 7 CP-even and 2 CP-odd invariants (deltas alone: 6 and 1)",
  Count[lq["Parameters"], _Clq1] === 7 && Count[lq["CPOdd"], s_ /; StringStartsQ[s, "ImClq1["]] === 2];
report["SU(2)_q without its phase adds nothing to Cqq1 (the antisymmetric candidate vanishes)",
  Count[FlavorInvariants[{FlavorSU["q", {1, 2}]}]["Parameters"], _Cqq1] === Count[FlavorInvariants[{FlavorU["q", {1, 2}]}]["Parameters"], _Cqq1]];
report["equal charges are not a multiplet: U(1) with q1 = q2 = 1 leaves CHq1 with 4 CP-even + 1 CP-odd",
  With[{iv = FlavorInvariants[{FlavorU1[{{"q", 1} -> 1, {"q", 2} -> 1}]}]},
   Count[iv["Parameters"], _CHq1] === 4 && Count[iv["CPOdd"], s_ /; StringStartsQ[s, "ImCHq1["]] === 1]];
SeedRandom[7];
report["random charge vectors and vectorial multiplets pass the internal comparison of the two routes",
  AllTrue[Join[
     Table[{FlavorU1[Flatten[Table[{f, g} -> RandomInteger[{-3, 3}], {f, {"q", "u", "d", "l", "e"}}, {g, 3}], 1]]}, {4}],
     {{FlavorSU["q", {1, 2}], FlavorU1[Flatten[Table[{f, g} -> RandomInteger[{-2, 2}], {f, {"u", "d", "l", "e"}}, {g, 3}], 1]]},
      {FlavorSU[{"q", "u", "d"}, {1, 2, 3}]}, {FlavorSU["q", {2, 3}], FlavorU["u", {1, 3}]}, {FlavorU[{"l", "e"}, {1, 2}], FlavorSU["d", {1, 2, 3}]}}],
    AssociationQ[FlavorInvariants[#]] &]];

(* ---------- 5. rules ---------- *)
report["rules under U(3)^5: Cqq1 has two structures, Cee one (Fierz)",
  FlavorRules["U3^5", {Cqq1[1, 1, 1, 1], Cqq1[1, 1, 2, 2], Cqq1[1, 2, 2, 1], Cqq1[1, 1, 1, 2], Cee[1, 1, 1, 1], Cee[1, 1, 2, 2], Cee[1, 2, 2, 1]}] ===
   {Cqq1[1, 1, 1, 1] -> Cqq1["pprr"] + Cqq1["prrp"], Cqq1[1, 1, 2, 2] -> Cqq1["pprr"], Cqq1[1, 2, 2, 1] -> Cqq1["prrp"], Cqq1[1, 1, 1, 2] -> 0,
    Cee[1, 1, 1, 1] -> 2 Cee["pprr"], Cee[1, 1, 2, 2] -> Cee["pprr"], Cee[1, 2, 2, 1] -> Cee["pprr"]}];
report["rules under U(2)^5: tied, third-generation and forbidden components",
  FlavorRules["U2^5", {Cqq1[1, 1, 3, 3], Cqq1[3, 3, 1, 1], Cqq1[1, 3, 3, 1], CHq1[1, 1], CHq1[2, 2], CHq1[1, 2], CuH[3, 3], CuH[1, 1]}] ===
   {Cqq1[1, 1, 3, 3] -> Cqq1["ii33"], Cqq1[3, 3, 1, 1] -> Cqq1["ii33"], Cqq1[1, 3, 3, 1] -> Cqq1["i33i"], CHq1[1, 1] -> CHq1["ii"],
    CHq1[2, 2] -> CHq1["ii"], CHq1[1, 2] -> 0, CuH[3, 3] -> CuH[3, 3], CuH[1, 1] -> 0}];
report["CP conservation: the CP-odd coefficients without a flavor index go to zero, the CP-even ones have no rule",
  FlavorRules["U3^5", {CHGtilde, CWtilde, CHD, CHWB}] === {CHGtilde -> 0, CWtilde -> 0}];
report["the default list of components: 1341 fermionic ones and the six CP-odd bosonic ones",
  Length[FlavorRules["MFPcore"]] === 1341 + 6];
report["\"Components\": what a parameter feeds", inv["U3^5"]["Components"][Cee["pprr"]] ===
   {Cee[1, 1, 1, 1] -> 2, Cee[1, 1, 2, 2] -> 1, Cee[1, 1, 3, 3] -> 1, Cee[2, 2, 2, 2] -> 2, Cee[2, 2, 3, 3] -> 1, Cee[3, 3, 3, 3] -> 2}, inv["U3^5"]["Components"][Cee["pprr"]]];
(* the numbers for the normalization check at the end (DsixTools not loaded yet) *)
r6 = {Cqq1[1, 1, 1, 1], Cqq1[1, 1, 2, 2], Cqq1[1, 2, 2, 1], Cqq1[2, 2, 1, 1]} /.
    FlavorRules["U3^5", {Cqq1[1, 1, 1, 1], Cqq1[1, 1, 2, 2], Cqq1[1, 2, 2, 1], Cqq1[2, 2, 1, 1]}] /. {Cqq1["pprr"] -> 1, Cqq1["prrp"] -> 0};
r8 = {Cee[1, 1, 1, 1], Cee[1, 1, 2, 2], Cee[1, 2, 2, 1], Cee[2, 2, 1, 1]} /.
    FlavorRules["U3^5", {Cee[1, 1, 1, 1], Cee[1, 1, 2, 2], Cee[1, 2, 2, 1], Cee[2, 2, 1, 1]}] /. Cee["pprr"] -> 1/2;

(* ---------- 6. invalid input ---------- *)
bad = {"an empty list" -> {}, "an unknown preset" -> "U3^6", "an unknown field" -> {FlavorU["x", {1, 2}]},
   "a generation 4" -> {FlavorU["q", {1, 4}]}, "a repeated generation" -> {FlavorU["q", {1, 1}]},
   "SU on one generation" -> {FlavorSU["q", {1}]}, "two multiplets sharing a flavor" -> {FlavorU["q", {1, 2}], FlavorSU["q", {2, 3}]},
   "charges that differ within a multiplet" -> {FlavorSU["q", {1, 2}], FlavorU1[{{"q", 1} -> 1}]},
   "a machine-number charge" -> {FlavorU1[{{"q", 1} -> 1.5}]}, "a flavor with two charges" -> {FlavorU1[{{"q", 1} -> 1, {"q", 1} -> 2}]},
   "not a factor" -> {FlavorU["q", {1, 2}], "U1"}, "FlavorNone with another factor" -> {FlavorNone[], FlavorU["q", {1, 2}]},
   "not a symmetry" -> 3};
Do[report["ERROR for " <> b[[1]], errQ[FlavorInvariants[b[[2]]]]], {b, bad}];
report["ERROR for an unknown preset in FlavorSymmetry, with a hint", errQ[FlavorSymmetry["U2^6"]]];
report["a preset by name = its factors", FlavorInvariants[FlavorSymmetry["U2^5"]]["Parameters"] === inv["U2^5"]["Parameters"]];

(* ---------- 7. the engine: a parameter as a coordinate of a likelihood ---------- *)
quiet[x_] := Block[{Print}, x]; SetAttributes[quiet, HoldAll];
report["flavorInvariantQ: every parameter of the presets and of the benchmark is a parameter name or a component, never both",
  AllTrue[Join[Join @@ (inv[#]["Parameters"] & /@ {"U3^5", "U2^5", "U2^2xU3^3", "MFPcore", "U1^14"}), b1["Parameters"]],
   Xor[flavorInvariantQ[#], isWCQ[#]] &]];
report["flavorInvariantQ accepts well-formed names", AllTrue[{CHq1["ii"], Cqq1["i33i"], Cqq1["pprr"], Cqd1["iipp"],
    Cquqd1["i3j1|[ij]"], Cquqd1["ikjl|[ij][kl]"], CuH["i3"] /. "i3" -> "ii"}, flavorInvariantQ]];
report["flavorInvariantQ refuses everything else",
  NoneTrue[{CHq1["i"], CHq1["11"], CHq1["ij"], CHq1["iii"], Cqq1["ii3"], Cqq1["iijj|[ij]"], Cqq1["ijkl|[ij]"], Cqq1["ijij|[ij][ij]"],
    Cqq1["iiab"], Cqq1["ii44"], Cquqd1["i3j1|[ij]|"], Cquqd1["i3j1|ij"], Cquqd1["i3j1|[ij"], CHD["ii"], CG["ii"], tag["cal"], SMP["dMZ"], SMP["ii"],
    CHq1[1, 1], CHq1["ii", "ii"], CHq1["ii", 1], CHq1, "CHq1[ii]", Missing["NotBuilt"], Slot["ii"], f["ii"]}, flavorInvariantQ]];
report["isWCQ is unchanged: a parameter is not passed to a running function", !isWCQ[CHq1["ii"]] && isWCQ[CHq1[1, 1]] && isWCQ[CHD]];
report["the running-output test still refuses an undefined call with a string", !rgeOutputQ[unknownRow["cal"]] && rgeOutputQ[2. CHD]];
poleBlocks = quiet[GetObservables["Current", "ZandWpole_ee"]];
bl[opts___] := quiet[BuildLikelihood["t", poleBlocks, "PertOrder" -> "LO", opts]];
likRef = bl[];
(* a calibration key in an override must stay data *)
calF[x_?NumericQ, tag["cal"]] := 2 x; calF[x_?NumericQ, _] := x;
likCal = bl["Overrides" -> {"MW" -> {calF[CHD, tag["cal"]]}}]; likTwo = bl["Overrides" -> {"MW" -> {2 CHD}}];
report["an ordinary build is untouched: a string key inside an override is not a coordinate",
  likCal["Variables"] === likTwo["Variables"] && FreeQ[likCal["Variables"], tag] &&
   Abs[quiet[Chi2Function[likCal, {CHD}]][0.3]/quiet[Chi2Function[likTwo, {CHD}]][0.3] - 1] < 10^-12];
(* a parameter in an override: MW shifted by a CHq1["ii"] + b CHq1["ii"]^2 + c CHD *)
likPar = bl["Overrides" -> {"MW" -> {0.5 CHq1["ii"] + 0.1 CHq1["ii"]^2 + 0.2 CHD}}];
likSym = bl["Overrides" -> {"MW" -> {0.5 zz + 0.1 zz^2 + 0.2 CHD}}];
report["a parameter in an override is a coordinate, and the only new one",
  Complement[likPar["Variables"], likRef["Variables"]] === {CHq1["ii"]}];
report["the chi2 in a parameter = the chi2 in a plain symbol at the same place (Chi2Function, gradient, Hessian, symbolic chi2)",
  Module[{fp, fs, gp, gs, hp, hs, pt = {0.013, -0.021}},
   {fp, gp, hp} = quiet[#[likPar, {CHq1["ii"], CHD}]] & /@ {Chi2Function, Chi2Gradient, Chi2Hessian};
   {fs, gs, hs} = quiet[#[likSym, {zz, CHD}]] & /@ {Chi2Function, Chi2Gradient, Chi2Hessian};
   Max[Abs[Flatten[{fp @@ pt - fs @@ pt, gp @@ pt - gs @@ pt, hp @@ pt - hs @@ pt}]]] === 0. &&
    Abs[(likPar["Chi2"] /. Thread[likPar["Variables"] -> 0] /. {}) - fp[0, 0]] < 10^-9 &&
    Abs[((likPar["Chi2"] /. {CHq1["ii"] -> 0.013, CHD -> -0.021}) /. Thread[likPar["Variables"] -> 0]) - fp @@ pt] < 10^-9]];
report["Chi2Slice and Chi2QuadraticForm take a parameter",
  Module[{sl = quiet[Chi2Slice[likPar, {CHq1["ii"]}]], qf},
   (* the pole predictions have tree-level quadratic terms: a quadratic form needs the linear truncation *)
   qf = quiet[Chi2QuadraticForm[bl["Overrides" -> {"MW" -> {0.5 CHq1["ii"] + 0.2 CHD}}, "EFTtruncation" -> "Linear"], {CHq1["ii"], CHD}]];
   PolynomialQ[sl, CHq1["ii"]] && Exponent[sl, CHq1["ii"]] === 4 && qf["Variables"] === {CHq1["ii"], CHD} && Dimensions[qf["Matrix"]] === {2, 2}]];
bPar = First[quiet[SingleOperatorBounds[likPar, {CHq1["ii"]}]]]; bSym = First[quiet[SingleOperatorBounds[likSym, {zz}]]];
report["a bound on a parameter has a scale in TeV, and the edges and scales of a plain symbol at the same place",
  NumberQ[bPar["EffScale"]] && bPar["EffScale"] > 0 && bPar["EffScale"] === bSym["EffScale"] && bPar["EffScaleLower"] === bSym["EffScaleLower"] &&
   bPar["EffScaleUpper"] === bSym["EffScaleUpper"] && bPar["Status"] === bSym["Status"] &&
   Max[Abs[{bPar["Lower"] - bSym["Lower"], bPar["Upper"] - bSym["Upper"]}]] < 10^-12 &&
   Abs[bPar["EffScale"] - Max[Abs[{bPar["Lower"], bPar["Upper"]}]]^(-1/2)] < 10^-12, bPar];
report["BoundTable has a row for a parameter", !FreeQ[quiet[BoundTable[likPar, {CHq1["ii"], CHD}]], _Grid | _Dataset | _TableForm | _Graphics | _Column]];
likPri = quiet[AddPriors[likPar, {CHq1["ii"] -> 0.1, Cqq1["iijj"] -> {0.2, 1.}}]];
report["AddPriors takes a parameter, also one that is not yet a coordinate",
  SubsetQ[likPri["Variables"], {CHq1["ii"], Cqq1["iijj"]}] &&
   Abs[quiet[Chi2Function[likPri, {CHq1["ii"], Cqq1["iijj"]}]][0.05, 0.7] - quiet[Chi2Function[likPar, {CHq1["ii"]}]][0.05] - 0.25 - 0.25] < 10^-9];
report["ERROR: a prior on a malformed name", errQ[AddPriors[likPar, {CHq1["ij"] -> 0.1}]]];
report["ERROR: an accessor with a parameter the likelihood does not have", errQ[Chi2Function[likPar, {CHq1["i3"] /. "i3" -> "pp"}]]];
With[{tmp = FileNameJoin[{$TemporaryDirectory, "maeli_flavor_" <> ToString[$ProcessID] <> ".wxf"}]},
  quiet[ExportLikelihood[likPar, tmp]];
  With[{back = quiet[ImportLikelihood[tmp]]},
   report["a likelihood with a parameter survives export and import",
    back["Variables"] === likPar["Variables"] && quiet[Chi2Function[back, {CHq1["ii"], CHD}]][0.013, -0.021] === quiet[Chi2Function[likPar, {CHq1["ii"], CHD}]][0.013, -0.021]]];
  Quiet[DeleteFile[tmp]]];
report["merge and replay keep a parameter",
  Module[{m = quiet[MergeLikelihoods[{likPar, quiet[BuildLikelihood["dy", GetObservables["Future", "ZandWpole_ee", All, "Z3-FCCee1"], "PertOrder" -> "LO"]]}]], rp},
   rp = quiet[BuildPullTable[likPar, "Pulls" -> "bins"]];
   (* the REBUILT rows, at a point with the parameter not zero, against a likelihood built with "bins" *)
   With[{direct = bl["Overrides" -> {"MW" -> {0.5 CHq1["ii"] + 0.1 CHq1["ii"]^2 + 0.2 CHD}}, "Pulls" -> "bins"], th = {CHq1["ii"] -> 0.02, CHD -> -0.013},
      pv = Function[l, arraysPullValues[pullSource[l[[1]]], l[[1]]["PullArrays"]["Rows"], {CHq1["ii"] -> 0.02, CHD -> -0.013}]]},
    MemberQ[m["Variables"], CHq1["ii"]] && MemberQ[rp["Variables"], CHq1["ii"]] && Length[pv[rp]] > 20 && Length[pv[rp]] === Length[pv[direct]] &&
     Max[Abs[pv[rp] - pv[direct]]/(1 + Abs[pv[direct]])] < 10^-10 && Max[Abs[pv[rp] - pv[rp] /. {}]] == 0 &&
     Max[Abs[pv[rp] - arraysPullValues[pullSource[rp[[1]]], rp[[1]]["PullArrays"]["Rows"], {}]]] > 10^-6]]];
chiAtMW[shift_] := With[{l = quiet[BuildLikelihood["mw", quiet[GetObservables["Current", "ZandWpole_ee", "W_pole", All, "MW"]], "PertOrder" -> "LO", "Overrides" -> {"MW" -> {shift zz}}]]},
   quiet[Chi2Function[l, {zz}]][1.]];
report["pull rows evaluate with a parameter: one row per observable, the row of MW has its value",
  With[{th = {CHq1["ii"] -> 0.02, CHD -> -0.013}, rows = quiet[EvalPullTable[likPar, {CHq1["ii"] -> 0.02, CHD -> -0.013}]]},
   With[{pv = arraysPullValues[pullSource[likPar[[1]]], likPar[[1]]["PullArrays"]["Rows"], th]},
    (* 23 observables; the row of MW (a block of its own) is the chi2 of that bin alone *)
    Length[rows] === 23 && Length[pv] === 23 && Count[ObservableLabel[#["Observable"], "Text"] & /@ rows, "m_W"] === 1 &&
     Abs[pv[[First[FirstPosition[#["Name"] & /@ likPar[[1]]["PullArrays"]["Rows"], "MW"]]]] - chiAtMW[0.5 0.02 + 0.1 0.02^2 + 0.2 (-0.013)]] < 10^-9 &&
     Abs[SelectFirst[rows, ObservableLabel[#["Observable"], "Text"] === "m_W" &]["Chi2"] - chiAtMW[0.5 0.02 + 0.1 0.02^2 + 0.2 (-0.013)]] < 0.001]]];
report["labels: the pattern is the superscript, an antisymmetric pair after a thin space",
  dcTeXString /@ {CHq1["ii"], Cqq1["i33i"], Cquqd1["i3j1|[ij]"], CHq1[3, 3], CuH["i3"] /. "i3" -> "ii"} ===
   {"C_{Hq}^{(1)\\,ii}", "C_{qq}^{(1)\\,i33i}", "C_{quqd}^{(1)\\,i3j1\\,[ij]}", "C_{Hq}^{(1)\\,33}", "C_{uH}^{ii}"} &&
   FreeQ[dcNativeLabel[Cquqd1["i3j1|[ij]"]], s_String /; StringContainsQ[s, "|"]] &&
   !FreeQ[dcNativeLabel[Cquqd1["i3j1|[ij]"]], s_String /; StringContainsQ[s, "i3j1"]] && dcNameParts[tag["cal"]] === None && dcNameParts[CHq1["ij"]] === None,
  dcTeXString /@ {CHq1["ii"], Cqq1["i33i"], Cquqd1["i3j1|[ij]"], CHq1[3, 3]}];
report["a plane of a parameter and a coefficient is drawn", Head[quiet[DeltaChi2Plot[likPar, {CHq1["ii"], -0.2, 0.2}, {CHD, -0.2, 0.2}, "TeX" -> False]]] === Graphics];

(* ---------- 8. ImposeFlavorSymmetry ---------- *)
SetAttributes[{errAnyQ, notes}, HoldFirst];
errAnyQ[expr_] := Module[{out}, out = Reap[CheckAbort[Block[{Print = Sow[StringJoin[ToString /@ {##}]] &}, expr; "no abort"], $Aborted]];
   out[[1]] === $Aborted && AnyTrue[Flatten[out[[2]]], StringContainsQ[#, "ERROR"] &]];
notes[expr_] := Flatten[Reap[Block[{Print = Sow[StringJoin[ToString /@ {##}]] &}, expr]][[2]]];
agree[a_, b_] := Max[Abs[Flatten[{a - b}]]/(1 + Abs[Flatten[{a}]])] < 10^-10;
pullVals[l_, pt_] := With[{a = l[[1]]}, arraysPullValues[pullSource[a], a["PullArrays"]["Rows"], pt]];
(* the original at the point C = P theta against the result at theta; the map from the public FlavorRules *)
symCheck[lik0_, sym_, seed_] := Module[{s, rules, allPar, th, pt, f0, f1, v0 = lik0["Variables"], vs},
   s = quiet[ImposeFlavorSymmetry[lik0, sym]]; vs = s["Variables"];
   rules = quiet[FlavorRules[sym, v0]];
   allPar = likelihoodVariables[v0 /. rules];
   SeedRandom[seed]; th = Thread[allPar -> RandomReal[{-0.02, 0.02}, Length[allPar]]];
   pt = Thread[v0 -> (v0 /. rules /. th)];
   f0 = quiet[Chi2Function[lik0, v0]] @@ (v0 /. pt); f1 = quiet[Chi2Function[s, vs]] @@ (vs /. th);
   <|"s" -> s, "th" -> th, "pt" -> pt, "n" -> Length[vs], "all" -> (vs === allPar),
     "ok" -> (SubsetQ[allPar, vs] && agree[f0, f1] && agree[pullVals[lik0, pt], pullVals[s, th]] &&
        (MissingQ[s["Chi2"]] || agree[s["Chi2"] /. th, f1]) && s["Options"]["FlavorSymmetry"] === flavorCanonical[FlavorInvariants[sym]["Factors"]])|>];
presets5 = {"U3^5", "U2^5", "U2^2xU3^3", "MFPcore", "U1^14"};
likBundle = If[dev, quiet[BuildLikelihood["bundle", GetObservables["Current", {"Top_LHC", "Higgs_LHC", "Diboson_LHC", "AbovePole_ee"}]]],
  Print["SKIP  the Current bundle (Top, Higgs, Diboson, AbovePole): Diboson_LHC is not included in this release"]; Missing["DevOnly"]];
likEEff = quiet[BuildLikelihood["eeff", GetObservables["Future", "AbovePole_ee", "difermion"]]];
Do[With[{l = ll[[2]]}, Do[With[{r = symCheck[l, nm, 11]},
     report["chi2, pull rows and symbolic chi2 of the symmetrized likelihood = the original at the mapped point: " <> ll[[1]] <> ", " <> nm <>
        " (" <> ToString[Length[l["Variables"]]] <> " -> " <> ToString[r["n"]] <> " coordinates)",
        r["ok"] && r["all"] && r["n"] === ll[[3]][nm], {r["ok"], r["all"], r["n"], ll[[3]][nm]}]], {nm, presets5}]],
  {ll, Select[{{"pole set (LO)", likRef, AssociationThread[presets5 -> {10, 20, 12, 21, 23}]},   (* U2^5: 4 of the 20 (the third-generation lepton and down dipoles) enter quadratically only *)
        {"Current bundle", likBundle, AssociationThread[presets5 -> {41, 88, 62, 103, 116}]},
        {"FCC-ee e+e- -> f fbar, quadratic", likEEff, AssociationThread[presets5 -> {20, 45, 30, 54, 59}]}}, !MissingQ[#[[2]]] &]}];
report["with no symmetry (\"None\") the likelihood is unchanged", Module[{r = symCheck[likRef, "None", 3]}, r["ok"] && r["s"]["Variables"] === likRef["Variables"]]];
report["the remainders of a parametric SM (\"Exact\") keep their input shifts", Module[{l = bl["ParametricSM" -> "Exact"], r},
   r = symCheck[l, "U2^5", 4]; r["ok"] && SubsetQ[r["s"]["Variables"], Cases[l["Variables"], _SMP]] && Cases[l["Variables"], _SMP] =!= {}]];
sU2 = quiet[ImposeFlavorSymmetry[likRef, "U2^5"]];
report["a second call for the same symmetry does not run the generator again",
  Module[{n = 0, s2}, s2 = CheckAbort[Block[{flavorOperatorInvariants}, flavorOperatorInvariants[___] := (n++; Abort[]); quiet[ImposeFlavorSymmetry[likRef, "U2^5"]]], $Aborted];
   n === 0 && s2 =!= $Aborted && s2["Variables"] === sU2["Variables"]]];
report["a likelihood that already carries a symmetry is refused (ERROR)", errQ[ImposeFlavorSymmetry[sU2, "U3^5"]]];
report["wrong arguments are ERRORs", errQ[ImposeFlavorSymmetry[likRef]] && errQ[ImposeFlavorSymmetry[likRef, "U2^6"]] && errQ[ImposeFlavorSymmetry[3, "U2^5"]]];
report["a likelihood without arrays is refused (ERROR)", errQ[ImposeFlavorSymmetry[LikelihoodObject[KeyDrop[likRef[[1]], "Arrays"]], "U2^5"]]];
report["\"SymbolicChi2\" -> False stays: no symbolic chi2, the accessors work",
  Module[{r = symCheck[bl["SymbolicChi2" -> False], "U2^5", 5]}, r["ok"] && MissingQ[r["s"]["Chi2"]] && MissingQ[r["s"]["PullTable"]]]];
report["a bound on a parameter of the symmetrized likelihood has a scale",
  With[{b = quiet[SingleOperatorBounds[sU2, {CHq1["ii"]}]]}, NumberQ[b[[1]]["EffScale"]] && b[[1]]["Status"] === "ok"], quiet[SingleOperatorBounds[sU2, {CHq1["ii"]}]]];
(* Wolfram 15.0.1 (ARM64): Total[s], Mean[s] and v . s of a machine SparseArray matrix s go through the
   kernel's transposed sparse matrix-vector product, whose overflow check reads the 8 bytes before its
   result; the kernel can die there (exit 139, about once per 45 calls of BuildLikelihood with
   "Coefficients" on the Future Higgs class). The change of coordinates must not reach that product:
   Total, Mean and Dot are watched while a symmetry is imposed and a likelihood is restricted (Mean is
   called once before: its first use loads its package, which would protect Total and Dot again). Not
   seen: calls inside kernel functions, and other workloads (native builds, replays, accessors). *)
With[{hits = Module[{hits = {}, on = True, smQ},
    smQ[x_] := Head[x] === SparseArray && ArrayDepth[x] === 2;
    Mean[{1., 2.}];
    Internal`InheritedBlock[{Total, Dot, Mean},
     Unprotect[Total, Dot, Mean];
     Total[x_?smQ, l___] /; on && MatchQ[{l}, {} | {1} | {{1}} | {{1, 1}}] := (AppendTo[hits, "Total"]; Block[{on = False}, Total[x, l]]);
     Mean[x_?smQ] /; on := (AppendTo[hits, "Mean"]; Block[{on = False}, Mean[x]]);
     Dot[a___, v_ /; on && VectorQ[v] && Head[v] =!= SparseArray, x_?smQ, b___] := (AppendTo[hits, "Dot"]; Block[{on = False}, Dot[a, v, x, b]]);
     quiet[ImposeFlavorSymmetry[likEEff, "U2^5"]];
     quiet[BuildLikelihood["h", GetObservables["Future", "Higgs_LHC"], "Coefficients" -> {CHq1[3, 3], CHq3[3, 3], CuH[3, 3]}]]];
    hits]},
 report["ImposeFlavorSymmetry and \"Coefficients\" take no column sum (Total, Mean) of a SparseArray matrix and put no vector before one in a Dot",
  hits === {}, Tally[hits]]];

(* small likelihoods: MW alone, with an override *)
mwBlocks = quiet[GetObservables["Current", "ZandWpole_ee", "W_pole", All, "MW"]];
mw[shift_] := quiet[BuildLikelihood["mw", mwBlocks, "PertOrder" -> "LO", "Overrides" -> {"MW" -> {shift}}]];
imp[l_, sym_] := quiet[ImposeFlavorSymmetry[l, sym]];
chiAt[l_, pt_] := With[{v = l["Variables"]}, If[v === {}, quiet[Chi2Function[l, {CHD}, "AllowAbsent" -> True]][0.], quiet[Chi2Function[l, v]] @@ (v /. pt /. Thread[v -> 0.])]];
report["tied coefficients add up: x + y -> 2 theta",
  Module[{s = imp[mw[0.3 CHq1[1, 1] + 0.3 CHq1[2, 2] + 0.2 CHD], "U2^5"]},
   s["Variables"] === {CHD, CHq1["ii"]} && agree[chiAt[s, {CHq1["ii"] -> 0.01, CHD -> 0.02}], chiAt[mw[0.6 zz + 0.2 CHD], {zz -> 0.01, CHD -> 0.02}]]]];
report["a parameter whose coefficients cancel is not a coordinate: x - y + x^2 - y^2",
  imp[mw[CHq1[1, 1] - CHq1[2, 2] + CHq1[1, 1]^2 - CHq1[2, 2]^2 + 0.2 CHD], "U3^5"]["Variables"] === {CHD}];
report["... also with the weights of the symmetric basis: Cee[1,1,1,1] - 2 Cee[1,1,2,2] under U(3)^5",
  imp[mw[0.3 Cee[1, 1, 1, 1] - 0.6 Cee[1, 1, 2, 2] + 0.2 CHD], "U3^5"]["Variables"] === {CHD}];
report["... and a likelihood left without any coordinate", Module[{s = imp[mw[0.3 CHq1[1, 1] - 0.3 CHq1[2, 2]], "U3^5"]},
   s["Variables"] === {} && agree[chiAt[s, {}], chiAt[mw[0.2 CHD], {}]]]];
report["a remainder is substituted: 0.01 Exp[x + y] -> 0.01 Exp[2 theta]",
  Module[{s = imp[mw[0.01 Exp[CHq1[1, 1] + CHq1[2, 2]] + 0.2 CHD], "U2^5"]},
   s["Variables"] === {CHD, CHq1["ii"]} && agree[chiAt[s, {CHq1["ii"] -> 0.3, CHD -> 0.02}], chiAt[mw[0.01 Exp[2 zz] + 0.2 CHD], {zz -> 0.3, CHD -> 0.02}]]]];
report["a remainder that becomes a constant leaves no coordinate: 0.001/(1 + x - y)",
  imp[mw[0.001/(1 + CHq1[1, 1] - CHq1[2, 2]) + 0.2 CHD], "U3^5"]["Variables"] === {CHD}];
report["a restriction that does not exist is an ERROR naming the bin: 0.001/(x - y)",
  With[{l = Quiet[mw[0.001/(CHq1[1, 1] - CHq1[2, 2]) + 0.2 CHD]]}, errQ[ImposeFlavorSymmetry[l, "U3^5"]] &&
    AnyTrue[notes[CheckAbort[ImposeFlavorSymmetry[l, "U3^5"], Null]], StringContainsQ[#, "bin 1 of MW"] &]]];
report["forbidden and CP-odd coefficients are set to zero, with one NOTE listing them",
  Module[{l = mw[0.3 CuH[1, 1] + 0.1 CHWtilde + 0.2 CHD], n, s},
   n = notes[s = ImposeFlavorSymmetry[l, "U2^5"]];
   s["Variables"] === {CHD} && Count[n, x_ /; StringContainsQ[x, "set to zero"]] === 1 &&
    AnyTrue[n, StringContainsQ[#, "CuH[1, 1]"] && StringContainsQ[#, "CHWtilde"] &] && agree[chiAt[s, {CHD -> 0.02}], chiAt[mw[0.2 CHD], {CHD -> 0.02}]]]];
report["no NOTE when nothing is set to zero and there is no running", notes[ImposeFlavorSymmetry[mw[0.3 CHq1[1, 1] + 0.2 CHD], "U2^5"]] === {}];
report["a parameter of the symmetry that is already a coordinate is kept and adds to its components",
  Module[{s = imp[mw[0.5 CHq1["ii"] + CHq1[1, 1] + 0.2 CHD], "U2^5"]},
   s["Variables"] === {CHD, CHq1["ii"]} && agree[chiAt[s, {CHq1["ii"] -> 0.01, CHD -> 0.02}], chiAt[mw[1.5 zz + 0.2 CHD], {zz -> 0.01, CHD -> 0.02}]]]];
report["a parameter name of another symmetry is an ERROR", errQ[ImposeFlavorSymmetry[mw[0.5 CHq1["pp"] + 0.2 CHD], "U2^5"]]];
report["an indexed coefficient that is no component is an ERROR", errQ[ImposeFlavorSymmetry[mw[0.5 CHq1[1, 1, 1] + 0.2 CHD], "U2^5"]] &&
   errQ[ImposeFlavorSymmetry[mw[0.5 CHq1[4, 4] + 0.2 CHD], "U2^5"]]];
report["coefficients in another context give parameters in that context",
  Module[{s = imp[mw[0.3 ctxA`CHq1[1, 1] + 0.3 ctxA`CHq1[2, 2] + 0.2 CHD], "U2^5"]},
   s["Variables"] === Sort[{CHD, ctxA`CHq1["ii"]}] && agree[chiAt[s, {ctxA`CHq1["ii"] -> 0.01, CHD -> 0.02}], chiAt[mw[0.6 zz + 0.2 CHD], {zz -> 0.01, CHD -> 0.02}]]]];
report["one coefficient name in two contexts is an ERROR", errQ[ImposeFlavorSymmetry[mw[0.3 CHq1[1, 1] + 0.3 ctxA`CHq1[2, 2] + 0.2 CHD], "U2^5"]]];

(* priors *)
report["priors after the symmetry: on a parameter (also one that is not yet a coordinate) and on an untouched symbol",
  Module[{p = quiet[AddPriors[sU2, {CHq1["ii"] -> 0.1, CeH[3, 3] -> {0.01, 0.2}, CHD -> 0.3}]], th = {CHq1["ii"] -> 0.02, CeH[3, 3] -> 0.05, CHD -> -0.01}},
   !MemberQ[sU2["Variables"], CeH[3, 3]] && MemberQ[p["Variables"], CeH[3, 3]] && p["Options"]["FlavorSymmetry"] === sU2["Options"]["FlavorSymmetry"] &&
    agree[chiAt[p, th] - chiAt[sU2, th], (0.02/0.1)^2 + ((0.05 - 0.01)/0.2)^2 + (0.01/0.3)^2]]];
report["... on a component that the symmetry ties, or forbids, or on a CP-odd coefficient: ERROR",
  errQ[AddPriors[sU2, {CHq1[1, 1] -> 0.1}]] && errQ[AddPriors[sU2, {CuH[1, 1] -> 0.1}]] && errQ[AddPriors[sU2, {CHWtilde -> 0.1}]]];
report["... on a parameter name of another symmetry: ERROR", errQ[AddPriors[sU2, {CHq1["pp"] -> 0.1}]]];
report["a prior of the original on a tied coefficient is an ERROR; on an untouched symbol it is kept",
  errQ[ImposeFlavorSymmetry[quiet[AddPriors[likRef, {CHq1[1, 1] -> 0.1}]], "U2^5"]] &&
   Module[{r = symCheck[quiet[AddPriors[likRef, {CHD -> 0.1}]], "U2^5", 6]}, r["ok"] && r["s"]["Options"]["Priors"] === {CHD -> {0, 0.1}}]];

(* replay, forced *)
report["a forced replay rebuilds the original and imposes the symmetry: bins and blocks",
  Module[{r = symCheck[likRef, "U2^5", 7], rb, rk, ob},
   rb = quiet[BuildPullTable[r["s"], "Pulls" -> "bins"]]; rk = quiet[BuildPullTable[rb, "Pulls" -> "blocks"]];
   ob = quiet[BuildPullTable[likRef, "Pulls" -> "bins"]];
   AssociationQ[rb[[1]]["PullArrays"]["Source"]] && rb[[1]]["PullArrays"]["Source"]["Variables"] === r["s"]["Variables"] &&
    agree[pullVals[ob, r["pt"]], pullVals[rb, r["th"]]] && agree[pullVals[r["s"], r["th"]], pullVals[rk, r["th"]]] &&
    (MissingQ[rb["PullTable"]] || agree[rb["PullTable"][[All, 3]] /. r["th"], pullVals[rb, r["th"]]]) && rb["Options"]["FlavorSymmetry"] === r["s"]["Options"]["FlavorSymmetry"]]];
report["the symmetry cannot be layered on a replay", quiet[BuildPullTable[sU2, "FlavorSymmetry" -> "U3^5"]] === $Failed];
report["the direct method without the arrays (referenceLikelihood) applies the stamped symmetry too",
  Module[{r = symCheck[likRef, "U3^5", 8], ref}, ref = quiet[referenceLikelihood[r["s"]]];
   agree[ref["Chi2"] /. r["th"], chiAt[r["s"], r["th"]]] && ref["Variables"] === r["s"]["Variables"]]];

(* merge *)
likDY = quiet[BuildLikelihood["dy", GetObservables["Future", "ZandWpole_ee", All, "Z3-FCCee1"], "PertOrder" -> "LO"]];
report["merged then imposed = imposed then merged, also after a forced replay",
  Module[{m0 = quiet[MergeLikelihoods[{likRef, likDY}]], r, m2, a, b},
   r = symCheck[m0, "U2^5", 9];
   m2 = quiet[MergeLikelihoods[{imp[likRef, "U2^5"], imp[likDY, "U2^5"]}]];
   a = quiet[BuildPullTable[r["s"], "Pulls" -> "bins"]]; b = quiet[BuildPullTable[m2, "Pulls" -> "bins"]];
   r["ok"] && m2["Variables"] === r["s"]["Variables"] && agree[chiAt[m2, r["th"]], chiAt[r["s"], r["th"]]] &&
    m2["Options"]["FlavorSymmetry"] === r["s"]["Options"]["FlavorSymmetry"] &&
    AllTrue[r["s"]["Options"]["MergeInputs"], flavorStamp[#["Options"]] === r["s"]["Options"]["FlavorSymmetry"] &] &&
    agree[pullVals[a, r["th"]], pullVals[b, r["th"]]] && agree[pullVals[a, r["th"]], pullVals[quiet[BuildPullTable[m0, "Pulls" -> "bins"]], r["pt"]]]]];
report["a merge of inputs with different symmetries, or of one with and one without, is an ERROR",
  errAnyQ[MergeLikelihoods[{imp[likRef, "U2^5"], imp[likDY, "U3^5"]}]] && errAnyQ[MergeLikelihoods[{imp[likRef, "U2^5"], likDY}]]];
report["a merge of symmetrized inputs with one coefficient name in two contexts is an ERROR",
  With[{pair = {imp[mw[0.3 ctxA`CHl1[1, 1] + 0.3 ctxA`CHl1[2, 2] + 0.2 CHD], "U2^5"], imp[likDY, "U2^5"]}},
   MemberQ[pair[[2]]["Variables"], CHl1["ii"]] && errAnyQ[MergeLikelihoods[pair]] &&
    AnyTrue[notes[CheckAbort[MergeLikelihoods[pair], Null]], StringContainsQ[#, "different contexts"] &]]];

(* files *)
report["export and import keep the symmetry; the imported likelihood replays",
  Module[{tmp = FileNameJoin[{$TemporaryDirectory, "maeli_flavor_sym_test.wxf"}], back, rb, th},
   quiet[ExportLikelihood[sU2, tmp]]; back = quiet[ImportLikelihood[tmp]]; Quiet[DeleteFile[tmp]];
   SeedRandom[10]; th = Thread[sU2["Variables"] -> RandomReal[{-0.02, 0.02}, Length[sU2["Variables"]]]];
   rb = quiet[BuildPullTable[back, "Pulls" -> "bins"]];
   back["Variables"] === sU2["Variables"] && back["Options"]["FlavorSymmetry"] === sU2["Options"]["FlavorSymmetry"] &&
    agree[chiAt[back, th], chiAt[sU2, th]] && agree[pullVals[rb, th], pullVals[quiet[BuildPullTable[sU2, "Pulls" -> "bins"]], th]]]];

(* running (with a running function of the user's own, complete rows are the user's responsibility, one NOTE) *)
rgeT[c : CHq1[i_, i_], lo_, hi_] := 0.9 c + 0.02 (CHq1[1, 1] + CHq1[2, 2] + CHq1[3, 3]) + 0.01 CHu[3, 3];
rgeT[c_, lo_, hi_] := c;
likRun = bl["RGEFunc" -> rgeT, "HiScale" -> 3000.];
report["with running (complete rows): the result = the original at the mapped point, also after a forced replay",
  Module[{r = symCheck[likRun, "U2^5", 12], rb},
   rb = quiet[BuildPullTable[r["s"], "Pulls" -> "bins"]];
   r["ok"] && agree[pullVals[rb, r["th"]], pullVals[quiet[BuildPullTable[likRun, "Pulls" -> "bins"]], r["pt"]]]]];
report["with running there is one NOTE that complete rows are assumed; without running none",
  Count[notes[ImposeFlavorSymmetry[likRun, "U1^14"]], x_ /; StringContainsQ[x, "complete rows"]] === 1 &&
   NoneTrue[notes[ImposeFlavorSymmetry[likRef, "U1^14"]], StringContainsQ[#, "complete rows"] &]];

(* ---------- 8b. further cases ---------- *)
gwBlocks = quiet[GetObservables["Current", "ZandWpole_ee", "W_pole", All, "GamW"]];
gw[shift_] := quiet[BuildLikelihood["gw", gwBlocks, "PertOrder" -> "LO", "Overrides" -> {"GamW" -> {shift}}]];
With[{x = CHq1[1, 1], y = CHq1[2, 2], p = CHq1["ii"], k = 2^44},
 (* a response that survives a cancellation by thirteen orders of magnitude *)
 report["a coefficient 2^44 x - (2^44 - 1) y keeps its response (linear and quadratic)",
  Module[{l = mw[k x - (k - 1) y], s, l2 = mw[k x^2 - (k - 1) y^2], s2},
   s = imp[l, "U2^5"]; s2 = imp[l2, "U2^5"];
   (* the original is a difference of two numbers of order 10^10 in machine numbers: good to 1e-3 or exact, depending on the
      processor (a fused multiply-add on Apple processors, none on Intel ones); the result is exact *)
   s["Variables"] === {p} && Abs[chiAt[s, {p -> 0.001}]/chiAt[l, {x -> 0.001, y -> 0.001}] - 1] < 0.003 && agree[chiAt[s, {p -> 0.001}], chiAt[mw[zz], {zz -> 0.001}]] &&
    (* the quadratic one: = the original at the mapped point; both evaluate the canceling form in machine numbers, good to 1e-2 *)
    s2["Variables"] === {p} && agree[chiAt[s2, {p -> 0.3}], chiAt[l2, {x -> 0.3, y -> 0.3}]] &&
    Abs[chiAt[s2, {p -> 0.3}]/chiAt[mw[zz^2], {zz -> 0.3}] - 1] < 0.05 && Abs[chiAt[s2, {p -> 0.3}]/chiAt[mw[0. zz], {zz -> 0.3}] - 1] > 0.5]];
 report["... rounding residues are still zero: 0.3 x - (0.1 + 0.2) y, and its square form",
  imp[mw[0.3 x - (0.1 + 0.2) y + 0.2 CHD], "U2^5"]["Variables"] === {CHD} && imp[mw[0.3 x^2 - (0.1 + 0.2) y^2 + 0.2 CHD], "U2^5"]["Variables"] === {CHD}];
 report["... merge then impose = impose then merge for such a bin, and the forced replay gives the stored rows",
  Module[{a = mw[k x^2 - (k - 1) y^2], b = gw[x], m1, m2, th = {p -> 0.1}},
   m1 = imp[quiet[MergeLikelihoods[{a, b}]], "U2^5"]; m2 = quiet[MergeLikelihoods[{imp[a, "U2^5"], imp[b, "U2^5"]}]];
   m1["Variables"] === {p} && m2["Variables"] === {p} && agree[chiAt[m1, th], chiAt[m2, th]] &&
    agree[chiAt[m1, th], chiAt[quiet[MergeLikelihoods[{a, b}]], {x -> 0.1, y -> 0.1}]] &&
    agree[Sort[pullVals[m1, th]], Sort[pullVals[quiet[BuildPullTable[m1, "Pulls" -> "bins"]], th]]] &&
    agree[Sort[pullVals[m1, th]], Sort[pullVals[m2, th]]]]];
 report["a restriction without a real value is an ERROR (Sqrt[(x - y)^2 - 1], also beside another coordinate)",
  errQ[ImposeFlavorSymmetry[mw[Sqrt[(x - y)^2 - 1]], "U2^5"]] && errQ[ImposeFlavorSymmetry[mw[Sqrt[(x - y)^2 - 1] + 0.2 CHD], "U2^5"]]];
 report["a restriction with a domain is kept: ConditionalExpression[x, x > 1 || x != y]",
  Module[{l = mw[ConditionalExpression[x, x > 1 || x != y]], s}, s = imp[l, "U2^5"];
   s["Variables"] === {p} && agree[chiAt[s, {p -> 2.}], chiAt[l, {x -> 2., y -> 2.}]] && agree[chiAt[s, {p -> 2.}], chiAt[mw[zz], {zz -> 2.}]]]];
 report["a remainder that cancels the linear part leaves no coordinate: x - y Exp[x - y]",
  Module[{s = imp[mw[x - y Exp[x - y]], "U2^5"], s2 = imp[mw[0.3 x - (0.1 + 0.2) y Exp[x - y] + 0.2 CHD], "U2^5"], qf},
   qf = quiet[Chi2QuadraticForm[s]];
   s["Variables"] === {} && s[[1]]["Arrays"]["Remainder"] === {0} && agree[qf["Constant"], chiAt[mw[0. CHD], {}]] &&
    quiet[referenceLikelihood[s]]["Variables"] === {} && s2["Variables"] === {CHD} &&
    quiet[BuildPullTable[s, "Pulls" -> "bins"]]["Variables"] === {}]];
 report["... and a remainder whose polynomial part does not cancel joins the arrays: x + y^3/x + Sin[x - y]",
  Module[{l = Quiet[mw[x + y^3/x + Sin[x - y] + 0.2 CHD]], s}, s = Quiet[imp[l, "U2^5"]];
   s["Variables"] === {CHD, p} && s[[1]]["Arrays"]["Remainder"] === {0} &&
    agree[chiAt[s, {p -> 0.3, CHD -> 0.1}], chiAt[mw[zz + zz^2 + 0.2 CHD], {zz -> 0.3, CHD -> 0.1}]] && AssociationQ[quiet[Chi2QuadraticForm[imp[mw[x + y Exp[x - y] + 0.2 CHD], "U2^5"]]]]]];
 report["a prior on a parameter written with a symbol of another context is an ERROR",
  errQ[AddPriors[imp[mw[x], "U2^5"], {ctxB`CHq1["ii"] -> 1.}]] && errQ[AddPriors[imp[mw[x + CHD], "U2^5"], {ctxB`CHD -> 1.}]]];
 report["a coefficient without a flavor index in two contexts is an ERROR (impose, merge)",
  errQ[ImposeFlavorSymmetry[mw[CHD + ctxB`CHD + x], "U2^5"]] && errAnyQ[MergeLikelihoods[{imp[mw[CHD + x], "U2^5"], imp[gw[ctxB`CHD + x], "U2^5"]}]]];
 report["a user's own heads in two contexts are no clash, in either order of merge and impose",
  Module[{a = mw[one`tag[1] + x], b = gw[two`tag[1] + x], m1, m2},
   m1 = imp[quiet[MergeLikelihoods[{a, b}]], "U2^5"]; m2 = quiet[MergeLikelihoods[{imp[a, "U2^5"], imp[b, "U2^5"]}]];
   m1["Variables"] === m2["Variables"] && Length[m1["Variables"]] === 3 &&
    agree[chiAt[m1, {p -> 0.01, one`tag[1] -> 0.02, two`tag[1] -> 0.03}], chiAt[m2, {p -> 0.01, one`tag[1] -> 0.02, two`tag[1] -> 0.03}]]]];
 report["FlavorRules recognizes coefficients in another context, with the parameters on the same symbols",
  FlavorRules["U2^5", {ctxB`CHq1[1, 1], ctxB`CHWtilde, ctxB`Cee[1, 1, 1, 1]}] === {ctxB`CHq1[1, 1] -> ctxB`CHq1["ii"], ctxB`CHWtilde -> 0, ctxB`Cee[1, 1, 1, 1] -> 2 ctxB`Cee["iijj"]} &&
   FlavorRules["U2^5", {CHq1[1, 1], CHWtilde}] === {CHq1[1, 1] -> CHq1["ii"], CHWtilde -> 0} && errQ[FlavorRules["U2^5", {CHq1[1, 1], ctxB`CHq1[2, 2]}]]];
 report["only names as the generator writes them are parameter names",
  (flavorInvariantQ[CHq1[#]] & /@ {"ii", "pp", "jj", "rr", "ij|[ij]", "pr|[pr]", "ip"}) === {True, True, False, False, False, False, False} &&
   (flavorInvariantQ /@ {Cqq1["iijj"], Cqq1["ijji"], Cqq1["jjii"], Cqq1["ijij"], Cqq1["iipp"], Cqq1["ppii"], Cqq1["iirr"], Cquqd1["i3j1|[ij]"], Cquqd1["j3i1|[ji]"],
        Cquqd1["ikjl|[ij][kl]"], Cquqd1["ijkl|[ik][jl]"], Cquqd1["p3r1|[pr]"]}) ===
    {True, True, False, False, True, True, False, True, False, True, False, False}];
 report["every name the generator emits is a parameter name (presets and eight other symmetries)",
  AllTrue[Join[presets5, {"None", bench[0], bench[1], {FlavorSU[{"q", "u"}, {1, 3}]}, {FlavorSU["q", {1, 2}], FlavorSU[{"u", "d"}, {1, 2}]},
      {FlavorSU["q", {1, 2}], FlavorSU["u", {1, 2}], FlavorSU["d", {1, 2}]}, {FlavorSU[{"l", "q", "u"}, {1, 2, 3}]}, {FlavorU[{"l", "e"}, {2, 3}]},
      {FlavorU1[{{"q", 1} -> 1, {"q", 2} -> 1}]}}],
   Function[sy, AllTrue[FlavorInvariants[sy]["Parameters"], flavorInvariantQ[#] || MatchQ[#, _[__Integer]] &]]]];
 report["a string form that the generator does not write (CHq1[\"jj\"]) inside an override is data",
  Module[{fn, l}, fn[z_?NumericQ, ctxB`CHq1["jj"]] := 2 z; fn[z_?NumericQ, _] := z;
   l = mw[fn[userX, ctxB`CHq1["jj"]]];
   l["Variables"] === {userX} && agree[chiAt[l, {userX -> 0.01}], chiAt[mw[2 zz], {zz -> 0.01}]]]];
 report["one symmetry with its factors in another order is one stamp and one set of names; the two merge",
  Module[{rev = Reverse[FlavorSymmetry["U2^5"]] /. FlavorU[f_, g_] :> FlavorU[{f}, Reverse[g]], a, b},
   a = imp[mw[x], "U2^5"]; b = imp[gw[y], rev];
   FlavorInvariants[rev]["Parameters"] === FlavorInvariants["U2^5"]["Parameters"] &&
    a["Options"]["FlavorSymmetry"] === b["Options"]["FlavorSymmetry"] && quiet[MergeLikelihoods[{a, b}]]["Variables"] === {p}]];
 report["a likelihood with a symbolic pull table only keeps it, in the parameters",
  Module[{l = mw[x + 0.2 CHD], s}, s = quiet[ImposeFlavorSymmetry[LikelihoodObject[KeyDrop[l[[1]], "PullArrays"]], "U2^5"]];
   MatchQ[s["PullTable"], {{_, _, _, _}}] && agree[s["PullTable"][[1, 3]] /. {p -> 0.01, CHD -> 0.02}, chiAt[s, {p -> 0.01, CHD -> 0.02}]]]]];

(* ---------- 9. the normalization, independent of the map: the unit current square
   (sum_p fbar_p gamma f_p)^2 converted by DsixTools' ToSymmetric. Last, because it loads DsixTools. ---------- *)
If[Quiet[FindFile["DsixTools`"]] =!= $Failed,
  Block[{Print}, Quiet[Needs["DsixTools`"]]];
  Module[{dd, pick, toSym = ToExpression["DsixTools`ToSymmetric"], s6, s8},
   dd = Table[KroneckerDelta[p, r] KroneckerDelta[s, t], {p, 3}, {r, 3}, {s, 3}, {t, 3}];
   pick[a_] := Extract[a, {{1, 1, 1, 1}, {1, 1, 2, 2}, {1, 2, 2, 1}, {2, 2, 1, 1}}];
   s6 = pick[toSym[dd, 6]]; s8 = pick[toSym[dd, 8]];
   report["unit current square by DsixTools' ToSymmetric = the rules: Cqq1 (category 6) with \"pprr\" = 1, \"prrp\" = 0", r6 === s6, {r6, s6}];
   report["... Cee (category 8) with \"pprr\" = 1/2: 1, 1/2, 1/2, 1/2", r8 === s8 && s8 === {1, 1/2, 1/2, 1/2}, {r8, s8}]],
  Print["SKIP  DsixTools is not installed: the normalization check against ToSymmetric"]];

Print[]; Print["test_flavor: ", count - fails, " PASS, ", fails, " FAIL"];
If[fails > 0, Exit[1]];
, Print["FAIL  test_flavor aborted unexpectedly"]; Exit[1]];
