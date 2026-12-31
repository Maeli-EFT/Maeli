(* ============================================================
   code/FlavorSymmetry.m -- exact flavor symmetries on the Wilson coefficients: the generator.
   The generator touches no likelihood: it turns a symmetry into its invariant parameters and the map from every
   coefficient component to them; ImposeFlavorSymmetry (at the end) applies that map to a likelihood. Loaded by
   Maeli.m after code/Functions.m.

   Copyright (C) 2026 Ben A. Stefanek

   This file is part of Maeli. Maeli is free software: you can redistribute it and/or modify it under the terms
   of the GNU General Public License as published by the Free Software Foundation, either version 3 of the
   License, or (at your option) any later version. Maeli is distributed in the hope that it will be useful, but
   WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
   PURPOSE. See the GNU General Public License for more details. You should have received a copy of it along
   with Maeli (the file LICENSE); if not, see <https://www.gnu.org/licenses/>.
   Additional term under section 7(b) of that license: the author attributions and the citation notices of
   Maeli (in its source files, README.md and CITATION.cff, and any printed when the package is loaded) must be
   preserved in copies and in modified versions. The Maeli name and logo are not covered (see README.md).

   A symmetry is a list of factors (strings "q", "u", "d", "l", "e"; generations 1, 2, 3):
     FlavorU[field, gens]    U(n) on these generations of one field (or of a list of fields alike)
     FlavorSU[field, gens]   SU(n): the same without the overall phase (two or three generations)
     FlavorU1[charges]       one U(1): {{field, gen} -> charge, ...}, exact charges
     FlavorNone[]            no symmetry (alone in the list; for checks)
   or the name of a preset:  "U3^5", "U2^5", "U2^2xU3^3", "MFPcore", "U1^14", "None".

   Functions
     FlavorSymmetry[name]             the factors of a preset
     FlavorInvariants[sym]            <|"Factors", "Parameters", "CPOdd", "Counts", "Description",
                                        "Components", "Bosonic", "Tensors"|>
     FlavorRules[sym, components]     rules component -> combination of the parameters (0 when the
                                      symmetry, or CP conservation, forbids it)
     ImposeFlavorSymmetry[lik, sym]   a built likelihood in the invariant parameters (at the end of
                                      this file)
   Names: the operator with one string, the index positions: a digit is a fixed
   generation, a letter that appears twice a Kronecker delta over a multiplet (i j k l for a pair,
   p r s t for a triplet); after a bar, antisymmetrized pairs of letters that appear once,
   Cquqd1["i3j1|[ij]"] (epsilon_12 = +1 for the generations in increasing order). An invariant that
   is one component keeps its integer indices. A name is relative to the symmetry.
   A parameter theta stands for the coefficient tensor theta x (the sum of the distinct tensors
   that the identities of the symmetric basis relate to its pattern; for a Hermitian operator also
   their conjugates). CP conservation is imposed with the symmetry: the parameters are
   the CP-even ones (real parts), and the CP-odd coefficients without a flavor index are set to 0.

   How it is made: route A builds candidate tensors by contraction (delta, and the
   antisymmetric tensor of a pair), projects them on the identities and keeps an independent set in
   the order of the names; route B solves the invariance conditions on the full tensor exactly.
   The two must give the same space for every operator, or the call is an ERROR.
   ============================================================ *)

$FlavorFields = {"q", "u", "d", "l", "e"};

(* ---------- operator table: head -> class, slots {field, barred}, Hermitian, identities ---------- *)
flavorBil[a_, b_] := {{a, True}, {b, False}};
flavorFour[a_, b_, c_, d_] := {{a, True}, {b, False}, {c, True}, {d, False}};
$flavorSwap = {3, 4, 1, 2};    (* C_prst = C_stpr *)
$flavorFierz = {1, 4, 3, 2};   (* C_prst = C_ptsr (Cee) *)
flavorOp[cls_, slots_, herm_, syms_] := <|"Class" -> cls, "Slots" -> slots, "Hermitian" -> herm, "Syms" -> syms|>;
$FlavorClasses = {"psi2H3", "psi2XH", "psi2H2D", "LLLL", "RRRR", "LLRR", "LRRL", "LRLR"};
$FlavorOperators = Association[
   CeH -> flavorOp["psi2H3", flavorBil["l", "e"], False, {}],
   CuH -> flavorOp["psi2H3", flavorBil["q", "u"], False, {}],
   CdH -> flavorOp["psi2H3", flavorBil["q", "d"], False, {}],
   (# -> flavorOp["psi2XH", flavorBil["l", "e"], False, {}]) & /@ {CeW, CeB},
   (# -> flavorOp["psi2XH", flavorBil["q", "u"], False, {}]) & /@ {CuG, CuW, CuB},
   (# -> flavorOp["psi2XH", flavorBil["q", "d"], False, {}]) & /@ {CdG, CdW, CdB},
   (# -> flavorOp["psi2H2D", flavorBil["l", "l"], True, {}]) & /@ {CHl1, CHl3},
   CHe -> flavorOp["psi2H2D", flavorBil["e", "e"], True, {}],
   (# -> flavorOp["psi2H2D", flavorBil["q", "q"], True, {}]) & /@ {CHq1, CHq3},
   CHu -> flavorOp["psi2H2D", flavorBil["u", "u"], True, {}],
   CHd -> flavorOp["psi2H2D", flavorBil["d", "d"], True, {}],
   CHud -> flavorOp["psi2H2D", flavorBil["u", "d"], False, {}],
   Cll -> flavorOp["LLLL", flavorFour["l", "l", "l", "l"], True, {$flavorSwap}],
   (# -> flavorOp["LLLL", flavorFour["q", "q", "q", "q"], True, {$flavorSwap}]) & /@ {Cqq1, Cqq3},
   (# -> flavorOp["LLLL", flavorFour["l", "l", "q", "q"], True, {}]) & /@ {Clq1, Clq3},
   Cee -> flavorOp["RRRR", flavorFour["e", "e", "e", "e"], True, {$flavorSwap, $flavorFierz}],
   Cuu -> flavorOp["RRRR", flavorFour["u", "u", "u", "u"], True, {$flavorSwap}],
   Cdd -> flavorOp["RRRR", flavorFour["d", "d", "d", "d"], True, {$flavorSwap}],
   Ceu -> flavorOp["RRRR", flavorFour["e", "e", "u", "u"], True, {}],
   Ced -> flavorOp["RRRR", flavorFour["e", "e", "d", "d"], True, {}],
   (# -> flavorOp["RRRR", flavorFour["u", "u", "d", "d"], True, {}]) & /@ {Cud1, Cud8},
   Cle -> flavorOp["LLRR", flavorFour["l", "l", "e", "e"], True, {}],
   Clu -> flavorOp["LLRR", flavorFour["l", "l", "u", "u"], True, {}],
   Cld -> flavorOp["LLRR", flavorFour["l", "l", "d", "d"], True, {}],
   Cqe -> flavorOp["LLRR", flavorFour["q", "q", "e", "e"], True, {}],
   (# -> flavorOp["LLRR", flavorFour["q", "q", "u", "u"], True, {}]) & /@ {Cqu1, Cqu8},
   (# -> flavorOp["LLRR", flavorFour["q", "q", "d", "d"], True, {}]) & /@ {Cqd1, Cqd8},
   Cledq -> flavorOp["LRRL", flavorFour["l", "e", "d", "q"], False, {}],
   (# -> flavorOp["LRLR", flavorFour["q", "u", "q", "d"], False, {}]) & /@ {Cquqd1, Cquqd8},
   (# -> flavorOp["LRLR", flavorFour["l", "e", "q", "u"], False, {}]) & /@ {Clequ1, Clequ3}];
(* coefficients without a flavor index: the CP-even ones pass through, the CP-odd ones are set to zero *)
$FlavorBosonicEven = {CG, CW, CH, CHbox, CHD, CHG, CHW, CHB, CHWB};
$FlavorBosonicOdd = {CGtilde, CWtilde, CHGtilde, CHWtilde, CHBtilde, CHWtildeB};

(* ---------- presets ---------- *)
$FlavorPresets = <|
   "U3^5" :> Module[{f}, Table[FlavorU[f, {1, 2, 3}], {f, $FlavorFields}]],
   "U2^5" :> Module[{f}, Table[FlavorU[f, {1, 2}], {f, $FlavorFields}]],
   "U2^2xU3^3" :> {FlavorU["q", {1, 2}], FlavorU["u", {1, 2}], FlavorU["d", {1, 2, 3}], FlavorU["l", {1, 2, 3}], FlavorU["e", {1, 2, 3}]},
   "MFPcore" :> Join[{FlavorU["q", {1, 2}], FlavorU1[{{"q", 3} -> 1, {"u", 3} -> 1}]}, FlavorU["u", {#}] & /@ {1, 2},
      Flatten[Module[{f, g}, Table[FlavorU[f, {g}], {f, {"d", "l", "e"}}, {g, 3}]]]],
   "U1^14" :> Join[{FlavorU1[{{"q", 3} -> 1, {"u", 3} -> 1}]}, FlavorU["q", {#}] & /@ {1, 2}, FlavorU["u", {#}] & /@ {1, 2},
      Flatten[Module[{f, g}, Table[FlavorU[f, {g}], {f, {"d", "l", "e"}}, {g, 3}]]]],
   "None" :> {FlavorNone[]}|>;

flavorFail[fn_, msg__] := (Print["ERROR: ", fn, " -- ", msg]; Abort[]);
FlavorSymmetry[name_String] := If[KeyExistsQ[$FlavorPresets, name], $FlavorPresets[name],
   flavorFail["FlavorSymmetry", "unknown preset \"", name, "\" (did you mean \"",
     First[Nearest[Keys[$FlavorPresets], name, DistanceFunction -> (EditDistance[ToLowerCase[#1], ToLowerCase[#2]] &)]],
     "\"?). Presets: ", StringRiffle[Keys[$FlavorPresets], ", "], "."]];
FlavorSymmetry[x___] := flavorFail["FlavorSymmetry", "expected the name of a preset (a string), got ", ToString[{x}, InputForm], "."];

(* ---------- the symmetry in normal form: multiplets {fields, gens} and charge associations ---------- *)
flavorFlavourQ[f_, g_] := MemberQ[$FlavorFields, f] && MemberQ[{1, 2, 3}, g];
flavorNormalise[fn_, sym_] := Module[{fac, blocks = {}, u1s = {}, fields, gens, ch, seen, b, f, g, q, x},
   fac = Which[StringQ[sym], FlavorSymmetry[sym], ListQ[sym], sym, True,
     flavorFail[fn, "the symmetry must be a list of factors or the name of a preset, got ", ToString[sym, InputForm], "."]];
   If[fac === {}, flavorFail[fn, "an empty list of factors is no symmetry. For the full basis use the preset \"None\"."]];
   If[MemberQ[fac, FlavorNone[]],
     If[fac =!= {FlavorNone[]}, flavorFail[fn, "FlavorNone[] must stand alone."]];
     Return[<|"Factors" -> fac, "Blocks" -> {}, "U1" -> {}|>, Module]];
   Do[Switch[x,
      (FlavorU | FlavorSU)[_, _List],
        fields = Flatten[{x[[1]]}]; gens = x[[2]];
        If[fields === {} || ! AllTrue[fields, MemberQ[$FlavorFields, #] &],
          flavorFail[fn, "unknown field in ", ToString[x, InputForm], ". Fields: ", ToString[$FlavorFields, InputForm], "."]];
        If[! DuplicateFreeQ[fields], flavorFail[fn, "a field is listed twice in ", ToString[x, InputForm], "."]];
        If[gens === {} || ! AllTrue[gens, MemberQ[{1, 2, 3}, #] &] || ! DuplicateFreeQ[gens],
          flavorFail[fn, "the generations of ", ToString[x, InputForm], " must be distinct numbers out of 1, 2, 3."]];
        gens = Sort[gens];
        If[Head[x] === FlavorSU && Length[gens] == 1,
          flavorFail[fn, ToString[x, InputForm], ": there is no SU(1). The phase of one flavor is FlavorU[field, {gen}]."]];
        If[Head[x] === FlavorU, AppendTo[u1s, Association[Flatten[Table[{f, g} -> 1, {f, fields}, {g, gens}]]]]];
        If[Length[gens] > 1, AppendTo[blocks, {fields, gens}]],
      FlavorU1[_List],
        ch = x[[1]];
        If[ch === {} || ! MatchQ[ch, {({_String, _Integer} -> _) ..}] || ! AllTrue[ch, flavorFlavourQ @@ #[[1]] &],
          flavorFail[fn, ToString[x, InputForm], ": the charges must be rules {field, generation} -> charge."]];
        If[! DuplicateFreeQ[ch[[All, 1]]], flavorFail[fn, ToString[x, InputForm], ": a flavor has two charges."]];
        If[! AllTrue[ch[[All, 2]], MatchQ[#, _Integer | _Rational] &],
          flavorFail[fn, ToString[x, InputForm], ": charges must be exact numbers (integers or rationals); the neutrality of an operator is tested exactly."]];
        AppendTo[u1s, Association[ch]],
      _, flavorFail[fn, "not a factor: ", ToString[x, InputForm], ". Factors are FlavorU[field, gens], FlavorSU[field, gens], FlavorU1[charges]."]], {x, fac}];
   (* two multiplets must not share a flavor *)
   seen = Flatten[Table[{f, g}, {b, blocks}, {f, b[[1]]}, {g, b[[2]]}], 2];
   If[! DuplicateFreeQ[seen], flavorFail[fn, "two multiplets share the flavor(s) ", ToString[Select[Tally[seen], #[[2]] > 1 &][[All, 1]], InputForm], "."]];
   (* a charge must be the same on all generations of a multiplet (per field) *)
   Do[If[Length[Union[Table[Lookup[q, Key[{f, g}], 0], {g, b[[2]]}]]] > 1,
      flavorFail[fn, "a U(1) has different charges within the multiplet ", ToString[{f, b[[2]]}, InputForm], ": the generators would not commute."]],
     {b, blocks}, {f, b[[1]]}, {q, u1s}];
   <|"Factors" -> fac, "Blocks" -> blocks, "U1" -> u1s|>];

(* ---------- tensors ---------- *)
flavorOrbit[t_, perms_] := Module[{seen = {t}, todo = {t}, c, d, p},
   While[todo =!= {}, c = First[todo]; todo = Rest[todo];
     Do[d = Transpose[c, p]; If[! MemberQ[seen, d], AppendTo[seen, d]; AppendTo[todo, d]], {p, perms}]];
   seen];
flavorConjPerm[n_] := If[n == 2, {2, 1}, {2, 1, 4, 3}];
flavorBlockOf[blocks_, f_, g_] := Module[{p = FirstPosition[blocks, b_ /; MemberQ[b[[1]], f] && MemberQ[b[[2]], g], None, {1}, Heads -> False]},
   If[p === None, None, p[[1]]]];
(* all ways of joining the slots of one multiplet in pairs; each pair {i, j, kind}, i < j *)
flavorMatchings[{}] := {{}};
flavorMatchings[sl_List] := Flatten[Module[{k}, Table[Prepend[#, {sl[[1]], sl[[k]]}] & /@ flavorMatchings[Delete[Rest[sl], k - 1]], {k, 2, Length[sl]}]], 1];
flavorLetters = <|2 -> {"i", "j", "k", "l"}, 3 -> {"p", "r", "s", "t"}|>;

(* candidates of one operator: {name data, tensor}, by contraction (route A) *)
flavorCandidates[head_, spec_] := Module[{op = $FlavorOperators[head], slots, n, blocks = spec["Blocks"], u1s = spec["U1"], choices, out = {}, assign, g, s},
   slots = op["Slots"]; n = Length[slots];
   choices = Table[DeleteDuplicates[Table[With[{b = flavorBlockOf[blocks, s[[1]], g]}, If[b === None, g, "B"[b]]], {g, 3}]], {s, slots}];
   Do[Module[{neutral, bs, ms, g, k, m},
      neutral = AllTrue[u1s, Function[q, Total[Table[
            With[{g = If[IntegerQ[assign[[k]]], assign[[k]], blocks[[assign[[k, 1]], 2, 1]]]},
             If[slots[[k, 2]], -1, 1] Lookup[q, Key[{slots[[k, 1]], g}], 0]], {k, n}]] == 0]];
      If[neutral,
        bs = GatherBy[Select[Range[n], ! IntegerQ[assign[[#]]] &], assign[[#]] &];   (* slots per multiplet *)
        ms = If[bs === {}, {{}}, Flatten[#, 1] & /@ Tuples[Table[
              Select[flavorMatchings[g], AllTrue[#, Function[pr,
                    slots[[pr[[1]], 2]] =!= slots[[pr[[2]], 2]] || Length[blocks[[assign[[pr[[1]], 1]], 2]]] == 2]] &], {g, bs}]]];
        Do[AppendTo[out, flavorMakeCandidate[head, slots, blocks, assign, m]], {m, ms}]]],
     {assign, Tuples[choices]}];
   out];
(* one candidate: positions, pairs {i, j, "d" | "e"} -> <|"Name", "Key", "Tensor"|> *)
flavorMakeCandidate[head_, slots_, blocks_, assign_, pairs_] := Module[{n = Length[slots], kind, lab, cnt = <|2 -> 0, 3 -> 0|>, eps = {}, str, t, gensOf, name, key, k},
   kind[pr_] := If[slots[[pr[[1]], 2]] =!= slots[[pr[[2]], 2]], "d", "e"];
   gensOf[k_] := blocks[[assign[[k, 1]], 2]];
   lab = ConstantArray[None, n];
   Do[If[IntegerQ[assign[[k]]], lab[[k]] = ToString[assign[[k]]],
      If[lab[[k]] === None, Module[{pr = SelectFirst[pairs, MemberQ[#, k] &], m = Length[gensOf[k]], other},
         other = First[DeleteCases[pr, k]];
         cnt[m]++; lab[[k]] = flavorLetters[m][[cnt[m]]];
         If[kind[pr] === "d", lab[[other]] = lab[[k]],
           cnt[m]++; lab[[other]] = flavorLetters[m][[cnt[m]]]; AppendTo[eps, "[" <> lab[[k]] <> lab[[other]] <> "]"]]]]], {k, n}];
   str = StringJoin[lab] <> If[eps === {}, "", "|" <> StringJoin[eps]];
   (* a definition of the head by a pattern (CHq1[s_String] := 0.01) would make the name a number here, and the memo
      would keep it for the session; an integer name is checked by Maeli's check of the coefficients before *)
   If[!AllTrue[assign, IntegerQ] && With[{h = head, s0 = str}, flavorChangedQ[h[s0]]],
     With[{h = head, s0 = str}, flavorFail["FlavorInvariants", "the flavor parameter ", flavorHeldName[h[s0]],
       " has a value in this session (", flavorHeldName[h[s0]], " = ", ToString[h[s0], InputForm], "). Clear it (Clear[",
       SymbolName[h], "] for a definition by a pattern) and call again."]]];
   name = If[AllTrue[assign, IntegerQ], head @@ assign, head[str]];
   (* ordering: delta-only names before antisymmetric ones; letters before digits; then alphabetical *)
   key = {Length[eps], Table[If[IntegerQ[assign[[k]]], {1, assign[[k]]}, {0, lab[[k]]}], {k, n}]};
   t = Array[Function[Null, Module[{a = {##}, k, pr},
        Product[If[IntegerQ[assign[[k]]], Boole[a[[k]] == assign[[k]]], 1], {k, n}] *
         Product[With[{i = pr[[1]], j = pr[[2]], gs = gensOf[pr[[1]]]},
           If[kind[pr] === "d", Boole[a[[i]] == a[[j]] && MemberQ[gs, a[[i]]]],
            Which[{a[[i]], a[[j]]} === gs, 1, {a[[i]], a[[j]]} === Reverse[gs], -1, True, 0]]], {pr, pairs}]]], ConstantArray[3, n]];
   <|"Name" -> name, "Key" -> key, "Tensor" -> t|>];

(* route B: the dimension of the invariant space of one operator, CP-even and CP-odd, by exact linear algebra *)
flavorGenerators[spec_] := Module[{zero = ConstantArray[0, {3, 3}], e, gs = {}, b, f, g, i, j, m, q},
   e[a_, b_] := Normal[SparseArray[{{a, b} -> 1}, {3, 3}]];
   Do[With[{fs = b[[1]], g = b[[2]]},
      Do[AppendTo[gs, Association[Table[f -> If[MemberQ[fs, f], m, zero], {f, $FlavorFields}]]],
       {m, Join[Flatten[Table[{e[g[[i]], g[[j]]] + e[g[[j]], g[[i]]], I (e[g[[i]], g[[j]]] - e[g[[j]], g[[i]]])}, {i, Length[g]}, {j, i + 1, Length[g]}], 2],
          Table[e[g[[1]], g[[1]]] - e[g[[i]], g[[i]]], {i, 2, Length[g]}]]}]], {b, spec["Blocks"]}];
   Do[AppendTo[gs, Association[Table[f -> DiagonalMatrix[Table[Lookup[q, Key[{f, g}], 0], {g, 3}]], {f, $FlavorFields}]]], {q, spec["U1"]}];
   gs];
(* the matrix M of one generator on the flattened tensor: (M C)_a' = sum over slots of the varied index *)
$flavorGMCache = <||>;   (* filled and emptied within one call of FlavorInvariants *)
flavorGenMatrix[slots_, gen_] := Lookup[$flavorGMCache, Key[{slots, gen}], $flavorGMCache[{slots, gen}] = flavorGenMatrixRaw[slots, gen]];
flavorGenMatrixRaw[slots_, gen_] := Module[{n = Length[slots], idx, pos, m, ap, b, k},
   idx = Tuples[Range[3], n]; pos = AssociationThread[idx, Range[Length[idx]]];
   m = ConstantArray[0, {Length[idx], Length[idx]}];
   Do[With[{T = gen[slots[[k, 1]]]}, Do[
       With[{v = If[slots[[k, 2]], -T[[ap[[k]], b]], T[[b, ap[[k]]]]]},
        If[v =!= 0, m[[pos[ap], pos[ReplacePart[ap, k -> b]]]] += v]], {ap, idx}, {b, 3}]], {k, n}];
   m];
flavorPermMatrix[n_, perm_] := Module[{idx = Tuples[Range[3], n], pos},
   pos = AssociationThread[idx, Range[Length[idx]]];
   (* (P C)_a = Transpose[C, perm]_a *)
   With[{t = Transpose[ArrayReshape[Range[Length[idx]], ConstantArray[3, n]], perm]},
    SparseArray[Thread[Transpose[{Range[Length[idx]], Flatten[t]}] -> 1], {Length[idx], Length[idx]}]]];
flavorRouteB[head_, gens_] := With[{op = $FlavorOperators[head]},
   Lookup[$flavorGMCache, Key[{"B", op["Slots"], op["Hermitian"], op["Syms"]}],
    $flavorGMCache[{"B", op["Slots"], op["Hermitian"], op["Syms"]}] = flavorRouteBRaw[head, gens]]];
flavorRouteBRaw[head_, gens_] := Module[{op = $FlavorOperators[head], n, dim, rows, id, cp, gm, count},
   n = Length[op["Slots"]]; dim = 3^n; id = IdentityMatrix[dim];
   gm = flavorGenMatrix[op["Slots"], #] & /@ gens;
   rows = Join[Flatten[{Re[#], Im[#]} & /@ gm, 2], Flatten[Normal[id - flavorPermMatrix[n, #]] & /@ op["Syms"], 1]];
   cp = Normal[flavorPermMatrix[n, flavorConjPerm[n]]];
   count[extra_] := dim - If[Join[rows, extra] === {}, 0, MatrixRank[Join[rows, extra]]];
   If[op["Hermitian"], {count[id - cp], count[id + cp]}, {count[{}], count[{}]}]];
(* is the tensor t left unchanged by every generator? *)
flavorInvariantTensorQ[head_, gens_, t_] := With[{v = Flatten[t]}, AllTrue[gens, AllTrue[flavorGenMatrix[$FlavorOperators[head]["Slots"], #] . v, # === 0 &] &]];

(* an independent set of tensors, in the order given: {kept positions} *)
flavorIndependent[ts_List] := Module[{keep = {}, rows = {}, r = 0, k},
   Do[With[{try = Append[rows, Flatten[ts[[k]]]]}, If[MatrixRank[try] > r, r++; rows = try; AppendTo[keep, k]]], {k, Length[ts]}];
   keep];

(* ---------- the invariants of one operator ---------- *)
flavorOperatorInvariants[head_, spec_, gens_] := Module[{op = $FlavorOperators[head], n, cands, cp, ev, od, keepE, keepO, dimB, zeroQ, c},
   n = Length[op["Slots"]]; cp = flavorConjPerm[n];
   zeroQ[t_] := AllTrue[Flatten[t], # === 0 &];
   cands = SortBy[flavorCandidates[head, spec], #["Key"] &];
   (* S = the sum of the distinct tensors related by the identities; even = S (+ conjugate), odd = S - conjugate *)
   cands = Table[Module[{s = Total[flavorOrbit[c["Tensor"], op["Syms"]]], sc},
       sc = Transpose[s, cp];
       Join[c, <|"Even" -> If[! op["Hermitian"] || s === sc, s, s + sc], "Odd" -> If[op["Hermitian"], s - sc, s]|>]], {c, cands}];
   ev = Select[cands, ! zeroQ[#["Even"]] &]; od = Select[cands, ! zeroQ[#["Odd"]] &];
   keepE = ev[[flavorIndependent[#["Even"] & /@ ev]]]; keepO = od[[flavorIndependent[#["Odd"] & /@ od]]];
   dimB = flavorRouteB[head, gens];
   If[{Length[keepE], Length[keepO]} =!= dimB || ! AllTrue[keepE, flavorInvariantTensorQ[head, gens, #["Even"]] &],
     flavorFail["FlavorInvariants", "internal check failed for ", head, ": the contractions give ", {Length[keepE], Length[keepO]},
       " CP-even / CP-odd invariants, the invariance conditions ", dimB, ". Please report this symmetry."]];
   <|"Even" -> keepE, "Odd" -> keepO|>];

(* ---------- public: FlavorInvariants ---------- *)
flavorDescribe[head_, c_] := Module[{op = $FlavorOperators[head], nm = c["Name"], pat},
   pat = If[StringQ[First[nm, None]], First[nm], None];
   <|"Operator" -> SymbolName[head] <> " " <> StringJoin[If[#[[2]], "(" <> #[[1]] <> "bar", " " <> #[[1]] <> ")"] & /@ op["Slots"]],
     "Class" -> op["Class"],
     "Pattern" -> If[pat === None, "one component, indices " <> ToString[List @@ nm],
       "positions \"" <> First[StringSplit[pat, "|"]] <> "\": a repeated letter is a Kronecker delta over its multiplet" <>
        If[StringContainsQ[pat, "|"], "; antisymmetric pairs " <> Last[StringSplit[pat, "|"]], ""]]|>];
$flavorMemo = <||>;
(* a parameter (CHq1["ii"] = 0.01) or a coefficient with a value would be generated as that value, and the
   result kept in $flavorMemo for the rest of the session: the check of Maeli
   (assignedCoefficientsCheck, code/Functions.m) before anything is generated or read from the memo *)
flavorAssignedCheck[fn_String] := If[DownValues[assignedCoefficientsCheck] =!= {}, assignedCoefficientsCheck[fn]];
(* a name that evaluates to something else (held test, as heldChangedQ of code/Functions.m, which may load later) *)
SetAttributes[{flavorChangedQ, flavorHeldName}, HoldAll];
flavorChangedQ[x_] := Hold[x] =!= (Hold @@ {x});
flavorHeldName[x_] := ToString[Unevaluated[x], InputForm];
(* the parameters of a memo entry, read held: one of them with a value since it was generated is an ERROR *)
flavorMemoCheck[fn_String, key_] := With[{bad = Cases[Extract[$flavorMemo[key], Key["Parameters"], Hold],
      x_ /; flavorChangedQ[x] :> flavorHeldName[x] <> " = " <> ToString[x, InputForm], {2}]},
  If[bad =!= {}, flavorFail[fn, "flavor parameter(s) have a value in this session: ", StringRiffle[bad, ", "],
    ". Clear them (Clear[name] for a definition by a pattern, or name[\"ii\"] =.) and call again."]]];
FlavorInvariants[sym_] := Module[{spec = flavorNormalise["FlavorInvariants", sym], gens, per, params, odd, counts, comps, none, c, cl, h},
   flavorAssignedCheck["FlavorInvariants"];
   If[KeyExistsQ[$flavorMemo, spec["Factors"]], flavorMemoCheck["FlavorInvariants", spec["Factors"]];
     Return[$flavorMemo[spec["Factors"]], Module]];
   gens = flavorGenerators[spec];
   per = Block[{$flavorGMCache = <||>}, Association[Table[h -> flavorOperatorInvariants[h, spec, gens], {h, Keys[$FlavorOperators]}]]];
   params = Flatten[Table[#["Name"] & /@ per[h]["Even"], {h, Keys[per]}]];
   odd = Join[Flatten[Table[("Im" <> ToString[#["Name"], InputForm]) & /@ per[h]["Odd"], {h, Keys[per]}]], ToString /@ $FlavorBosonicOdd];
   counts = Association[Table[cl -> {Total[Length[per[#]["Even"]] & /@ Select[Keys[per], $FlavorOperators[#]["Class"] === cl &]],
        Total[Length[per[#]["Odd"]] & /@ Select[Keys[per], $FlavorOperators[#]["Class"] === cl &]]}, {cl, $FlavorClasses}]];
   counts = Join[counts, <|"Bosonic" -> {Length[$FlavorBosonicEven], Length[$FlavorBosonicOdd]}|>];
   counts["Total"] = Total[Values[counts]];
   $flavorMemo[spec["Factors"]] = <|"Factors" -> spec["Factors"], "Parameters" -> params, "CPOdd" -> odd, "Counts" -> counts,
     "Bosonic" -> $FlavorBosonicEven,
     "Description" -> Association[Flatten[Table[c["Name"] -> flavorDescribe[h, c], {h, Keys[per]}, {c, per[h]["Even"]}]]],
     "Tensors" -> Association[Flatten[Table[c["Name"] -> c["Even"], {h, Keys[per]}, {c, per[h]["Even"]}]]],
     "Components" :> flavorComponents[spec["Factors"]]|>];
FlavorInvariants[x___] := flavorFail["FlavorInvariants", "expected one argument, a list of factors or the name of a preset; got ", Length[{x}], " arguments."];
(* per parameter, the independent components it feeds with their weights (made on demand) *)
flavorComponents[factors_] := Module[{inv = $flavorMemo[factors], none = FlavorInvariants["None"]["Parameters"], c, p},
   Association[Table[p -> Select[Table[c -> Extract[inv["Tensors"][p], {List @@ c}][[1]], {c, Select[none, Head[#] === Head[p] &]}], #[[2]] =!= 0 &],
     {p, inv["Parameters"]}]]];

(* ---------- public: FlavorRules ---------- *)
(* coefficients are matched by NAME: they may live in another context than this file's symbols *)
$flavorOpByName := $flavorOpByName = AssociationThread[SymbolName /@ Keys[$FlavorOperators] -> Keys[$FlavorOperators]];
flavorComponentQ[c_] := MatchQ[c, (h_Symbol)[idx__Integer] /; KeyExistsQ[$FlavorOperators, h] &&
     Length[{idx}] === Length[$FlavorOperators[h]["Slots"]] && AllTrue[{idx}, 1 <= # <= 3 &]];
FlavorRules[sym_] := FlavorRules[sym, Join[FlavorInvariants["None"]["Parameters"], $FlavorBosonicOdd]];
(* The components are recognized by NAME, as in ImposeFlavorSymmetry: a coefficient written with a
   symbol of another context (Other`CHq1[1, 1], a likelihood built before DsixTools was loaded)
   gets its rule, with the parameters on that same symbol. One name on symbols of two contexts in
   one call is an ERROR. *)
FlavorRules[sym_, comps_List] := Module[{inv = FlavorInvariants[sym], byHead, oddNames = SymbolName /@ $FlavorBosonicOdd, g, clash, c, p,
    notComp},
   byHead = GroupBy[inv["Parameters"], Head];
   clash = flavorNameClash[comps];
   If[clash =!= {}, flavorFail["FlavorRules", "one coefficient name on symbols of different contexts: ", flavorClashText[clash], "."]];
   (* an operator with indices that is no component of it (CHq1[1, 4], CHq1[], CHq1[1, "2"]), or indices on an operator
      without flavor (CHD[1]), or a string that names no parameter (CHq1["ij"]): the ERROR of ImposeFlavorSymmetry
      (not left out of the rules silently). A parameter name, CHq1["ii"], gets no rule *)
   notComp = Select[comps, MatchQ[#, (h_Symbol)[___] /; (KeyExistsQ[$flavorOpByName, SymbolName[h]] ||
         MemberQ[SymbolName /@ Join[$FlavorBosonicEven, $FlavorBosonicOdd], SymbolName[h]])] &&
      !flavorInvariantQ[#] &&
      !(MatchQ[#, (h_Symbol)[__Integer] /; KeyExistsQ[$flavorOpByName, SymbolName[h]]] &&
        flavorComponentQ[$flavorOpByName[SymbolName[Head[#]]] @@ #]) &];
   If[notComp =!= {}, flavorFail["FlavorRules", ToString[notComp, InputForm], ": not components of their operators (number of ",
      "indices, a generation outside 1 to 3, an index that is not an integer, a string that names no parameter, or indices on an ",
      "operator without flavor)."]];
   DeleteCases[Table[Which[
       Head[c] === Symbol && MemberQ[oddNames, SymbolName[c]], c -> 0,
       MatchQ[c, (h_Symbol)[__Integer] /; KeyExistsQ[$flavorOpByName, SymbolName[h]]] && flavorComponentQ[(g = $flavorOpByName[SymbolName[Head[c]]]) @@ c],
         c -> (Total[Table[p Extract[inv["Tensors"][p], {List @@ c}][[1]], {p, Lookup[byHead, g, {}]}]] /. g -> Head[c]),
       True, Nothing], {c, comps}], Nothing]];
FlavorRules[x___] := flavorFail["FlavorRules", "expected (symmetry) or (symmetry, list of components)."];

(* ============================================================
   ImposeFlavorSymmetry[lik, sym] -- a built likelihood in the invariant
   parameters. The map of FlavorRules is applied to the likelihood's arrays as a change of
   coordinates (arraysProject, code/Functions.m): every coefficient coordinate becomes its
   combination of parameters, or 0 when the symmetry or CP conservation forbids it; the SM input
   shifts, the CP-even coefficients without a flavor index and other symbols stay. The
   coordinates of the result are the parameters it depends on. The factors are stamped on
   lik["Options"]["FlavorSymmetry"] (and on every input of a merge), so that a replay
   (BuildPullTable[lik, ...]) rebuilds the original likelihood and imposes the symmetry again.

   With running: the symmetry is imposed on the coefficients at "HiScale". With a running
   function of your own ("RGEFunc") the result is right only if it returned COMPLETE rows (no
   coefficient at the high scale left out): Maeli cannot check that (one NOTE). Maeli's own
   running ("HiScale" without "RGEFunc") always gives complete rows.
   ============================================================ *)


(* flavorCoordinateRules[fn, sym, coords] -> <|"Rules" -> {coordinate -> combination of parameters
   (with the coordinate's own head), ...}, "Zero" -> the coordinates sent to 0|>. A coordinate that
   is its own parameter (one component, CP-even) has no rule. ERRORs: an indexed coefficient that
   is no component of its operator; a parameter name that is not one of this symmetry; one
   operator name on symbols of two contexts. *)
flavorCoordinateRules[fn_, sym_, coords_List] := Module[
   {inv = FlavorInvariants[sym], pkeys, rules = {}, zero = {}, alien = {}, notComp = {}, g, r, clash, oddNames = SymbolName /@ $FlavorBosonicOdd, c, ra},
   pkeys = {SymbolName[Head[#]], List @@ #} & /@ inv["Parameters"];
   clash = flavorNameClash[coords];
   If[clash =!= {}, flavorFail[fn, "one coefficient name on symbols of different contexts: ",
      flavorClashText[clash], ". Build the likelihood with one set of symbols."]];
   (* one call of FlavorRules for every component: one call per coordinate would run FlavorInvariants and
      the check of assigned symbols each time (18 s for a likelihood of 912 coordinates) *)
   ra = Association[FlavorRules[sym, Select[coords, MatchQ[#, (h_Symbol)[__Integer] /; KeyExistsQ[$flavorOpByName, SymbolName[h]]] &&
      flavorComponentQ[$flavorOpByName[SymbolName[Head[#]]] @@ #] &]]];
   Do[Which[
      Head[c] === Symbol && MemberQ[oddNames, SymbolName[c]], AppendTo[rules, c -> 0]; AppendTo[zero, c],
      MatchQ[c, (h_Symbol)[__Integer] /; KeyExistsQ[$flavorOpByName, SymbolName[h]]],
        g = $flavorOpByName[SymbolName[Head[c]]];
        If[! flavorComponentQ[g @@ c], AppendTo[notComp, c],
          r = ra[c];
          If[r === 0, AppendTo[zero, c]];
          If[r =!= c, AppendTo[rules, c -> r]]],
      flavorInvariantQ[c], If[! MemberQ[pkeys, {SymbolName[Head[c]], List @@ c}], AppendTo[alien, c]],
      True, Null], {c, coords}];
   If[notComp =!= {}, flavorFail[fn, ToString[notComp, InputForm], ": not components of their operators (number of indices, or a generation outside 1 to 3)."]];
   If[alien =!= {}, flavorFail[fn, "the flavor parameter(s) ", ToString[alien, InputForm],
      " are not parameters of this symmetry (FlavorInvariants[sym][\"Parameters\"]). A name is relative to its symmetry."]];
   <|"Rules" -> rules, "Zero" -> zero|>];

(* the arrays of a likelihood under the symmetry (also called by the replay in code/Functions.m) *)
flavorProjectArrays[fn_, arr_Association, sym_] := arraysProject[fn, arr, flavorCoordinateRules[fn, sym, arr["Variables"]]["Rules"]];

(* priors: none on a coefficient that the symmetry ties to a parameter or forbids *)
flavorPriorCheck[fn_, sym_, syms_List] := With[{tied = Keys[flavorCoordinateRules[fn, sym, DeleteDuplicates[syms]]["Rules"]]},
   If[tied =!= {}, flavorFail[fn, "a prior on ", ToString[tied, InputForm],
      ": the flavor symmetry ties these coefficients to its parameters or forbids them, and a prior would bring them back as coordinates of their own. ",
      "Put the prior on a parameter of the symmetry (FlavorInvariants[sym][\"Parameters\"]), after imposing it."]]];

(* The stamp is the list of factors in a fixed order (the factors sorted, the generations of each
   and the charges of each FlavorU1 sorted, a single field as a string), so that one symmetry
   written in two orders is one stamp. Nothing else is identified: the same
   group written with other factors (charges times two, FlavorU against FlavorSU and FlavorU1) is
   another stamp, and MergeLikelihoods refuses the pair. *)
flavorCanonical[fac_List] := Sort[Replace[fac, {
     (h : FlavorU | FlavorSU)[f_, g_List] :> h[With[{fs = Sort[Flatten[{f}]]}, If[Length[fs] === 1, First[fs], fs]], Sort[g]],
     FlavorU1[ch_List] :> FlavorU1[SortBy[ch, First]]}, {1}]];
(* the stamp, on the options and on the options of every input of a merge *)
flavorStampOptions[o_, fac_] := With[{mi = Lookup[o, "MergeInputs", {}]},
   <|o, "FlavorSymmetry" -> fac, If[ListQ[mi] && mi =!= {}, "MergeInputs" -> (<|#, "Options" -> flavorStampOptions[#["Options"], fac]|> & /@ mi), {}]|>];
flavorRunningQ[o_] := With[{mi = Lookup[o, "MergeInputs", {}]},
   If[ListQ[mi] && mi =!= {}, AnyTrue[mi, flavorRunningQ[#["Options"]] &],
     Lookup[o, "RGEFunc", None] =!= None && Lookup[o, "HiScale", None] =!= None && ! TrueQ[Lookup[o, "BypassRGE", False]]]];

flavorRestrictedQ[o_] := With[{mi = Lookup[o, "MergeInputs", {}]},
   Replace[Lookup[o, "Coefficients", All], _Missing -> All] =!= All || (ListQ[mi] && AnyTrue[mi, flavorRestrictedQ[#["Options"]] &])];

ImposeFlavorSymmetry[LikelihoodObject[a_Association], sym_] := ImposeFlavorSymmetry[a, sym];
$flavorDeferSymbolic = False;
ImposeFlavorSymmetry[lik_Association, sym_] := Module[
   {fn = "ImposeFlavorSymmetry", fac, opts, arr, info, newArr, pa, newPa, src, symOpt, symbolicOn, bound, chi2, pulls},
   flavorAssignedCheck[fn];
   fac = flavorCanonical[flavorNormalise[fn, sym]["Factors"]];
   opts = Lookup[lik, "Options", <||>];
   (* a model likelihood: the symmetry is given at the build *)
   If[Replace[Lookup[opts, "Model", None], _Missing -> None] =!= None,
      flavorFail[fn, "this likelihood is a function of the parameters of a model (\"Model\"): a flavor symmetry is given ",
        "when it is built, \"FlavorSymmetry\" together with \"Model\" (the left-hand sides then parameters of the symmetry)."]];
   If[flavorStamp[opts] =!= None, flavorFail[fn, "this likelihood already carries a flavor symmetry, ", ToString[flavorStamp[opts], InputForm],
      ". Impose the new symmetry on the original likelihood."]];
   (* a likelihood built with "Coefficients": the others are zero at the high scale, and a symmetry would
      tie some of them to the ones kept *)
   If[flavorRestrictedQ[opts], flavorFail[fn, "this likelihood was built with \"Coefficients\" -> a list: every other ",
      "coefficient is zero in it, so a symmetry cannot be imposed afterwards. Build it with \"FlavorSymmetry\" and ",
      "\"Coefficients\" (a list of parameters of the symmetry) together."]];
   arr = accessorArrays[fn, lik];
   flavorPriorCheck[fn, fac, First /@ arr["Priors"]];
   info = flavorCoordinateRules[fn, fac, arr["Variables"]];
   newArr = arraysProject[fn, arr, info["Rules"]];
   pa = Lookup[lik, "PullArrays", Missing["NotBuilt"]];
   newPa = If[AssociationQ[pa] && AssociationQ[pa["Source"]], <|pa, "Source" -> flavorProjectArrays[fn, pa["Source"], fac]|>, pa];
   With[{z = info["Zero"]}, If[z =!= {}, Print["NOTE: ", fn, " -- ", Length[z], " coefficient(s) set to zero (forbidden by the symmetry, or CP-odd): ",
      If[Length[z] <= 12, ToString[z, InputForm], ToString[Take[z, 12], InputForm] <> " and " <> ToString[Length[z] - 12] <>
        " more (the rules with 0 on the right in FlavorRules[sym, lik[\"Variables\"]])"], "."]]];
   If[flavorRunningQ[opts], Print["NOTE: ", fn, " -- this likelihood was built with running: the symmetry is imposed on the coefficients at ",
      "\"HiScale\", and the result is right only if the running function returned complete rows (no coefficient at the high scale left out). ",
      "Maeli cannot check that."]];
   (* the symbolic chi2 and pull table, from the new arrays, by the rule of the build; not in a build whose restriction
      to "Coefficients" follows and writes them (they would be written twice, and the NOTE that they are not written
      would be about the likelihood before the restriction) *)
   symOpt = If[TrueQ[$flavorDeferSymbolic], False, Lookup[opts, "SymbolicChi2", Automatic]];
   symbolicOn = Switch[symOpt, True, True, False, False,
     _, bound = arraysSymbolicBound[newArr];
        If[bound <= $SymbolicChi2MaxTerms, True,
          Print["NOTE: ", fn, " -- the symbolic chi2 would have up to ", bound, " terms (more than $SymbolicChi2MaxTerms = ", $SymbolicChi2MaxTerms,
            "): lik[\"Chi2\"] and lik[\"PullTable\"] are not written (Missing[\"NotBuilt\"]); the accessors and EvalPullTable work from the arrays."];
          False]];
   src = If[AssociationQ[newPa], If[newPa["Source"] === Automatic, newArr, newPa["Source"]], Missing["NotBuilt"]];
   chi2 = If[symbolicOn, arraysSymbolicChi2[newArr], Missing["NotBuilt"]];
   pulls = Which[
     symbolicOn && AssociationQ[src], arraysPullSymbolic[src, newPa["Rows"]],
     (* a likelihood with a symbolic pull table only (no "PullArrays"):
        the map is substituted into its rows *)
     ! AssociationQ[newPa] && MatchQ[Lookup[lik, "PullTable", None], {{_, _, _, _} ..}],
       With[{d = Dispatch[info["Rules"]]}, MapAt[# /. d &, lik["PullTable"], {All, 3}]],
     True, Missing["NotBuilt"]];
   LikelihoodObject @ <|lik, "Chi2" -> chi2, "PullTable" -> pulls, "Variables" -> newArr["Variables"], "Arrays" -> newArr,
     If[KeyExistsQ[lik, "PullArrays"], "PullArrays" -> newPa, {}], "Options" -> flavorStampOptions[opts, fac]|>];
ImposeFlavorSymmetry[x___] := flavorFail["ImposeFlavorSymmetry", "expected (likelihood, symmetry): a LikelihoodObject and a list of factors or the name of a preset."];
If[DownValues[maeliThreadsFor] =!= {}, maeliThreadsFor[ImposeFlavorSymmetry]];   (* the number of threads: Functions.m *)
