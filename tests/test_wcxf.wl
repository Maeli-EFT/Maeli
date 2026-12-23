(* ::Package:: *)
(* ============================================================
   tests/test_wcxf.wl -- FromWCxf and ToWCxf: the values of the Wilson coefficients in the WCxf
   convention (arXiv:1712.05298; wilson, flavio, smelli) and in Maeli's symmetric one.

   Run:  WolframKernel -script tests/test_wcxf.wl      (about a minute)
   Exit code 1 on any FAIL or an unexpected abort. Public data only. A copy without
   evolution/MaeliEvolve.wl prints SKIP and exits 0; with MAELI_REQUIRE_EVOLUTION=1 in the
   environment that is a FAIL and exit code 1.

   What is checked:
   1. the examples of the documentation, exactly; a single rule, an Association, a
      mixed point (an SM-input shift and symbols of one's own pass unchanged), complex values;
   2. the round trips ToWCxf[FromWCxf[r]] = r and FromWCxf[ToWCxf[r]] = r on a point with all 1356
      components (numbers, complex numbers, symbols), to the last bit;
   3. the factor of every component against a count written here, independently of the engine: the
      number of distinct index tuples that the permutations of the four flavor indices give, among
      the 24, that are identities of the operator, decided from its fields alone (a permutation
      keeps every field and its bar; it keeps the two bilinears, or exchanges them, or, only for four
      fields that are singlets of SU(3) and SU(2), exchanges the two unbarred fields: the Fierz
      identity); with the hermitian conjugate, these sets partition the 81 (or 9) index tuples of each
      operator, one set per component of the catalogue;
   4. the components against the WCxf basis file (smeft.warsaw.basis.json of the wcxf package in
      wilson 2.5.2): the number of components of each operator, and the names of the two operators
      whose representatives matter most, ll and ee, typed here;
   5. a likelihood at a point given in WCxf values through FromWCxf = the same likelihood at the
      point converted by hand; the limit on the mass of a heavy vector coupled to the electron and
      muon doublets, from its WCxf matching rules through FromWCxf = the limit of the symmetric rules
      written directly (and not that of the rules left unconverted);
   6. errors: a component that is not one (Cll[2, 1, 1, 2], CHq1[2, 1], a wrong number of indices, a bare Cee),
      a flavor parameter, a name given twice, a string or a number on the left, a coefficient with a
      value in the session, a wrong argument, an option; a control for each.
   ============================================================ *)
root = ParentDirectory[DirectoryName[$InputFileName]];
SetDirectory[root];
If[!FileExistsQ[FileNameJoin[{root, "evolution", "MaeliEvolve.wl"}]],
  If[Environment["MAELI_REQUIRE_EVOLUTION"] === "1",
    Print["FAIL  test_wcxf: evolution/MaeliEvolve.wl is not in this copy (MAELI_REQUIRE_EVOLUTION=1)"]; Exit[1]];
  Print["SKIP  test_wcxf: evolution/MaeliEvolve.wl is not in this copy"]; Exit[0]];
(* Maeli is loaded by a statement of its own, before the rest of this file is read. DsixTools is not loaded: the
   coefficient names of this file are Global` symbols. *)
If[CheckAbort[Block[{Print}, Get["Maeli.m"]]; False, True],
  Print["FAIL  Maeli.m did not load (an ERROR at load; Get[\"Maeli.m\"] without Block[{Print}, ...] shows it)"]; Exit[1]];
CheckAbort[
fails = 0; count = 0;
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
rel[a_, b_] := Abs[a - b]/Max[Abs[a], Abs[b], 10.^-300];

(* the 1356 components of the catalogue, as symbols of this session, and whether each is complex *)
vars = MaeliEvolveInfo[]["Variables"];
comps = ToExpression /@ DeleteDuplicates[vars[[All, 1]]];
complexQ = AssociationThread[comps -> (MemberQ[Cases[vars, {n_, "im"} :> ToExpression[n]], #] & /@ comps)];
headName[c_] := SymbolName[If[AtomQ[c], c, Head[c]]];
factor[c_] := Last[First[ToWCxf[{c -> 1}]]];   (* m of a component, as the engine gives it *)
facAll := facAll = Last /@ ToWCxf[Thread[comps -> 1]];   (* m of every component, in one call *)

(* ---------- 1. the examples ---------- *)
report["FromWCxf: Cll[1, 2, 2, 1] 0.02 -> 0.01, Cee[1, 1, 2, 2] 0.04 -> 0.01, CHl3[1, 1] 0.01 unchanged (exactly)",
  FromWCxf[{Cll[1, 2, 2, 1] -> 0.02, Cee[1, 1, 2, 2] -> 0.04, CHl3[1, 1] -> 0.01}] === {Cll[1, 2, 2, 1] -> 0.01, Cee[1, 1, 2, 2] -> 0.01, CHl3[1, 1] -> 0.01}];
report["ToWCxf: Cll[1, 2, 2, 1] 0.01 -> 0.02, Cqq1[1, 1, 3, 3] x -> 2 x",
  ToWCxf[{Cll[1, 2, 2, 1] -> 0.01, Cqq1[1, 1, 3, 3] -> x}] === {Cll[1, 2, 2, 1] -> 0.02, Cqq1[1, 1, 3, 3] -> 2 x}];
With[{r = FromWCxf[{Cll[1, 1, 2, 2] -> -g1 g2 (1000/M)^2}]},
  report["a matching relation: Cll[1, 1, 2, 2] -> -g1 g2 (1000/M)^2 becomes the same expression over 2, nothing else done",
    Length[r] === 1 && First[r[[1]]] === Cll[1, 1, 2, 2] && Last[r[[1]]] === -g1 g2 (1000/M)^2/2 && Simplify[2 Last[r[[1]]] + g1 g2 (1000/M)^2] === 0, r]];
report["a single rule gives a single rule; an Association an Association, in its order",
  FromWCxf[Cll[1, 2, 2, 1] -> 0.02] === (Cll[1, 2, 2, 1] -> 0.01) &&
  ToWCxf[<|Cee[1, 2, 2, 3] -> 1/3, CHD -> 0.1|>] === <|Cee[1, 2, 2, 3] -> 4/3, CHD -> 0.1|>];
report["a delayed rule (:>) is an ERROR, alone, in a list and in an Association",
  errQ[cap[FromWCxf[Cee[1, 1, 2, 2] :> y]], "delayed rule"] && errQ[cap[ToWCxf[{CHD -> 1, Cll[1, 2, 2, 1] :> y}]], "delayed rule"] &&
  errQ[cap[FromWCxf[<|Cll[1, 2, 2, 1] :> y|>]], "delayed rule"]];
report["a mixed point: an SM-input shift and symbols of one's own pass unchanged, in place",
  FromWCxf[{SMP["dmt"] -> 0.001, Cll[1, 1, 3, 3] -> 0.04, g1 -> 2, myScale -> 3000.}] === {SMP["dmt"] -> 0.001, Cll[1, 1, 3, 3] -> 0.02, g1 -> 2, myScale -> 3000.}];
report["complex values: divided as they are (Cee[1, 2, 1, 3]: m = 2; Clequ1[1, 1, 3, 3]: m = 1)",
  FromWCxf[{Cee[1, 2, 1, 3] -> 0.02 + 0.04 I, Clequ1[1, 1, 3, 3] -> 0.3 - 0.1 I}] === {Cee[1, 2, 1, 3] -> 0.01 + 0.02 I, Clequ1[1, 1, 3, 3] -> 0.3 - 0.1 I}];
report["empty input gives empty output", FromWCxf[{}] === {} && ToWCxf[<||>] === <||>];

(* ---------- 2. round trips on all 1356 components ---------- *)
SeedRandom[20261220];
pointN = Map[# -> If[complexQ[#], RandomReal[{-1, 1}] + I RandomReal[{-1, 1}], RandomReal[{-1, 1}]] &, comps];
pointQ = Map[# -> RandomInteger[{-50, 50}]/RandomInteger[{1, 30}] &, comps];
pointS = Table[comps[[k]] -> Symbol["s" <> ToString[k]] (1 + Symbol["t" <> ToString[k]]), {k, Length[comps]}];
report["1356 components, machine numbers: ToWCxf[FromWCxf[r]] = r and FromWCxf[ToWCxf[r]] = r to the last bit",
  BinarySerialize[ToWCxf[FromWCxf[pointN]]] === BinarySerialize[pointN] && BinarySerialize[FromWCxf[ToWCxf[pointN]]] === BinarySerialize[pointN] &&
  BinarySerialize[pointN /. (c_ -> v_) :> (c -> v (1 + $MachineEpsilon))] =!= BinarySerialize[pointN]];
report["exact rationals and symbolic expressions: both round trips exact",
  ToWCxf[FromWCxf[pointQ]] === pointQ && FromWCxf[ToWCxf[pointQ]] === pointQ && ToWCxf[FromWCxf[pointS]] === pointS && FromWCxf[ToWCxf[pointS]] === pointS];
report["the conversion is a rescaling by an exact rational: each value times ToWCxf[{c -> 1}] (1, 2 or 4)",
  With[{f = facAll}, SubsetQ[{1, 2, 4}, Union[f]] && (Last /@ ToWCxf[pointQ]) === f (Last /@ pointQ) && (Last /@ FromWCxf[pointQ]) === (Last /@ pointQ)/f]];

(* ---------- 3. the factor counted by brute force from the fields of each operator ---------- *)
(* the fields of each fermionic operator, in the order of its flavor indices: odd positions barred *)
fields = <|
  "Cll" -> {"l", "l", "l", "l"}, "Cqq1" -> {"q", "q", "q", "q"}, "Cqq3" -> {"q", "q", "q", "q"}, "Clq1" -> {"l", "l", "q", "q"},
  "Clq3" -> {"l", "l", "q", "q"}, "Cee" -> {"e", "e", "e", "e"}, "Cuu" -> {"u", "u", "u", "u"}, "Cdd" -> {"d", "d", "d", "d"},
  "Ceu" -> {"e", "e", "u", "u"}, "Ced" -> {"e", "e", "d", "d"}, "Cud1" -> {"u", "u", "d", "d"}, "Cud8" -> {"u", "u", "d", "d"},
  "Cle" -> {"l", "l", "e", "e"}, "Clu" -> {"l", "l", "u", "u"}, "Cld" -> {"l", "l", "d", "d"}, "Cqe" -> {"q", "q", "e", "e"},
  "Cqu1" -> {"q", "q", "u", "u"}, "Cqu8" -> {"q", "q", "u", "u"}, "Cqd1" -> {"q", "q", "d", "d"}, "Cqd8" -> {"q", "q", "d", "d"},
  "Cledq" -> {"l", "e", "d", "q"}, "Cquqd1" -> {"q", "u", "q", "d"}, "Cquqd8" -> {"q", "u", "q", "d"},
  "Clequ1" -> {"l", "e", "q", "u"}, "Clequ3" -> {"l", "e", "q", "u"},
  "CeH" -> {"l", "e"}, "CuH" -> {"q", "u"}, "CdH" -> {"q", "d"}, "CeW" -> {"l", "e"}, "CeB" -> {"l", "e"}, "CuG" -> {"q", "u"},
  "CuW" -> {"q", "u"}, "CuB" -> {"q", "u"}, "CdG" -> {"q", "d"}, "CdW" -> {"q", "d"}, "CdB" -> {"q", "d"},
  "CHl1" -> {"l", "l"}, "CHl3" -> {"l", "l"}, "CHe" -> {"e", "e"}, "CHq1" -> {"q", "q"}, "CHq3" -> {"q", "q"},
  "CHu" -> {"u", "u"}, "CHd" -> {"d", "d"}, "CHud" -> {"u", "d"}|>;
(* the operators whose bilinears are vector currents (barred and unbarred field of one chirality); the others are
   scalar or tensor bilinears (Cledq, Cquqd1, Cquqd8, Clequ1, Clequ3 and the 2F operators with a Higgs field
   between the fermions), whose two bilinears are never exchanged into themselves *)
vectorQ[nm_] := !MemberQ[{"Cledq", "Cquqd1", "Cquqd8", "Clequ1", "Clequ3", "CeH", "CuH", "CdH", "CeW", "CeB", "CuG", "CuW",
  "CuB", "CdG", "CdW", "CdB"}, nm];
(* the fields that are singlets of SU(3) and SU(2): only for them is the Fierz exchange of the two unbarred fields of
   two vector currents an identity of the operator *)
singletField = {"e"};
pairsOf[n_] := If[n === 4, {{1, 2}, {3, 4}}, {{1, 2}}];
(* sigma (a permutation of the positions) is an identity: it keeps every field and bar, and maps the bilinears to
   the bilinears (current swap), or, for four singlet fields in vector currents, to {{1, 4}, {3, 2}} *)
identityQ[nm_, sigma_] := Module[{f = fields[nm], n = Length[fields[nm]], img},
  img = Sort /@ Map[sigma[[#]] &, pairsOf[n], {2}];
  f[[sigma]] === f && OddQ /@ sigma === OddQ /@ Range[n] &&
    (Sort[img] === pairsOf[n] || (n === 4 && vectorQ[nm] && SubsetQ[singletField, f] && Sort[img] === {{1, 4}, {2, 3}}))];
groupOf = AssociationMap[Function[nm, Select[Permutations[Range[Length[fields[nm]]]], identityQ[nm, #] &]], Keys[fields]];
bruteM[c_] := If[AtomQ[c], 1, Length[DeleteDuplicates[Map[(List @@ c)[[#]] &, groupOf[headName[c]]]]]];
fermionic = Select[comps, !AtomQ[#] &];
report["the identities found by brute force: the current swap for the five four-fermion operators of two currents of equal " <>
  "fields, the swap and the Fierz exchange for Cee, the identity alone for every other operator",
  Select[Keys[groupOf], Length[groupOf[#]] > 1 &] === {"Cll", "Cqq1", "Cqq3", "Cee", "Cuu", "Cdd"} &&
  Length[groupOf["Cee"]] === 4 && Length[groupOf["Cll"]] === 2, Select[groupOf, Length[#] > 1 &]];
With[{eng = facAll, brute = bruteM /@ comps},
  report["the factor of each of the 1356 components = the brute-force count", eng === brute,
    Select[Transpose[{comps, eng, brute}], #[[2]] =!= #[[3]] &]];
  report["components with factor 1, 2, 4: 1236, 114, 6 (Cll, Cqq1, Cqq3, Cuu, Cdd 21 each at 2; Cee 9 at 2, 6 at 4)",
    Count[eng, 1] === 1236 && Count[eng, 2] === 114 && Count[eng, 4] === 6 &&
    AllTrue[{"Cll", "Cqq1", "Cqq3", "Cuu", "Cdd"}, Count[Pick[eng, headName /@ comps, #], 2] === 21 &] &&
    Count[Pick[eng, headName /@ comps, "Cee"], 2] === 9 && Count[Pick[eng, headName /@ comps, "Cee"], 4] === 6,
    Tally[eng]]];
(* the hermitian conjugate within a current operator of equal fields: (p, r, s, t) -> (r, p, t, s) *)
conjOf[nm_] := If[vectorQ[nm] && fields[nm][[1]] === fields[nm][[2]] && (Length[fields[nm]] === 2 || fields[nm][[3]] === fields[nm][[4]]),
  If[Length[fields[nm]] === 4, {2, 1, 4, 3}, {2, 1}], None];
orbitAll[c_] := With[{nm = headName[c], t = List @@ c},
  DeleteDuplicates[Join[t[[#]] & /@ groupOf[nm], If[conjOf[nm] === None, {}, t[[conjOf[nm]]][[#]] & /@ groupOf[nm]]]]];
report["for every fermionic operator the sets of its components (with the conjugates) partition all its index tuples " <>
  "(81 or 9) exactly once: the catalogue is complete and its components are distinct sets",
  AllTrue[GatherBy[fermionic, headName], Function[cs, With[{all = Join @@ (orbitAll /@ cs)},
    DuplicateFreeQ[all] && Sort[all] === Tuples[Range[3], Length[First[orbitAll[First[cs]]]]]]]]];
report["the factor is the same as the size of the set of a component without the conjugate: m counts what the " <>
  "conjugate does not (Cll[1, 2, 2, 1], whose conjugate is its swap: 2; Cll[1, 2, 1, 2]: 1; Cll[1, 1, 1, 2]: 2)",
  factor[Cll[1, 2, 2, 1]] === 2 && factor[Cll[1, 2, 1, 2]] === 1 && factor[Cll[1, 1, 1, 2]] === 2 &&
  Length[orbitAll[Cll[1, 2, 2, 1]]] === 2 && Length[orbitAll[Cll[1, 2, 1, 2]]] === 2 && Length[orbitAll[Cll[1, 1, 1, 2]]] === 4];

(* ---------- 4. the WCxf basis file ---------- *)
(* the number of components of each operator in smeft.warsaw.basis.json (wcxf package of wilson 2.5.2; the
   baryon-number-violating operators and the dimension-five llphiphi are not in Maeli) *)
wcxfCounts = <|"Cll" -> 27, "Cqq1" -> 27, "Cqq3" -> 27, "Cuu" -> 27, "Cdd" -> 27, "Cee" -> 21,
  "Clq1" -> 45, "Clq3" -> 45, "Ceu" -> 45, "Ced" -> 45, "Cud1" -> 45, "Cud8" -> 45, "Cle" -> 45, "Clu" -> 45, "Cld" -> 45,
  "Cqe" -> 45, "Cqu1" -> 45, "Cqu8" -> 45, "Cqd1" -> 45, "Cqd8" -> 45,
  "Cledq" -> 81, "Cquqd1" -> 81, "Cquqd8" -> 81, "Clequ1" -> 81, "Clequ3" -> 81,
  "CeH" -> 9, "CuH" -> 9, "CdH" -> 9, "CeW" -> 9, "CeB" -> 9, "CuG" -> 9, "CuW" -> 9, "CuB" -> 9, "CdG" -> 9, "CdW" -> 9,
  "CdB" -> 9, "CHud" -> 9, "CHl1" -> 6, "CHl3" -> 6, "CHe" -> 6, "CHq1" -> 6, "CHq3" -> 6, "CHu" -> 6, "CHd" -> 6|>;
wcxfBosonic = {"CG", "CGtilde", "CW", "CWtilde", "CH", "CHbox", "CHD", "CHG", "CHGtilde", "CHB", "CHBtilde", "CHW",
  "CHWtilde", "CHWB", "CHWtildeB"};
report["the number of components of each operator = that of the WCxf basis file (1356 in all)",
  KeySort[Counts[headName /@ fermionic]] === KeySort[wcxfCounts] &&
  Sort[headName /@ Select[comps, AtomQ]] === Sort[wcxfBosonic] && Total[wcxfCounts] + 15 === 1356 === Length[comps],
  Counts[headName /@ comps]];
(* the names ll_prst and ee_prst of the basis file, typed from it *)
wcxfLL = {1111, 1122, 1133, 1221, 1331, 2222, 2233, 2332, 3333, 1112, 1222, 1233, 1332, 1113, 1223, 1322, 1333, 1123, 1231,
  2223, 2333, 1212, 1213, 1232, 1313, 1323, 2323};
wcxfEE = {1111, 1122, 1133, 2222, 2233, 3333, 1112, 1222, 1233, 1113, 1223, 1333, 1123, 2223, 2333, 1212, 1213, 1232, 1313,
  1323, 2323};
digits[k_] := IntegerDigits[k];
report["the components of Cll and Cee are the representatives of ll and ee in the WCxf basis file, name by name",
  Sort[List @@@ Cases[comps, _Cll]] === Sort[digits /@ wcxfLL] && Sort[List @@@ Cases[comps, _Cee]] === Sort[digits /@ wcxfEE]];
report["the WCxf names accepted by FromWCxf: every ll and ee component of the file, and no other of these operators",
  okQ[cap[FromWCxf[(Cll @@ digits[#] -> 1) & /@ wcxfLL]]] && okQ[cap[FromWCxf[(Cee @@ digits[#] -> 1) & /@ wcxfEE]]] &&
  AllTrue[Complement[Tuples[Range[3], 4], digits /@ wcxfEE], errQ[cap[FromWCxf[{Cee @@ # -> 1}]], "not components"] &] &&
  AllTrue[Complement[Tuples[Range[3], 4], digits /@ wcxfLL], errQ[cap[ToWCxf[{Cll @@ # -> 1}]], "not components"] &]];

(* ---------- 5. likelihoods ---------- *)
data = GetObservables["Current", {"ZandWpole_ee", "AbovePole_ee"}];
lik = quiet[BuildLikelihood["pole and above", data]];
wPoint = {CHl3[1, 1] -> 0.004, CHl3[2, 2] -> -0.002, Cll[1, 2, 2, 1] -> 0.006, Cll[1, 1, 2, 2] -> -0.01, Cee[1, 1, 2, 2] -> 0.02,
  Cle[1, 1, 2, 2] -> 0.003, CHD -> 0.001};
hand = {CHl3[1, 1] -> 0.004, CHl3[2, 2] -> -0.002, Cll[1, 2, 2, 1] -> 0.003, Cll[1, 1, 2, 2] -> -0.005, Cee[1, 1, 2, 2] -> 0.005,
  Cle[1, 1, 2, 2] -> 0.003, CHD -> 0.001};
chi2At[l_, pt_] := Chi2Function[l, First /@ pt, Last /@ pt];
report["a likelihood at a point given in WCxf values through FromWCxf = at the point converted by hand; not at the WCxf values",
  FromWCxf[wPoint] === hand && rel[chi2At[lik, FromWCxf[wPoint]], chi2At[lik, hand]] < 10.^-14 &&
  rel[chi2At[lik, wPoint], chi2At[lik, hand]] > 10.^-3, {chi2At[lik, hand], chi2At[lik, wPoint]}];
(* a heavy vector coupled to the doublets of the electron and the muon, its matching written in WCxf values *)
wcxfRules = {Cll[1, 1, 1, 1] -> -g1^2/2 (1000/M)^2, Cll[1, 1, 2, 2] -> -g1 g2 (1000/M)^2, Cll[2, 2, 2, 2] -> -g2^2/2 (1000/M)^2};
symRules = {Cll[1, 1, 1, 1] -> -g1^2/2 (1000/M)^2, Cll[1, 1, 2, 2] -> -g1 g2/2 (1000/M)^2, Cll[2, 2, 2, 2] -> -g2^2/2 (1000/M)^2};
lowerEnd[rules_] := First[quiet[SingleOperatorBounds[quiet[BuildLikelihood["vector", data, "Model" -> rules, "HiScale" -> M]],
  {M}, "Fixed" -> {g1 -> 1, g2 -> 1}]][M]["Interval"]];
{mW, mS, mU} = lowerEnd /@ {FromWCxf[wcxfRules], symRules, wcxfRules};
report["heavy vector: the limit on M from its WCxf rules through FromWCxf = that of the symmetric rules (2605.72 GeV); the " <>
  "rules left unconverted give another one",
  FromWCxf[wcxfRules] === symRules && rel[mW, mS] < 10.^-12 && Abs[mS - 2605.72] < 0.01 && rel[mU, mS] > 10.^-2, {mW, mS, mU}];

(* ---------- 6. errors, each with its control ---------- *)
report["Cll[2, 1, 1, 2] is no component (WCxf and Maeli both keep Cll[1, 2, 2, 1]): ERROR with the hint; the control converts",
  errQ[cap[FromWCxf[{Cll[2, 1, 1, 2] -> 0.02}]], "did you mean Cll[1, 2, 2, 1]?"] &&
  errQ[cap[ToWCxf[{Cll[2, 1, 1, 2] -> 0.02}]], "not components"] && okQ[cap[FromWCxf[{Cll[1, 2, 2, 1] -> 0.02}]]]];
report["CHq1[2, 1] is no component: ERROR with the hint CHq1[1, 2]", errQ[cap[FromWCxf[{CHq1[2, 1] -> 0.02}]], "did you mean CHq1[1, 2]?"]];
report["a wrong number of indices, an index 4, a bosonic name with an argument, a bare fermionic head: ERROR naming the operator's indices",
  errQ[cap[FromWCxf[{CHl3[1, 1, 1] -> 0.02}]], "CHl3 has 2 flavor indices"] && errQ[cap[ToWCxf[{Cll[1, 2, 2, 4] -> 1}]], "Cll has 4 flavor indices"] &&
  errQ[cap[FromWCxf[{CHD[1000.] -> 1}]], "CHD has no flavor index"] && errQ[cap[ToWCxf[{Cee -> 1}]], "Cee has 4 flavor indices"]];
report["a flavor parameter is an ERROR: CHq1[\"ii\"]", errQ[cap[FromWCxf[{CHq1["ii"] -> 0.01}]], "flavor symmetry"]];
report["a name given twice is an ERROR; two different names are not",
  errQ[cap[FromWCxf[{CHD -> 0.02, Cll[1, 2, 2, 1] -> 1, CHD -> 0.03}]], "named more than once: CHD"] &&
  errQ[cap[ToWCxf[{g1 -> 1, g1 -> 2}]], "named more than once"] && okQ[cap[FromWCxf[{CHD -> 0.02, CHbox -> 0.03}]]]];
report["a string (a WCxf name) or a number on the left is an ERROR",
  errQ[cap[FromWCxf[{"ll_1221" -> 0.02}]], "not names"] && errQ[cap[FromWCxf[{0.5 -> 0.02}]], "not names"]];
report["a coefficient with a value in the session is an ERROR naming it; cleared, the call works",
  Module[{c1, c2}, Cll[1, 2, 2, 1] = y0; c1 = cap[FromWCxf[{Cll[1, 2, 2, 1] -> 0.02}]]; Cll[1, 2, 2, 1] =.;
    c2 = cap[FromWCxf[{Cll[1, 2, 2, 1] -> 0.02}]];
    errQ[c1, "Cll[1, 2, 2, 1]"] && errQ[c1, "have a value"] && okQ[c2] && c2[[1]] === {Cll[1, 2, 2, 1] -> 0.01}]];
report["no list of rules, a list of lists, two arguments, an option, no argument: ERROR",
  errQ[cap[FromWCxf[0.02]], "expected a list of rules"] &&
  errQ[cap[ToWCxf[{{CHD -> 1}, {CHD -> 2}}]], "ToWCxf /@"] && errQ[cap[FromWCxf[{CHD -> 1}, {CHD -> 2}]], "got 2 arguments"] &&
  errQ[cap[ToWCxf[{CHD -> 1}, "Verbose" -> False]], "no options"] && errQ[cap[FromWCxf[]], "got 0 arguments"]];

(* names that look like coefficients and are none *)
report["a coefficient with arguments after its indices (Cll[1, 2, 2, 1][1000.]) is an ERROR, not passed through",
  errQ[cap[FromWCxf[{Cll[1, 2, 2, 1][1000.] -> 0.02}]], "without arguments"] && errQ[cap[ToWCxf[{CHD[1][2] -> 1}]], "without arguments"]];
report["a key of one's own that looks like the key of a coefficient ({\"CHD\", {}}) is no second CHD",
  With[{c = cap[FromWCxf[{CHD -> 0.02, {"CHD", {}} -> 0.5}]]}, okQ[c] && c[[1]] === {CHD -> 0.02, {"CHD", {}} -> 0.5}]];
(* every Cee[p, r, s, t] that is no component gets a hint, and the component suggested equals it: the Fierz exchange and
   the exchange of the currents (p r s t = s t p r = p t s r = s r p t), or their conjugates *)
Module[{bad = {}, wrong = {}, c, m, sug, orbit},
  Do[c = cap[FromWCxf[{Cee @@ t -> 1.}]];
    If[c[[1]] === $Aborted,
      m = StringCases[StringJoin[c[[2]]], "did you mean Cee[" ~~ x : Shortest[__] ~~ "]?" :> x];
      If[m === {}, AppendTo[bad, t],
        sug = ToExpression["{" <> First[m] <> "}"];
        orbit = Join[t[[#]] & /@ {{1, 2, 3, 4}, {3, 4, 1, 2}, {1, 4, 3, 2}, {3, 2, 1, 4}},
                     t[[#]] & /@ {{2, 1, 4, 3}, {4, 3, 2, 1}, {4, 1, 2, 3}, {2, 3, 4, 1}}];
        If[!MemberQ[orbit, sug] || !okQ[cap[FromWCxf[{Cee @@ sug -> 1.}]]], AppendTo[wrong, t -> sug]]]],
    {t, Tuples[Range[3], 4]}];
  report["every Cee[p, r, s, t] that is no component has a \"did you mean\" hint, and the suggestion is a component of its orbit",
    bad === {} && wrong === {}, bad, wrong]];

Print[];
Print[If[fails === 0, "ALL " <> ToString[count] <> " CHECKS PASS", ToString[fails] <> " of " <> ToString[count] <> " CHECKS FAIL"]];
Exit[If[fails === 0, 0, 1]],
Print["FAIL  unexpected abort"]; Exit[1]]
