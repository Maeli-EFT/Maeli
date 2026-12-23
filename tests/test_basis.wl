(* ::Package:: *)
(* ============================================================
   tests/test_basis.wl -- the change of basis between the Warsaw basis and the Mainz basis of
   arXiv:2601.19974 (Appendix A): MaeliChangeBasis and MaeliBasisMatrix of the evolution package,
   used with Maeli's likelihoods.

   Run:  WolframKernel -script tests/test_basis.wl      (about a minute)
   Exit code 1 on any FAIL or an unexpected abort. Public data only. A copy without
   evolution/MaeliEvolve.wl prints SKIP and exits 0; with MAELI_REQUIRE_EVOLUTION=1 in the
   environment that is a FAIL and exit code 1.

   What is checked:
   - the package: its exported names, the map file and its identifier, the identifiers of the
     running data (a likelihood run with them replays only if they are unchanged);
   - values in the Mainz basis converted to the Warsaw basis at 3 TeV against the relations of the
     paper written out here with MaeliSMCoupling; the one-loop part of the tensor coefficient;
     "MapOrder" -> 0; the round trip with the exact and with the first-order inverse; the matrix;
   - the lists of replacement rules: real and without complex numbers at a number for the scale;
     at a symbolic scale equal to the numerical ones once the scale has a value; without a scale
     (couplings as symbols, the exact complex map) equal to the complex numerical map once the
     couplings have values; the two directions are inverse to each other;
   - a likelihood in Warsaw coefficients rewritten in Mainz coordinates: no Warsaw symbol is left,
     the chi2 is real and equals the chi2 at the mapped point, the point being mapped by the values
     form (pole data at LO and NLO, the Higgs class, a likelihood with running from 3 TeV);
   - a model written in Mainz coefficients at a symbolic scale, as "Model" with "HiScale": the
     likelihood and the limit on the mass of the same model typed in Warsaw coefficients;
   - errors: a name of the other basis, a coupling symbol that has a value.
   ============================================================ *)
root = ParentDirectory[DirectoryName[$InputFileName]];
SetDirectory[root];
If[!FileExistsQ[FileNameJoin[{root, "evolution", "MaeliEvolve.wl"}]],
  If[Environment["MAELI_REQUIRE_EVOLUTION"] === "1",
    Print["FAIL  test_basis: evolution/MaeliEvolve.wl is not in this copy (MAELI_REQUIRE_EVOLUTION=1)"]; Exit[1]];
  Print["SKIP  test_basis: evolution/MaeliEvolve.wl is not in this copy"]; Exit[0]];
(* Maeli is loaded by a statement of its own, BEFORE the rest of this file is read: the names of the
   package below must be read as the package's. DsixTools is not loaded: the coefficient names of
   this file are Global` symbols, and so are the Mainz names and the coupling symbols. *)
If[CheckAbort[Block[{Print}, Get["Maeli.m"]]; False, True],
  Print["FAIL  Maeli.m did not load (an ERROR at load; Get[\"Maeli.m\"] without Block[{Print}, ...] shows it)"]; Exit[1]];
(* the checks of this file take "EFTtruncation" -> "Quadratic", set as the default here (the default of Maeli is
   "Linear"; a load of Maeli.m resets it) *)
(SetOptions[BuildLikelihood, "EFTtruncation" -> "Quadratic"]; SetOptions[SingleOperatorBounds, "Details" -> True]);
CheckAbort[
fails = 0; count = 0;
report[name_, ok_, info___] := (count++; If[!TrueQ[ok], fails++];
  Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name, If[{info} === {} || TrueQ[ok], "", "   " <> ToString[{info}, InputForm]]]);
SetAttributes[quiet, HoldFirst];
quiet[expr_] := Block[{Print}, expr];
rel[a_, b_] := Abs[a - b]/Max[Abs[a], Abs[b], 10.^-300];
smc = MaeliSMCoupling; hi = 3000.; kappa = 1/(16 Pi^2);
val[rules_, key_] := Lookup[rules, key, 0];

(* ---------- 1. the package ---------- *)
report["the package exports eight names", Sort[Names["MaeliEvolve`*"]] === Sort[{"MaeliBasisMatrix", "MaeliChangeBasis", "MaeliEvolve",
    "MaeliEvolveInfo", "MaeliEvolveMatrix", "MaeliEvolveScaleFunction", "MaeliSMCoupling", "$MaeliEvolveDataDirectory"}], Names["MaeliEvolve`*"]];
info = MaeliEvolveInfo[]; map = MaeliEvolveInfo["Map"];
report["the identifiers of the running data are those stamped on saved likelihoods",
  info["DataIDs"] === <|1 -> "4366065070570236b825d43729ad4377cd22782c9c9b4cac3713508e92eb4b07",
                        2 -> "264c8ba9118afee32bc9f020e2f0760f101ddaf0af25aac175f5382296d130c3"|>, info["DataIDs"]];
report["the map file is found and verified; bases Warsaw and Mainz; 1356 components on each side",
  AssociationQ[map] && TrueQ[map["DataIDVerified"]] && info["MapDataID"] === map["DataID"] && StringLength[map["DataID"]] === 64 &&
  info["Bases"] === {"Warsaw", "Mainz"} && map["Counts"]["Components"] === 1356, {info["Bases"], map["DataID"]}];
mzAll = ToExpression /@ DeleteDuplicates[map["MainzVariables"][[All, 1]]];
wAll  = ToExpression /@ DeleteDuplicates[map["WarsawVariables"][[All, 1]]];
wComplex = ToExpression /@ Cases[map["WarsawVariables"], {n_, "im"} :> n];
mzComplex = ToExpression /@ Cases[map["MainzVariables"], {n_, "im"} :> n];
report["the Mainz names are Mz in front of the Warsaw-style names, as symbols of the session",
  Length[mzAll] === 1356 && Length[wAll] === 1356 && MemberQ[mzAll, MzCHDx] && MemberQ[mzAll, MzCluqe[1, 3, 3, 1]] && Context[MzCHW] === "Global`"];

(* ---------- 2. values: Mainz -> Warsaw at 3 TeV against the relations written out ---------- *)
Module[{g = smc["g", hi], gp = smc["gp", hi], gs = smc["gs", hi], lam = smc["lambda", hi], gu = smc["Gu", hi], r, r0, r1, a1, a3, back, backF, F, G},
  r = MaeliChangeBasis[{MzCHW -> 0.3, MzCHB -> 0.2, MzCHWB -> 0.4, MzCHG -> 0.1, MzCG -> 0.05, MzCW -> 0.07, MzCHD -> 0.1, MzCHDx -> 0.2, MzCH -> 0.5,
        MzCuW[3, 3] -> 0.6, MzCuB[3, 3] -> 0.7, MzCuG[3, 3] -> 0.8, MzCHl[1, 1] -> 0.11, MzCHlx[1, 1] -> 0.13, MzCud[1, 1, 3, 3] -> 0.17, MzCudx[1, 1, 3, 3] -> 0.19}, hi];
  report["gauge normalizations: CHW = g^2, CHB = gp^2, CHWB = g gp/2, CHG = gs^2, CG = -gs^3, CW = -g^3 times the Mainz coefficient",
    Max[rel[val[r, CHW], 0.3 g^2], rel[val[r, CHB], 0.2 gp^2], rel[val[r, CHWB], 0.4 g gp/2], rel[val[r, CHG], 0.1 gs^2],
        rel[val[r, CG], -0.05 gs^3], rel[val[r, CW], -0.07 g^3]] < 10.^-14];
  report["dipoles: CuW = -g/2, CuB = -gp, CuG = -gs times the Mainz coefficient",
    Max[rel[val[r, CuW[3, 3]], -0.6 g/2], rel[val[r, CuB[3, 3]], -0.7 gp], rel[val[r, CuG[3, 3]], -0.8 gs]] < 10.^-14];
  report["the two Higgs operators with derivatives: CHbox = MzCHD/2, CHD = MzCHDx; CH = MzCH + lambda MzCHD; CuH[3,3] = Gu[3,3] MzCHD/2",
    Max[rel[val[r, CHbox], 0.05], rel[val[r, CHD], 0.2], rel[val[r, CH], 0.5 + lam 0.1], rel[val[r, CuH[3, 3]], gu[[3, 3]] 0.1/2]] < 10.^-13 &&
    rel[val[r, CuH[1, 3]], gu[[1, 3]] 0.1/2] < 10.^-13 && Abs[Im[val[r, CuH[1, 3]]]] > 10.^-6];
  report["pairs: CHl1 = MzCHl + MzCHlx/2, CHl3 = MzCHlx/2; Cud1 = MzCud + MzCudx/3, Cud8 = 2 MzCudx",
    Max[rel[val[r, CHl1[1, 1]], 0.11 + 0.13/2], rel[val[r, CHl3[1, 1]], 0.13/2], rel[val[r, Cud1[1, 1, 3, 3]], 0.17 + 0.19/3], rel[val[r, Cud8[1, 1, 3, 3]], 2 0.19]] < 10.^-14];
  report["the values form leaves out entries that are exactly zero", FreeQ[Last /@ r, 0 | 0., {1}] && !MemberQ[First /@ r, CeH[1, 2]]];
  (* the one-loop part: only the Mainz tensor coefficient is a source *)
  a1 = 85/72 gp^2 + 15/8 g^2 - 7/3 gs^2; a3 = gs^2/12 - 25/288 gp^2 - 3/32 g^2;
  r1 = MaeliChangeBasis[{MzCluqe[1, 3, 3, 1] -> 1.}, hi]; r0 = MaeliChangeBasis[{MzCluqe[1, 3, 3, 1] -> 1.}, hi, "MapOrder" -> 0];
  report["the tensor coefficient: Clequ3 = -1/8 + kappa a3, Clequ1 = -1/2 + kappa a1; with \"MapOrder\" -> 0 only -1/8 and -1/2",
    rel[val[r1, Clequ3[1, 1, 3, 3]], -1/8 + kappa a3] < 10.^-14 && rel[val[r1, Clequ1[1, 1, 3, 3]], -1/2 + kappa a1] < 10.^-14 &&
    Sort[r0] === Sort[{Clequ1[1, 1, 3, 3] -> -0.5, Clequ3[1, 1, 3, 3] -> -0.125}] && Length[r1] > 20, {r0, Length[r1]}];
  (* round trip *)
  back  = MaeliChangeBasis[MaeliChangeBasis[{Clequ3[1, 1, 3, 3] -> 1., Clequ1[1, 1, 3, 3] -> 0.5, CHbox -> 0.3, CuH[3, 3] -> 0.2}, hi], hi];
  backF = MaeliChangeBasis[MaeliChangeBasis[{Clequ3[1, 1, 3, 3] -> 1., Clequ1[1, 1, 3, 3] -> 0.5}, hi, "Inverse" -> "FirstOrder"], hi];
  report["Warsaw -> Mainz -> Warsaw returns the input with the exact inverse (1e-14); with the first-order inverse to order kappa^2 only",
    Max[Abs[val[back, Clequ3[1, 1, 3, 3]] - 1.], Abs[val[back, Clequ1[1, 1, 3, 3]] - 0.5], Abs[val[back, CHbox] - 0.3], Abs[val[back, CuH[3, 3]] - 0.2]] < 10.^-14 &&
    Max[Abs[Last /@ DeleteCases[back, (Clequ3[1, 1, 3, 3] | Clequ1[1, 1, 3, 3] | CHbox | CuH[3, 3]) -> _]]] < 10.^-14 &&
    10.^-9 < Abs[val[backF, Clequ3[1, 1, 3, 3]] - 1.] < 10.^-4, {Abs[val[backF, Clequ3[1, 1, 3, 3]] - 1.]}];
  F = MaeliBasisMatrix["WarsawFromMainz", hi]; G = MaeliBasisMatrix["MainzFromWarsaw", hi];
  report["the matrices: real, sparse, 2499 x 2499, inverse to each other",
    Head[F] === SparseArray && Dimensions[F] === {2499, 2499} && Max[Abs[F . G - IdentityMatrix[2499, SparseArray]]] < 10.^-13];
  (* the direction of each matrix: rows and columns in the order of map["WarsawVariables"] / map["MainzVariables"] *)
  iW = First[FirstPosition[map["WarsawVariables"], {"CHW", "re"}]]; iM = First[FirstPosition[map["MainzVariables"], {"MzCHW", "re"}]];
  report["the direction of the matrices: \"WarsawFromMainz\"[[CHW, MzCHW]] = CHW from MzCHW -> 1, \"MainzFromWarsaw\"[[MzCHW, CHW]] = MzCHW from CHW -> 1",
    rel[F[[iW, iM]], val[MaeliChangeBasis[{MzCHW -> 1.}, hi], CHW]] < 10.^-13 &&
    rel[G[[iM, iW]], val[MaeliChangeBasis[{CHW -> 1.}, hi], MzCHW]] < 10.^-13 && Abs[F[[iW, iM]] - G[[iM, iW]]] > 0.1,
    {F[[iW, iM]], G[[iM, iW]]}]];
(* the CP-odd gauge coefficients take the opposite sign of their CP-even partners (Appendix A of arXiv:2601.19974) *)
report["CP-odd gauge coefficients at tree level: CHWtilde = -g^2 MzCHWtilde, CHBtilde = -g'^2 MzCHBtilde, CHGtilde = -gs^2 MzCHGtilde, CHWtildeB = -g g'/2 MzCHWtildeB, CWtilde = +g^3 MzCWtilde, CGtilde = +gs^3 MzCGtilde",
  rel[val[MaeliChangeBasis[{MzCHWtilde -> 1.}, hi, "MapOrder" -> 0], CHWtilde], -smc["g", hi]^2] < 10.^-14 &&
  rel[val[MaeliChangeBasis[{MzCHBtilde -> 1.}, hi, "MapOrder" -> 0], CHBtilde], -smc["gp", hi]^2] < 10.^-14 &&
  rel[val[MaeliChangeBasis[{MzCHGtilde -> 1.}, hi, "MapOrder" -> 0], CHGtilde], -smc["gs", hi]^2] < 10.^-14 &&
  rel[val[MaeliChangeBasis[{MzCHWtildeB -> 1.}, hi, "MapOrder" -> 0], CHWtildeB], -smc["g", hi] smc["gp", hi]/2] < 10.^-14 &&
  rel[val[MaeliChangeBasis[{MzCWtilde -> 1.}, hi, "MapOrder" -> 0], CWtilde], smc["g", hi]^3] < 10.^-14 &&
  rel[val[MaeliChangeBasis[{MzCGtilde -> 1.}, hi, "MapOrder" -> 0], CGtilde], smc["gs", hi]^3] < 10.^-14];

(* ---------- 3. the lists of replacement rules ---------- *)
rN = MaeliChangeBasis["Mainz", hi]; rM = MaeliChangeBasis["Mainz", bScale];
report["MaeliChangeBasis[\"Mainz\", number]: one rule per Warsaw component, right-hand sides in Mainz symbols, real, without complex numbers",
  Length[rN] === 1356 && Sort[First /@ rN] === Sort[wAll] && FreeQ[rN, _Complex] && FreeQ[Last /@ rN, Alternatives @@ (Head /@ Cases[wAll, _[__]])] &&
  rel[Coefficient[CHW /. rN, MzCHW], smc["g", hi]^2] < 10.^-14 && (CHD /. rN) === MzCHDx && (CHbox /. rN) === MzCHD/2];
report["the real part of each rule: CuH[1,3] gets Re[Gu[1,3]] MzCHD/2",
  rel[Coefficient[CuH[1, 3] /. rN, MzCHD], Re[smc["Gu", hi][[1, 3]]]/2] < 10.^-13];
SeedRandom[11]; ptR = Thread[mzAll -> RandomReal[{-1, 1}, Length[mzAll]]];
report["a symbolic scale: the couplings are MaeliSMCoupling[..., scale], and the rules equal the numerical ones once the scale has a value",
  !FreeQ[rM, MaeliSMCoupling] && FreeQ[rM /. bScale -> hi, bScale] &&
  Max[Abs[((Last /@ rM) /. bScale -> hi /. ptR) - ((Last /@ rN) /. ptR)]] < 10.^-13 && (First /@ rM) === (First /@ rN)];
(* without a scale: symbols for the couplings, the exact complex map *)
r0 = MaeliChangeBasis["Mainz"]; rC = MaeliChangeBasis["Mainz", hi, "RealParameters" -> False];
report["no scale: couplings as the symbols g, gp, gs, \[Lambda], Gu[i,j], ...; exact numbers; conjugates written out",
  (CHW /. r0) === g^2 MzCHW && (CHWB /. r0) === g gp MzCHWB/2 && (CG /. r0) === -gs^3 MzCG && (CH /. r0) === MzCH + \[Lambda] MzCHD &&
  (CuH[1, 3] /. r0) === MzCuH[1, 3] + Gu[1, 3] MzCHD/2 && FreeQ[r0, _Real] && !FreeQ[Ceu[1, 1, 3, 3] /. r0, Conjugate[MzCluqe[1, 3, 3, 1]]] &&
  (Clequ3[1, 1, 3, 3] /. r0) === (-1/8 + (gs^2/12 - 25 gp^2/288 - 3 g^2/32)/(16 Pi^2)) MzCluqe[1, 3, 3, 1], {CHW /. r0, CH /. r0, Clequ3[1, 1, 3, 3] /. r0}];
couplings = {g -> smc["g", hi], gp -> smc["gp", hi], gs -> smc["gs", hi], \[Lambda] -> smc["lambda", hi],
   Gu[i_, j_] :> smc["Gu", hi][[i, j]], Gd[i_, j_] :> smc["Gd", hi][[i, j]], Ge[i_, j_] :> smc["Ge", hi][[i, j]]};
SeedRandom[12];
ptC = Thread[mzAll -> (If[MemberQ[mzComplex, #], RandomComplex[{-1 - I, 1 + I}], RandomReal[{-1, 1}]] & /@ mzAll)];
report["no scale, with numbers for the couplings = the complex map at that scale (\"RealParameters\" -> False), at a random complex point",
  Max[Abs[((Last /@ r0) /. couplings /. ptC) - ((Last /@ rC) /. ptC)]] < 10.^-12 && (First /@ r0) === (First /@ rC)];
report["no scale with \"RealParameters\" -> True: real coordinates, the real part written out", (CuH[1, 3] /. MaeliChangeBasis["Mainz", "RealParameters" -> True]) === MzCuH[1, 3] + MzCHD Re[Gu[1, 3]]/2];
(* the other direction *)
rW0 = MaeliChangeBasis["Warsaw"]; rWC = MaeliChangeBasis["Warsaw", hi, "RealParameters" -> False];
report["MaeliChangeBasis[\"Warsaw\"]: MzCHW = CHW/g^2, MzCHD = 2 CHbox, MzCHDx = CHD, MzCH = CH - 2 \[Lambda] CHbox, MzCHlx = 2 CHl3, MzCHl = CHl1 - CHl3",
  Length[rW0] === 1356 && Sort[First /@ rW0] === Sort[mzAll] && (MzCHW /. rW0) === CHW/g^2 && (MzCHD /. rW0) === 2 CHbox && (MzCHDx /. rW0) === CHD &&
  Expand[(MzCH /. rW0) - (CH - 2 \[Lambda] CHbox)] === 0 && (MzCHlx[1, 1] /. rW0) === 2 CHl3[1, 1] && Expand[(MzCHl[1, 1] /. rW0) - (CHl1[1, 1] - CHl3[1, 1])] === 0];
SeedRandom[13];
ptW = Thread[wAll -> (If[MemberQ[wComplex, #], RandomComplex[{-1 - I, 1 + I}], RandomReal[{-1, 1}]] & /@ wAll)];
report["the two complex rule lists are inverse to each other: Warsaw point -> Mainz -> Warsaw (1e-12)",
  Module[{mz = Thread[(First /@ rWC) -> ((Last /@ rWC) /. ptW)]}, Max[Abs[((Last /@ rC) /. mz) - ((First /@ rC) /. ptW)]]] < 10.^-12];
report["the values form without a scale: {MzCHW -> 0.3} gives {CHW -> 0.3 g^2}; a coupling typed in a value is the coupling",
  MaeliChangeBasis[{MzCHW -> 0.3}] === {CHW -> 0.3 g^2} && MaeliChangeBasis[{MzCHWB -> bPar gp}] === {CHWB -> bPar g gp^2/2}];

(* ---------- 4. a likelihood rewritten in Mainz coordinates ---------- *)
(* the mapped point is made by the VALUES form (another route through the package than the rule list): the Mainz
   point converted to Warsaw values, their real parts being Maeli's coordinates *)
mainzCheck[lik_, scale_, seed_] := Module[{vars = lik["Variables"], rules = MaeliChangeBasis["Mainz", scale], chiM, mz, pt, w, wv},
  chiM = lik["Chi2"] /. rules; mz = Select[mzAll, !FreeQ[chiM, #] &];
  SeedRandom[seed]; pt = Thread[mz -> RandomReal[{-0.03, 0.03}, Length[mz]]];
  w = vars /. rules /. pt /. Thread[mzAll -> 0];
  wv = With[{conv = MaeliChangeBasis[pt, scale]}, Re[Lookup[conv, #, 0]] & /@ vars];
  {Length[vars], Length[mz], Select[vars, !FreeQ[chiM, #] &] === {} && FreeQ[w, _Complex] && FreeQ[chiM, _Complex],
   Max[rel[chiM /. pt, Chi2Function[lik, vars] @@ wv], Max[Abs[w - wv]]]}];
pole = GetObservables["Current", "ZandWpole_ee"];
Module[{lo, nlo, hg, run, c},
  lo = quiet[BuildLikelihood["LEP LO", pole, "PertOrder" -> "LO"]]; c = mainzCheck[lo, 91.1876, 21];
  (* 41: 18 of them, the dipoles and CHud, enter the pole observables squared only *)
  report["pole data at LO: 41 Warsaw variables become 41 Mainz variables; chi2 real and equal to the chi2 at the mapped point", c[[1 ;; 3]] === {41, 41, True} && c[[4]] < 10.^-12, c];
  nlo = quiet[BuildLikelihood["LEP NLO", pole]]; c = mainzCheck[nlo, 91.1876, 22];
  report["pole data at NLO: more Mainz than Warsaw variables (one Warsaw coefficient depends on several Mainz ones); chi2 equal at the mapped point",
    c[[2]] > c[[1]] > 100 && c[[3]] && c[[4]] < 10.^-12, c];
  hg = quiet[BuildLikelihood["Higgs", GetObservables["Current", "Higgs_LHC"]]]; c = mainzCheck[hg, 125., 23];
  report["the Higgs class at 125 GeV (quadratic, with Yukawa-type coefficients): chi2 real and equal at the mapped point", c[[3]] && c[[4]] < 10.^-11, c];
  run = quiet[BuildLikelihood["run", pole, "HiScale" -> hi, "Coefficients" -> {CHD, CHWB, CHbox, CHW, CuH[3, 3], CHq1[3, 3], CHq3[3, 3], Cuu[3, 3, 3, 3]}]];
  c = mainzCheck[run, hi, 24];
  report["a likelihood with running from 3 TeV, rewritten with the rules at 3 TeV: chi2 equal at the mapped point", c[[3]] && c[[4]] < 10.^-12, c]];

(* ---------- 5. a model written in Mainz coefficients, at a symbolic scale ---------- *)
Module[{mainz, rules, hand, lM, lH, bM, bH, r2, h2, l2, lh2},
  (* the singlet top partner: CHq1[3,3] = -CHq3[3,3] = y^2/(4 M^2) *)
  mainz = {MzCHq[3, 3] -> bY^2/2 (1000/bMass)^2, MzCHqx[3, 3] -> -bY^2/2 (1000/bMass)^2};
  rules = MaeliChangeBasis[mainz, bMass];
  hand = {CHq1[3, 3] -> bY^2/4 (1000/bMass)^2, CHq3[3, 3] -> -bY^2/4 (1000/bMass)^2};
  report["the rules of a model given in Mainz coefficients at a symbolic scale are those typed in Warsaw coefficients",
    Sort[First /@ rules] === {CHq1[3, 3], CHq3[3, 3]} && Simplify[(Last /@ SortBy[rules, First]) - (Last /@ hand)] === {0, 0}, rules];
  lM = quiet[BuildLikelihood["from Mainz", pole, "Model" -> rules, "HiScale" -> bMass]];
  lH = quiet[BuildLikelihood["by hand", pole, "Model" -> hand, "HiScale" -> bMass]];
  bM = quiet[SingleOperatorBounds[lM, {bMass}, "Fixed" -> {bY -> 1}]][[1]]; bH = quiet[SingleOperatorBounds[lH, {bMass}, "Fixed" -> {bY -> 1}]][[1]];
  report["\"Model\" with \"HiScale\" -> the mass: the same chi2 and the same limit on the mass as the model typed in Warsaw coefficients",
    rel[Chi2Function[lM, {bMass, bY}][2500., 1.3], Chi2Function[lH, {bMass, bY}][2500., 1.3]] < 10.^-12 &&
    bM["Status"] === "ok" && NumericQ[bM["Lower"]] && rel[bM["Lower"], bH["Lower"]] < 10.^-10, {bM["Lower"], bH["Lower"]}];
  (* a rule that carries couplings of the map *)
  r2 = MaeliChangeBasis[{MzCHWB -> bK (1000/bMass)^2, MzCHDx -> -bK/3 (1000/bMass)^2}, bMass];
  h2 = {CHWB -> bK (1000/bMass)^2 MaeliSMCoupling["g", bMass] MaeliSMCoupling["gp", bMass]/2, CHD -> -bK/3 (1000/bMass)^2};
  l2 = quiet[BuildLikelihood["from Mainz", pole, "Model" -> r2, "HiScale" -> bMass]]; lh2 = quiet[BuildLikelihood["by hand", pole, "Model" -> h2, "HiScale" -> bMass]];
  report["a rule with couplings of the map (CHWB = g gp MzCHWB/2 at the matching scale): the same chi2 as typed by hand, at two masses",
    !FreeQ[r2, MaeliSMCoupling] && Max[rel[Chi2Function[l2, {bMass, bK}][4000., 0.7], Chi2Function[lh2, {bMass, bK}][4000., 0.7]],
      rel[Chi2Function[l2, {bMass, bK}][9000., -1.1], Chi2Function[lh2, {bMass, bK}][9000., -1.1]]] < 10.^-12]];

(* ---------- 6. errors ---------- *)
report["a name of the Warsaw basis with \"From\" -> \"Mainz\", and an unknown basis name, are $Failed",
  Quiet[MaeliChangeBasis[{CHD -> 1.}, hi, "From" -> "Mainz"]] === $Failed && Quiet[MaeliChangeBasis["SILH", hi]] === $Failed];
report["without a scale, a coupling symbol that has a value is $Failed (message cbcoup); with a scale the call works",
  Block[{gp = 0.35}, Quiet[Check[MaeliChangeBasis["Mainz"], "msg", MaeliEvolve::cbcoup]] === "msg" && Quiet[MaeliChangeBasis["Mainz"]] === $Failed &&
    Length[MaeliChangeBasis["Mainz", hi]] === 1356]];
report["a scale outside the range of the data is $Failed", Quiet[MaeliChangeBasis["Mainz", 1.]] === $Failed];

Print[];
Print[If[fails === 0, "ALL " <> ToString[count] <> " CHECKS PASS", ToString[fails] <> " of " <> ToString[count] <> " CHECKS FAIL"]];
Exit[If[fails === 0, 0, 1]],
Print["FAIL  unexpected abort"]; Exit[1]]
