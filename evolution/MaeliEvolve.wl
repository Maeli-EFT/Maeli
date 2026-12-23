(* ::Package:: *)

(* MaeliEvolve.wl  --  part of Maeli, a Mathematica EFT Likelihood.

   Copyright (C) 2026 Ben A. Stefanek

   This file is part of Maeli. Maeli is free software: you can redistribute it and/or modify it under the terms
   of the GNU General Public License as published by the Free Software Foundation, either version 3 of the
   License, or (at your option) any later version. Maeli is distributed in the hope that it will be useful, but
   WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
   PURPOSE. See the GNU General Public License for more details. You should have received a copy of it along
   with Maeli (the file LICENSE); if not, see <https://www.gnu.org/licenses/>.
   Additional term under section 7(b) of that license: the author attributions and the citation notices of
   Maeli (in its source files, README.md and CITATION.cff, and any printed when the package is loaded) must be
   preserved in copies and in modified versions. The Maeli name and logo are not covered (see README.md). *)

(* MaeliEvolve.wl -- lean evolution of the dimension-six SMEFT Wilson coefficients at one or two loops.

   Needs only Mathematica (tested with Wolfram 15.0.1) and the two data files data/MaeliEvolve_L1.wxf, data/MaeliEvolve_L2.wxf
   (35 and 38 MB), made from a computation of the full evolution matrix.  Conventions: Warsaw basis in DsixTools' symmetric
   convention and names, "Truncated" two-loop definition, fixed flavour basis (down-aligned at M_Z, as DsixTools'
   SMEFTEvolve), range 10 GeV to 5e19 GeV (below M_Z: SMEFT running with nothing decoupled, not the LEFT).
   Two-loop anomalous dimensions: arXiv:2601.19974 (v2), "Next-to-Leading Order Running in the SMEFT" (Mainz basis, mapped to
   the Warsaw basis with the map of its Appendix A).

   The data hold only W(mu) = U(M_Z, mu), per lepton-flavour block, as piecewise Chebyshev series in t = ln(mu/GeV) whose
   coefficients below 1e-10 are dropped and the rest rounded to multiples of 1.25e-11.  The evolution is
       U(muF, muI) = W(muF)^-1 W(muI),
   formed by a numerical solve per block (LU factorisation of W(muF)).

       Get["MaeliEvolve.wl"]
       MaeliEvolve[CHD, 91.1876, 3000.]                   coefficient at 91.1876 GeV in terms of those at 3 TeV
       MaeliEvolve[CHD, 240., \[CapitalLambda]]            high scale symbolic: MaeliEvolveScaleFunction[...][\[CapitalLambda]] c
       MaeliEvolveMatrix[{CHD, CHWB}, 91.1876, 3000., "Sources" -> {CHq1[3, 3], CHu[3, 3]}]     numerical matrix
       MaeliEvolveMatrix[{CHD, CHWB}, 91.1876, 3000., "SourceMap" -> M]         the rows contracted with a real matrix M, {2499, n}
       MaeliSMCoupling["yt", 3000.]                       an SM coupling on the trajectory of the data (needs only
                                                          the small file data/MaeliEvolve_SM.wxf)
       MaeliChangeBasis[{MzCHD -> 1/M^2}, M]              Warsaw <-> Mainz basis change at one scale (needs the
       MaeliBasisMatrix["WarsawFromMainz", 3000.]         small file data/MaeliEvolve_Map.wxf)
       MaeliEvolveInfo[]

   Symbols.  Coefficients are matched to the data by name (symbol name and indices), whatever their context, and results
   are written in the caller's symbols: the sources given, or, with "Sources" -> All, symbols of the context of the
   target's symbol (option "SourceContext"); MaeliChangeBasis writes the coefficients of the other basis as their names
   would be read where it is called (option "Context").  The package creates no symbol in any other context, exports only
   the eight names below (no re, im) and works with DsixTools loaded before it, after it, or not at all.

   All messages are MaeliEvolve::tag; a call that cannot be served gives a message and $Failed, never a number. *)

BeginPackage["MaeliEvolve`"];

MaeliEvolve::usage = "MaeliEvolve[c, muF, muI] gives the Wilson coefficient c at the scale muF (GeV) as a linear combination of the coefficients at muI, \
as SMEFTEvolve2Loop and DsixTools' SMEFTEvolve do: complex coefficients appear as c and Conjugate[c]. muF must be a number; muI a number or a symbol \
(then each multiplier is a MaeliEvolveScaleFunction[...][muI]). Any component DsixTools accepts may be given, dependent ones included (e.g. CHq1[2, 1] = Conjugate[CHq1[1, 2]]). \
Options: \"RGLoopOrder\" (2, default, or 1), \"Sources\" (All, or a list of coefficients that may be non-zero at muI; the result is written in them), \
\"SourceContext\" (Automatic: the context of the symbol of c, used for the sources when \"Sources\" -> All; or a context such as \"Global`\").";
MaeliEvolveMatrix::usage = "MaeliEvolveMatrix[targets, muF, muI, \"Sources\" -> sources] gives the matrix of derivatives d Re(target_i at muF) / d source_j (at muI) for real \
sources: Maeli's convention. A target or source may also be given as {c, \"Re\"} or {c, \"Im\"} (real or imaginary part); a plain c means its real part. \
\"Sources\" -> All (default) gives the columns of all 2499 real variables in the order of MaeliEvolveInfo[][\"Variables\"]. With muI symbolic the result is a \
MaeliEvolveScaleFunction whose value at a number is that matrix (Chebyshev coefficients in ln(muI) inside). MaeliEvolveMatrix[{{t1, mu1}, {t2, mu2}, ...}, muI, opts] \
takes (target, low scale) pairs, one row each. \"SourceMap\" -> M, with M a real matrix (a list or a SparseArray) of dimensions {2499, n} in the order of \
MaeliEvolveInfo[][\"Variables\"], gives the rows contracted with M: the matrix U[targets, all variables] . M of dimensions {targets, n}, i.e. the derivatives with respect to n \
parameters m when the variables at muI are M . m; the full matrix is not formed (with muI symbolic the array is {11, orders, targets, n}). \"SourceMap\" and a list of \
\"Sources\" exclude each other. Option \"RGLoopOrder\".";
MaeliEvolveScaleFunction::usage = "MaeliEvolveScaleFunction[data][mu] is a self-contained function of a high scale mu (GeV): it holds piecewise Chebyshev coefficients \
in ln(mu) and evaluates to a number (or an array) for numerical mu within the range of the data; outside the range it gives a message and Indeterminate. \
Written by MaeliEvolve and MaeliEvolveMatrix for a symbolic initial scale, and by MaeliSMCoupling. data[\"Coefficients\"] has dimensions {pieces + 1, orders, ...} (the last entry: the value \
at M_Z, at order 0); data[\"PieceEdges\"] are the edges of the pieces in t = ln(mu/GeV). \
MaeliEvolveScaleFunction[data][\"D\", n] gives the scale function of the n-th derivative with respect to t = ln(mu/GeV) (n a non-negative integer; its \"Coefficients\" \
have dimensions {pieces, orders, ...}: no entry at M_Z). D and Derivative work on f[mu] with f such an object: d/dmu f[mu] = f[\"D\", 1][mu]/mu, \
d^2/dmu^2 f[mu] = (f[\"D\", 2][mu] - f[\"D\", 1][mu])/mu^2, any order n through the Stirling numbers of the first kind; the results stay unevaluated for symbolic mu.";
MaeliSMCoupling::usage = "MaeliSMCoupling[name, mu] gives the Standard Model coupling name at the scale mu (GeV) on the renormalisation-group trajectory with which the \
evolution matrices of the data were computed (the same for both loop orders; inputs at M_Z: DsixTools 2.1 defaults; MS-bar, no thresholds). Names: \"g\" (SU(2)), \"gp\" (U(1), SM \
normalisation), \"gs\" (SU(3)), \"lambda\" (V = lambda/2 (H^dagger H)^2), \"yt\", \"yb\", \"ytau\" (the largest singular values of Gu, Gd, Ge: real, positive), \"Gu\", \"Gd\", \
\"Ge\" (complex 3 x 3 Yukawa matrices in the fixed flavour basis of the data, -L = qbar Gu u Htilde + qbar Gd d H + lbar Ge e H + h.c., as DsixTools). \
mu a number in [10, 5e19] GeV: a number (a matrix for Gu, Gd, Ge); mu symbolic: the expression stays unevaluated (and evaluates once mu is replaced by a number); \
outside the range, 0, negative or complex mu: a message and Indeterminate. D works: D[MaeliSMCoupling[\"yt\", mu], mu]. \
A single entry of a Yukawa matrix, as a scalar that stays unevaluated for symbolic mu and has D: {\"Gu\", i, j} (the entry), {\"Gu\", i, j, \"Conjugate\"} (its complex conjugate), \
{\"Gu\", i, j, \"Re\"} and {\"Gu\", i, j, \"Im\"} (its real and imaginary parts, real functions), i, j = 1, 2, 3; the same for \"Gd\" and \"Ge\". \
MaeliSMCoupling[name] gives the coupling as a MaeliEvolveScaleFunction. Reads data/MaeliEvolve_SM.wxf in $MaeliEvolveDataDirectory once, on first use.";
MaeliChangeBasis::usage = "MaeliChangeBasis[rules, mu] or MaeliChangeBasis[rules] changes the basis of dimension-six Wilson coefficients at the scale mu (GeV) between the Warsaw basis (DsixTools' names) and \
the Mainz basis of arXiv:2601.19974 (names: Mz in front of the Warsaw-style name), with the map of its Appendix A at xi_rp = 1 and the SM couplings of MaeliSMCoupling. \
rules: {coefficient -> value, ...} in ONE basis (option \"From\" -> \"Mainz\" | \"Warsaw\"; Automatic takes the basis of the first coefficient); coefficients not named are zero \
in that basis; dependent components may be given as in MaeliEvolve. The result: rules for the independent components of the other basis that receive a contribution, with their \
complex values as they are. Values may be numbers or expressions. mu a number: numbers times the values; mu symbolic: the couplings stay as MaeliSMCoupling[..., mu], so the result \
evaluates once mu is a number and D with respect to mu works. \
Mainz names: MzCG, MzCHW, MzCuH, MzCll, ...; for the nine pairs the name without suffix is the paper's ...1 (parallel) and the name with x its ...2 (crossed): MzCHD, MzCHDx (CHbox = MzCHD/2, \
CHD = MzCHDx), MzCHl, MzCHlx, MzCHq, MzCHqx, MzCqq, MzCqqx, MzClq, MzClqx, MzCud, MzCudx, MzCqu, MzCqux, MzCqd, MzCqdx, MzCquqd, MzCquqdx; MzClequ and MzCluqe (indices in the order \
l, u, q, e: Clequ3[p, t, s, r] = (-1/8 + ...) MzCluqe[p, r, s, t]). \
Options: \"MapOrder\" (1, default: tree level plus one loop; 0: tree level), \"Inverse\" (for Mainz from Warsaw: \"Exact\", default, the exact inverse of the order-1 map; \"FirstOrder\": \
its expansion to first order in 1/(16 Pi^2)), \"RealParameters\" (True: the symbols in the values, and expressions with a head of the caller's such as c[1, 2] or f[x], are real; \
False: they are complex. The complex conjugate of a value is formed only by steps that hold for all such values: through sums, products, integer powers, Exp and the \
trigonometric functions, with the Yukawa entry forms exchanged with their conjugates; a Log, root or other function with a branch cut is conjugated only if its argument is \
known to be off the cut (Log[m^2/M^2] is; for Log[x] say Assuming[x > 0, MaeliChangeBasis[...]]), and otherwise stays inside Conjugate), \"Context\" (Automatic: the coefficients of the result are the symbols their names mean where the call is made; or a context such as \"Global`\"). \
For a one-loop matching result C0 + C1/(16 Pi^2) given in the Mainz basis: convert C0 with \"MapOrder\" -> 1 and C1 with \"MapOrder\" -> 0, and add the first result and 1/(16 Pi^2) times the second \
(the default call on the sum keeps a term of second order). \
WITHOUT A SCALE, MaeliChangeBasis[rules], the SM couplings are written as symbols with DsixTools' names, g, gp, gs, \\[Lambda], Gu[i, j], Gd[i, j], Ge[i, j] (the first four real, \
the Yukawa entries complex, with Conjugate where the map has it), read like the coefficient names (option \"Context\"); a symbol of these names inside a value is the coupling itself; \
one of them with a value is an error. Entries of the result that are exactly zero are left out. \
THE MAP AS RULES: MaeliChangeBasis[\"Mainz\", mu] gives one rule for each of the 1356 independent Warsaw components, Warsaw symbol -> expression in the Mainz symbols \
(to rewrite a function of Warsaw coefficients in Mainz coordinates: f /. rules); MaeliChangeBasis[\"Warsaw\", mu] gives Mainz symbol -> expression in the Warsaw symbols (the inverse). \
With real parameters the coefficient symbols are real coordinates and each right-hand side is the real part of the map (the imaginary remainder, which arises from the phases of the \
Yukawa entries, is dropped); with complex parameters the map is complete, with Conjugate of the coefficient symbols written out. Without mu: the couplings as symbols, as above. \
\"RealParameters\" -> Automatic (the default) is True with a scale and False without one.";
MaeliBasisMatrix::usage = "MaeliBasisMatrix[\"WarsawFromMainz\", mu] gives the Warsaw <-> Mainz basis map at the scale mu (GeV, a number) as a real sparse matrix F of dimensions \
{2499, 2499}: the Warsaw real variables, in the order of MaeliEvolveInfo[][\"Variables\"], are F . (the Mainz real variables in the same order under the name map, \
MaeliEvolveInfo[\"Map\"][\"MainzVariables\"]). MaeliBasisMatrix[\"MainzFromWarsaw\", mu] gives the inverse map. The matrix can be used in \"SourceMap\" of MaeliEvolveMatrix. \
Options \"MapOrder\" (1 | 0) and \"Inverse\" (\"Exact\" | \"FirstOrder\") as for MaeliChangeBasis, which gives the same map on rules and takes a symbolic scale.";
MaeliEvolveInfo::usage = "MaeliEvolveInfo[] describes the package and the data files found in $MaeliEvolveDataDirectory (loop orders, range, cut, data identifiers; \
the SM file: \"SMFile\", \"SMDataID\", \"SMCouplings\", present only if the file is there; the basis-map file: \"MapFile\", \"MapDataID\", likewise). \
MaeliEvolveInfo[L] gives everything recorded in the file of loop order L (source file, its SHA-256 and attributes, build date, ...) and verifies its data identifier; \
MaeliEvolveInfo[\"SM\"] does the same for the SM file MaeliEvolve_SM.wxf, MaeliEvolveInfo[\"Map\"] for the basis-map file MaeliEvolve_Map.wxf (with the names and the variables of the Mainz basis).";
$MaeliEvolveDataDirectory::usage = "$MaeliEvolveDataDirectory is the folder of the data files MaeliEvolve_L1.wxf, MaeliEvolve_L2.wxf, MaeliEvolve_SM.wxf and MaeliEvolve_Map.wxf (default: the folder data next to MaeliEvolve.wl). \
Set it on a line of its own after loading the package.";

Begin["`Private`"];

$packageVersion = "0.1 (20 November 2026)";
$formatVersion = 1;
$MaeliEvolveDataDirectory = FileNameJoin[{DirectoryName[$InputFileName], "data"}];

MaeliEvolve::order = "\"RGLoopOrder\" must be 1 or 2.";
MaeliEvolve::dir = "$MaeliEvolveDataDirectory must be the path of a folder; it is `1`.";
MaeliEvolve::nofile = "The data file `1` (loop order `2`) does not exist. MaeliEvolveInfo[] shows where the package looks ($MaeliEvolveDataDirectory).";
MaeliEvolve::badfile = "The file `1` cannot be used: `2`.";
MaeliEvolve::scale = "`1` is not a positive real scale.";
MaeliEvolve::range = "Scale `1` GeV is outside the range `2` to `3` GeV of the data.";
MaeliEvolve::symfinal = "The final (low) scale `1` must be a number; only the initial scale may be symbolic.";
MaeliEvolve::nowc = "`1` is not a dimension-six Wilson coefficient of the Warsaw basis known to the data (DsixTools' names; indices 1 to 3).";
MaeliEvolve::nosrc = "The source `1` is not a dimension-six Wilson coefficient of the Warsaw basis known to the data (DsixTools' names; indices 1 to 3).";
MaeliEvolve::dupsrc = "The sources `1` and `2` are the same independent variable `3` (directly or through a symmetry of the coefficient); name each once.";
MaeliEvolve::srcopt = "\"Sources\" must be All or a list of coefficients; it is `1`.";
MaeliEvolve::ctx = "\"SourceContext\" must be Automatic or a context name ending in ` (e.g. \"Global`\"); it is `1`.";
MaeliEvolve::part = "`1` must be a coefficient c, or {c, \"Re\"} or {c, \"Im\"}.";
MaeliEvolve::noim = "`1` is real by the symmetries of the coefficient: {c, \"Im\"} cannot be a source.";
MaeliEvolve::opts = "Unknown option(s) `1`; known: `2`.";
MaeliEvolve::srcmap = "\"SourceMap\" must be a real numerical matrix (a list or a SparseArray) with `1` rows, one per variable in the order of MaeliEvolveInfo[][\"Variables\"], and at least one column; it is `2`.";
MaeliEvolve::srcboth = "\"Sources\" and \"SourceMap\" cannot both be given: the map already says how the variables at the high scale depend on the parameters.";
MaeliEvolve::pairs = "The first argument must be a list of {target, low scale} pairs with numerical low scales.";
MaeliEvolve::nosm = "The SM data file `1` does not exist. MaeliEvolveInfo[] shows where the package looks ($MaeliEvolveDataDirectory).";
MaeliEvolve::smname = "`1` is not a coupling of the SM data; the names are `2`, and single entries {\"Gu\", i, j}, {\"Gu\", i, j, \"Conjugate\" | \"Re\" | \"Im\"} (also \"Gd\", \"Ge\"; i, j from 1 to 3).";
MaeliEvolve::smargs = "MaeliSMCoupling takes a coupling name and a scale, MaeliSMCoupling[name, mu], or a name alone, MaeliSMCoupling[name]; it was given `1` arguments.";
MaeliEvolve::dorder = "The order of a derivative must be a non-negative integer; it is `1`.";
MaeliEvolve::nomap = "The basis-map data file `1` does not exist. MaeliEvolveInfo[] shows where the package looks ($MaeliEvolveDataDirectory).";
MaeliEvolve::maporder = "\"MapOrder\" must be 1 (tree level plus one loop) or 0 (tree level); it is `1`.";
MaeliEvolve::mapinv = "\"Inverse\" must be \"Exact\" or \"FirstOrder\"; it is `1`.";
MaeliEvolve::mapdir = "The first argument of MaeliBasisMatrix must be \"WarsawFromMainz\" or \"MainzFromWarsaw\"; it is `1`.";
MaeliEvolve::mapsym = "MaeliBasisMatrix needs a numerical scale; `1` is not a number. MaeliChangeBasis takes a symbolic scale.";
MaeliEvolve::cbrules = "The first argument of MaeliChangeBasis must be a rule or a list of rules coefficient -> value, or the name of a basis; it is `1`.";
MaeliEvolve::cblhs = "The left-hand side `1` is not a coefficient: it must be a symbol, or a symbol with integer indices. (A symbol that has a value is replaced by that value before MaeliChangeBasis sees it.)";
MaeliEvolve::cbname = "`1` is not a coefficient of the `2` basis.`3`";
MaeliEvolve::cbidx = "`1` is not a component of `2`, which takes `3` indices from 1 to 3.";
MaeliEvolve::cbdup = "The left-hand sides `1` and `2` are the same independent variable `3` (directly or through a symmetry of the coefficient); name each once.";
MaeliEvolve::cbim = "`1` is real by the symmetries of the coefficient, but its value `2` is not real.";
MaeliEvolve::cbfrom = "\"From\" must be \"Mainz\" or \"Warsaw\" (Automatic takes the basis of the first coefficient; with a basis as first argument, that basis); it is `1`.";
MaeliEvolve::cbctx = "\"Context\" must be Automatic or a context name ending in ` (e.g. \"Global`\"); it is `1`.";
MaeliEvolve::cbout = "The coefficient `1` of the result cannot be written: where MaeliChangeBasis is called that name has a value (`2`). Clear it, or give the option \"Context\".";
MaeliEvolve::cbargs = "`1` needs `3` and options; `2` given.";
MaeliEvolve::cbcoup = "Without a scale the SM couplings are written as symbols, but the coupling `1` cannot be: where MaeliChangeBasis is called that name has a value or a definition (`2`). Clear it, give the option \"Context\", or give a scale.";
MaeliEvolve::cbbasis = "`1` is not a basis; the bases are `2`. MaeliChangeBasis[basis, mu] gives the map as rules, with the right-hand sides in that basis.";
MaeliEvolve::cbval = "The value `2` of `1` is not a scalar expression.";
MaeliEvolve::cbpar = "\"RealParameters\" must be True, False or Automatic (True with a scale, False without); it is `1`.";

(* ======================================================================================================
   Caches.  One association per kind; each entry's size in bytes is kept beside it; an entry used is moved to the end,
   and the oldest entries are dropped when a kind exceeds its budget.  Every key starts with the loop order; the entries of
   a loop order are dropped when its file changes (path, date or size).
   ====================================================================================================== *)
$cache = <||>; $size = <||>;
$budget = <|"piece" -> 3.5*^8, "wT" -> 2.0*^8, "lu" -> 3.5*^8, "rows" -> 4.0*^8, "cols" -> 1.0*^8|>;
sizeOf[v_] := If[Head[v] === LinearSolveFunction, 8. Times @@ First[v] + 1000., N[ByteCount[v]]];
cacheGet[kind_, key_] := Module[{c = Lookup[$cache, kind, <||>], v},
   If[! KeyExistsQ[c, key], Return[Missing[]]];
   v = c[key]; $cache[kind] = Append[KeyDrop[c, {key}], key -> v]; v];
cacheSet[kind_, key_, v_] := Module[{c = KeyDrop[Lookup[$cache, kind, <||>], {key}], s = KeyDrop[Lookup[$size, kind, <||>], {key}], bud = Lookup[$budget, kind, Infinity]},
   c[key] = v; s[key] = sizeOf[v];
   While[Length[c] > 1 && Total[Values[s]] > bud, With[{old = First[Keys[c]]}, c = KeyDrop[c, {old}]; s = KeyDrop[s, {old}]]];
   $cache[kind] = c; $size[kind] = s; v];
SetAttributes[cached, HoldRest];
cached[kind_, key_, expr_] := With[{v = cacheGet[kind, key]}, If[MissingQ[v], cacheSet[kind, key, expr], v]];
dropCaches[L_] := ($cache = Map[KeySelect[#, First[#] =!= L &] &, $cache]; $size = Map[KeySelect[#, First[#] =!= L &] &, $size];
   $hot = KeySelect[$hot, First[#] =!= L &]; $plans = KeySelect[$plans, First[#] =!= L &];);

(* ======================================================================================================
   Data files.  $data[L]: the contents of MaeliEvolve_L<L>.wxf with derived tables.  The file is checked on every call:
   the path at once, date and size at most once a second.  A file is used only if it is a MaeliEvolve data file of format
   version 1, holds the loop order of its name, and its data pass the CRC32 recorded with them.
   ====================================================================================================== *)
$data = <||>; $checked = <||>; $hot = <||>; $plans = <||>;
fileOf[L_] := FileNameJoin[{$MaeliEvolveDataDirectory, "MaeliEvolve_L" <> ToString[L] <> ".wxf"}];
stampOf[f_] := {f, FileDate[f, "Modification"], FileByteCount[f]};
orderOK[L_] := MemberQ[{1, 2}, L] || (Message[MaeliEvolve::order]; False);
dataOK[L_] := Module[{f, cur = Lookup[$data, L, None], st},
   If[! StringQ[$MaeliEvolveDataDirectory], Message[MaeliEvolve::dir, $MaeliEvolveDataDirectory]; Return[False]];
   f = fileOf[L];
   If[AssociationQ[cur] && cur["File"] === f && AbsoluteTime[] - Lookup[$checked, L, 0] < 1, Return[True]];
   If[! FileExistsQ[f], Message[MaeliEvolve::nofile, f, L]; If[AssociationQ[cur], KeyDropFrom[$data, L]; dropCaches[L]]; Return[False]];
   st = stampOf[f]; $checked[L] = AbsoluteTime[];
   If[AssociationQ[cur] && cur["Stamp"] === st, Return[True]];
   KeyDropFrom[$data, L]; dropCaches[L];
   loadData[L, f, st]];
loadData[L_, f_, st_] := Module[{top, d, why, vars, red, resolve, comps, indep, idx, blockOf, posIn, nb},
   top = Quiet[Check[BinaryDeserialize[ReadByteArray[f]], $Failed]];
   why = Which[
     ! AssociationQ[top] || Lookup[top, "Format", None] =!= "MaeliEvolve data", "it is not a MaeliEvolve data file",
     Lookup[top, "FormatVersion", None] =!= $formatVersion, "its format version is " <> ToString[Lookup[top, "FormatVersion", None]] <> ", this package reads " <> ToString[$formatVersion],
     Lookup[top, "LoopOrder", None] =!= L, "it holds loop order " <> ToString[Lookup[top, "LoopOrder", None]] <> ", not " <> ToString[L],
     ! ByteArrayQ[Lookup[top, "Data", None]] || Hash[top["Data"], "CRC32"] =!= Lookup[top, "DataCRC32", None], "its data are damaged (CRC32)",
     True, None];
   If[why === None,
    d = Quiet[Check[BinaryDeserialize[top["Data"]], $Failed]];
    why = Which[! AssociationQ[d] || ! SubsetQ[Keys[d], {"LoopOrder", "TMin", "TRef", "TMax", "PieceEdges", "Degree", "Quantum", "Variables", "BlockOfVariable",
         "PositionInBlock", "BlockVariables", "Reduction", "Pieces"}], "its data are incomplete",
      d["LoopOrder"] =!= L, "its data hold loop order " <> ToString[d["LoopOrder"]],
      True, None]];
   If[why =!= None, Message[MaeliEvolve::badfile, f, why]; Return[False]];
   vars = d["Variables"];                                         (* {name, indices, "re" | "im"} *)
   idx = <||>;
   Do[With[{k = vars[[v, ;; 2]], part = vars[[v, 3]]}, idx[k] = Append[Lookup[idx, Key[k], <||>], part -> v]], {v, Length[vars]}];
   comps = Keys[idx];                                             (* independent components, in file order *)
   blockOf = d["BlockOfVariable"]; posIn = d["PositionInBlock"];
   If[! AllTrue[Values[idx], ! KeyExistsQ[#, "im"] || blockOf[[#["re"]]] === blockOf[[#["im"]]] &], Message[MaeliEvolve::badfile, f, "a component has its real and imaginary parts in different blocks"]; Return[False]];
   (* every accepted component -> <|"Rep" -> independent component, "Re" -> variable, "Im" -> variable or 0, "Conj" -> True if it is the conjugate|> *)
   resolve = Association[Function[r, {r[[1]], r[[2]]} -> With[{rep = {r[[1]], r[[3]]}},
        <|"Rep" -> rep, "Re" -> idx[rep]["re"], "Im" -> Lookup[idx[rep], "im", 0], "Conj" -> TrueQ[r[[4]]] && KeyExistsQ[idx[rep], "im"]|>]] /@ d["Reduction"]];
   If[! SubsetQ[Keys[resolve], comps], Message[MaeliEvolve::badfile, f, "its reduction table misses independent components"]; Return[False]];
   nb = Length /@ d["BlockVariables"];
   $data[L] = <|"File" -> f, "Stamp" -> st, "DataID" -> top["DataID"], "Meta" -> top["Meta"], "Top" -> KeyDrop[top, "Data"],
     "TMin" -> d["TMin"], "TRef" -> d["TRef"], "TMax" -> d["TMax"], "PieceEdges" -> d["PieceEdges"], "Degree" -> d["Degree"], "Quantum" -> d["Quantum"],
     "Cut" -> Lookup[d, "Cut", None], "Variables" -> vars, "Components" -> comps, "Index" -> idx, "Resolve" -> resolve,
     "BlockOf" -> blockOf, "PosIn" -> posIn, "BlockVariables" -> d["BlockVariables"], "nb" -> nb, "Pieces" -> d["Pieces"],
     "NPieces" -> Length[d["PieceEdges"]] - 1|>;
   True];

(* ======================================================================================================
   Scales and Chebyshev series.
   ====================================================================================================== *)
tol = 4.*^-15;     (* scales this close (in ln mu) to M_Z or an end of the range are taken to be it *)
realScaleQ[mu_] := NumericQ[mu] && Im[N[mu]] == 0 && N[mu] > 0;
tOf[L_, mu_] := Module[{m = $data[L], t},
   If[! realScaleQ[mu], Message[MaeliEvolve::scale, mu]; Return[$Failed]];
   t = Log[N[mu]];
   Which[Abs[t - m["TRef"]] <= tol, m["TRef"], Abs[t - m["TMin"]] <= tol, m["TMin"], Abs[t - m["TMax"]] <= tol, m["TMax"],
    t < m["TMin"] || t > m["TMax"], Message[MaeliEvolve::range, mu, Exp[m["TMin"]], Exp[m["TMax"]]]; $Failed,
    True, t]];
chebT[x_, n_] := Module[{T = ConstantArray[1., n + 1]}, If[n >= 1, T[[2]] = x]; Do[T[[k + 1]] = 2 x T[[k]] - T[[k - 1]], {k, 2, n}]; T];
pieceAt[e_, t_] := Clip[Length[Select[e, # <= t &]], {1, Length[e] - 1}];
localX[e_, p_, t_] := Clip[(2 t - e[[p]] - e[[p + 1]])/(e[[p + 1]] - e[[p]]), {-1., 1.}];

(* ======================================================================================================
   Pieces of W.  piece[L, b, p]: the entries of the block b of W on the Chebyshev piece p, decoded:
     "pos" -> {pos_1, ..., pos_kmax}   flat positions (j - 1) nb + m (column j, row m of W) of the entries with a
                                        coefficient of order k - 1, ascending,
     "vals" -> {vals_1, ...}           those coefficients,
     "cnt" -> {cnt_1, ...}             how many of them lie in each column j.
   wT[L, b, t]: W(t)^T of the block, dense.  luT, luN: its LU factorisations (luT solves W^T z = e, luN solves W y = r).
   ====================================================================================================== *)
piece[L_, b_, p_] := cached["piece", {L, b, p}, decode[L, b, p]];
decode[L_, b_, p_] := Module[{m = $data[L], nb, dpos, n, pl, pos, q, vals, kmax, cnts},
   nb = m["nb"][[b]];
   {dpos, n, pl} = BinaryDeserialize[m["Pieces"][{b, p}]];
   If[Length[dpos] == 0, Return[<|"kmax" -> 0, "pos" -> {}, "vals" -> {}, "cnt" -> {}|>]];
   pos = Accumulate[dpos]; q = Fold[#2 + 256 #1 &, Reverse[pl]]; vals = q m["Quantum"];
   kmax = Max[n]; cnts = Table[Total[UnitStep[n - k]], {k, kmax}];
   <|"kmax" -> kmax, "pos" -> Table[If[k == 1, pos, Pick[pos, UnitStep[n - k], 1]], {k, kmax}], "vals" -> TakeList[vals, cnts],
     "cnt" -> Table[BinCounts[Quotient[If[k == 1, pos, Pick[pos, UnitStep[n - k], 1]] - 1, nb] + 1, {1, nb + 1, 1}], {k, kmax}]|>];
wT[L_, b_, t_] := cached["wT", {L, b, t}, Module[{m = $data[L], nb, p, d, T, flat},
    nb = m["nb"][[b]]; p = pieceAt[m["PieceEdges"], t]; d = piece[L, b, p];
    T = chebT[localX[m["PieceEdges"], p, t], Max[d["kmax"] - 1, 0]];
    flat = ConstantArray[0., nb^2];
    Do[flat[[d["pos"][[k]]]] += T[[k]] d["vals"][[k]], {k, d["kmax"]}];
    Partition[flat, nb]]];
luT[L_, b_, t_] := cached["lu", {L, b, t, "T"}, LinearSolve[wT[L, b, t]]];
luN[L_, b_, t_] := cached["lu", {L, b, t, "N"}, LinearSolve[Transpose[wT[L, b, t]]]];
unitCols[nb_, rs_] := Module[{e = ConstantArray[0., {nb, Length[rs]}]}, Do[e[[rs[[i]], i]] = 1., {i, Length[rs]}]; e];

(* ======================================================================================================
   Entries of U(tf, ti) = W(tf)^-1 W(ti) within a block b (rs, cs: positions in the block).
   U(t, t) = 1 exactly; U(M_Z, ti) = W(ti); U(tf, M_Z) = W(tf)^-1.
   Few columns (cs at most $colsMax): all rows of those columns at once, U[:, cs] = W(tf)^-1 W(ti)[:, cs], kept ("cols").
   Otherwise whole rows, U[r, :] = (W(ti)^T W(tf)^-T e_r)^T, kept per pair of scales ("rows"); a missing row is computed
   together with the rows asked for recently, one or two at a time, in that block (up to $hotMax), so that a caller asking
   row by row at many pairs of scales (Maeli) pays one solve with many right-hand sides per pair of scales.
   ====================================================================================================== *)
$colsMax = 64; $hotMax = 300;
colsU[L_, b_, tf_, ti_, cs_] := cached["cols", {L, b, tf, ti, cs}, With[{tref = $data[L]["TRef"], nb = $data[L]["nb"][[b]]},
    Which[tf == ti, unitCols[nb, cs], tf == tref, Transpose[wT[L, b, ti][[cs]]], ti == tref, luN[L, b, tf][unitCols[nb, cs]],
     True, luN[L, b, tf][Transpose[wT[L, b, ti][[cs]]]]]]];
rowsU[L_, b_, tf_, ti_, rs_] := Module[{key = {L, b, tf, ti}, have, miss, batch, new, tref = $data[L]["TRef"], nb = $data[L]["nb"][[b]], hot},
   have = Replace[cacheGet["rows", key], _Missing -> <||>];
   miss = DeleteDuplicates[Select[rs, ! KeyExistsQ[have, #] &]];
   If[miss =!= {},
    hot = Lookup[$hot, Key[{L, b}], {}];
    batch = Join[miss, Take[Select[hot, ! KeyExistsQ[have, #] && ! MemberQ[miss, #] &], UpTo[Max[0, $hotMax - Length[miss]]]]];
    new = Which[
      tf == ti, IdentityMatrix[nb][[batch]] // N,
      tf == tref, Transpose[wT[L, b, ti][[All, batch]]],
      ti == tref, Transpose[luT[L, b, tf][unitCols[nb, batch]]],
      True, Transpose[wT[L, b, ti] . luT[L, b, tf][unitCols[nb, batch]]]];
    have = Join[have, AssociationThread[batch -> new]];
    cacheSet["rows", key, have];
    If[Length[rs] <= 8, $hot[{L, b}] = Take[DeleteDuplicates[Join[rs, hot]], UpTo[$hotMax]]]];
   have /@ rs];
subU[L_, b_, tf_, ti_, rs_, cs_] := If[Length[cs] <= $colsMax, colsU[L, b, tf, ti, cs][[rs]], #[[cs]] & /@ rowsU[L, b, tf, ti, rs]];

(* rows of W(tf)^-T for the rows rs of block b (columns of the result): the targets' vectors for the symbolic routes *)
xRows[L_, b_, tf_, rs_] := If[tf == $data[L]["TRef"], unitCols[$data[L]["nb"][[b]], rs], luT[L, b, tf][unitCols[$data[L]["nb"][[b]], rs]]];

(* Chebyshev coefficients, in t = ln(muI), of the entries [rs, cs] of U(tf, muI) = W(tf)^-1 W(muI) in block b: an array
   {pieces + 1, orders, Length[cs], Length[rs]}; orders = the largest number kept in the block.  Many columns: per piece the
   sparse matrix of the W_k^T stacked over the orders k (rows (k, j) hold the column j of W) times X; few columns: the
   entries of those columns of W directly.  The extra last "piece" holds, at order 0, the exact value at M_Z, where the
   numerical route takes W(M_Z) = 1 (the Chebyshev data give 1 only to the cut there); MaeliEvolveScaleFunction uses it
   for a high scale within tol of M_Z. *)
chebU[L_, b_, tf_, rs_, cs_] := Module[{m = $data[L], nb, X, np, kk, out, d, start, sa, prod, seg},
   nb = m["nb"][[b]]; np = m["NPieces"]; X = xRows[L, b, tf, rs];
   kk = Max[Table[piece[L, b, p]["kmax"], {p, np}], 1];
   out = ConstantArray[0., {np + 1, kk, Length[cs], Length[rs]}];
   Do[d = piece[L, b, p];
    If[d["kmax"] > 0,
     If[Length[cs] > $colsMax,
      (* matrix . matrix, not vector . SparseArray, which can crash the kernel *)
      sa = SparseArray[Automatic, {d["kmax"] nb, nb}, 0., {1, {Prepend[Accumulate[Join @@ d["cnt"]], 0], Partition[Mod[Join @@ d["pos"] - 1, nb] + 1, 1]}, Join @@ d["vals"]}];
      prod = sa . X;
      Do[out[[p, k]] = prod[[(k - 1) nb + cs]], {k, d["kmax"]}],
      Do[start = Prepend[Accumulate[d["cnt"][[k]]], 0];
       out[[p, k]] = Table[seg = start[[j]] + 1 ;; start[[j + 1]];
         If[start[[j + 1]] == start[[j]], ConstantArray[0., Length[rs]], d["vals"][[k]][[seg]] . X[[Mod[d["pos"][[k]][[seg]] - 1, nb] + 1]]], {j, cs}], {k, d["kmax"]}]]],
    {p, np}];
   out[[np + 1, 1]] = X[[cs]];                 (* U(tf, M_Z)[r, c] = (W(tf)^-T e_r)[c] *)
   Developer`ToPackedArray[out]];

(* ======================================================================================================
   Coefficients given by the caller.
   keyOf: {symbol name, indices}.  info: what the data know about it (Missing[] if nothing).
   ====================================================================================================== *)
keyOf[x_Symbol] := {SymbolName[x], {}};
keyOf[(h_Symbol)[i__Integer]] := {SymbolName[h], {i}};
keyOf[_] := $Failed;
info[L_, x_] := With[{k = keyOf[x]}, If[k === $Failed, Missing[], Lookup[$data[L]["Resolve"], Key[k], Missing[]]]];
ctxOf[x_Symbol] := Context[x];
ctxOf[(h_Symbol)[___]] := Context[h];
(* the caller's symbol of a component in the context ctx (created there if needed; the warning General::shdw that Mathematica
   gives when a name exists in another context on $ContextPath is not shown: the caller chose the context) *)
symIn[ctx_, {name_, ix_}] := Quiet[If[ix === {}, Symbol[ctx <> name], Symbol[ctx <> name] @@ ix], {General::shdw}];
nameString[{name_, ix_}] := name <> If[ix === {}, "", "[" <> StringRiffle[ToString /@ ix, ", "] <> "]"];
contextQ[c_] := StringQ[c] && StringMatchQ[c, RegularExpression["([A-Za-z$][A-Za-z0-9$]*`)+"]];

(* Source slots: <|"Syms" -> {...}, "Re" -> {...}, "Im" -> {...} (0: none), "ImSign" -> {...} (-1 for a conjugate)|>.
   A source s that is a dependent component standing for the independent c (s = c or s = Conjugate[c]) means: the
   coefficients at muI are given through s, so c is replaced by s (or Conjugate[s]) and the result is written in s.
   Naming the same independent variable twice is refused. *)
slotsAll[L_, ctx_] := Lookup[$plans, Key[{L, "all", ctx}], $plans[{L, "all", ctx}] = With[{m = $data[L]},
     <|"Syms" -> (symIn[ctx, #] & /@ m["Components"]), "Re" -> (m["Index"][#]["re"] & /@ m["Components"]),
       "Im" -> (Lookup[m["Index"][#], "im", 0] & /@ m["Components"]), "ImSign" -> ConstantArray[1, Length[m["Components"]]]|>]];
slotsOf[L_, srcs_List, syms_List] := Module[{inf, seen = <||>, k},
   inf = info[L, #] & /@ srcs;
   Do[If[MissingQ[inf[[i]]], Message[MaeliEvolve::nosrc, srcs[[i]]]; Return[$Failed, Module]];
    k = inf[[i]]["Rep"];
    If[KeyExistsQ[seen, k], Message[MaeliEvolve::dupsrc, srcs[[seen[k]]], srcs[[i]], nameString[k]]; Return[$Failed, Module]];
    seen[k] = i, {i, Length[srcs]}];
   <|"Syms" -> syms, "Re" -> (#["Re"] & /@ inf), "Im" -> (#["Im"] & /@ inf), "ImSign" -> (If[#["Conj"], -1, 1] & /@ inf)|>];

(* the multipliers of the source slots of the target t (an info record) for numerical scales, or their Chebyshev arrays:
   {mRe, mIm, sel}: mRe[[i]], mIm[[i]] the (complex) multipliers of Re and Im of the slot sel[[i]], for the slots in the block
   of the target.  real: only the real part of the target is wanted (then mRe, mIm are real). *)
slotMultipliers[L_, t_, slots_, tf_, ti_, real_] := Module[{m = $data[L], b, sel, rs, pRe, pIm, cplx, cs, P, V, vr, vi, sgnT, iRe, iIm, mRe, mIm},
   b = m["BlockOf"][[t["Re"]]];
   sel = Lookup[slotBlocks[L, slots], b, {}];
   If[sel === {}, Return[{{}, {}, {}}]];
   rs = If[real || t["Im"] == 0, {m["PosIn"][[t["Re"]]]}, m["PosIn"][[{t["Re"], t["Im"]}]]];
   pRe = m["PosIn"][[slots["Re"][[sel]]]];
   cplx = Flatten[Position[slots["Im"][[sel]], x_ /; x > 0, {1}, Heads -> False]];
   pIm = m["PosIn"][[slots["Im"][[sel[[cplx]]]]]];
   cs = If[real, pRe, Join[pRe, pIm]];
   V = If[ti === None, chebU[L, b, tf, rs, cs], subU[L, b, tf, ti, rs, cs]];
   (* V: {rows, cols} (numbers) or {pieces, orders, cols, rows} (Chebyshev); vr, vi: values for the real and imaginary row *)
   {vr, vi} = If[ti === None, {V[[All, All, All, 1]], If[Length[rs] == 2, V[[All, All, All, 2]], 0 V[[All, All, All, 1]]]},
     {V[[1]], If[Length[rs] == 2, V[[2]], 0 V[[1]]]}];
   sgnT = If[t["Conj"], -1, 1];                       (* Im(target) = -Im(c) when the target is Conjugate[c] *)
   If[ti === None, {vr, vi} = Transpose[#, {2, 3, 1}] & /@ {vr, vi}];      (* -> {cols, pieces, orders} *)
   iRe = Range[Length[pRe]]; iIm = Length[pRe] + Range[Length[pIm]];
   mRe = If[real, vr[[iRe]], vr[[iRe]] + I sgnT vi[[iRe]]];
   mIm = ConstantArray[0, Length[sel]];
   If[! real && cplx =!= {}, mIm = ReplacePart[mIm, Thread[cplx -> (slots["ImSign"][[sel[[cplx]]]] (vr[[iIm]] + I sgnT vi[[iIm]]))]]];
   {mRe, mIm, sel}];

(* the slots of each block: block -> positions in the slot list *)
slotBlocks[L_, slots_] := Lookup[$plans, Key[{L, "blocks", Hash[slots["Re"]]}], $plans[{L, "blocks", Hash[slots["Re"]]}] = PositionIndex[$data[L]["BlockOf"][[slots["Re"]]]]];
(* an exact zero (0, 0., 0. + 0. I, or an array of them) *)
zeroQ[x_?NumericQ] := x == 0;
zeroQ[x_List] := Max[Abs[Flatten[{x}]]] == 0;
realify[x_?NumericQ] := If[Im[x] == 0, Re[x], x];
realify[x_List] := If[Max[Abs[Im[Flatten[x]]]] == 0, Re[x], x];

(* the expression of the target from the slot multipliers.  Complex slot c with multipliers mRe of Re c and mIm of Im c:
   mRe Re c + mIm Im c = (mRe - I mIm)/2 c + (mRe + I mIm)/2 Conjugate[c]; a real slot: mRe c.  wrap: multiplier -> its form
   in the expression (a number, or MaeliEvolveScaleFunction[...][muI]). *)
assemble[slots_, {mRe_, mIm_, sel_}, real_, wrap_] := Total[Reap[
     Do[With[{s = slots["Syms"][[sel[[i]]]]},
       If[real || slots["Im"][[sel[[i]]]] == 0,
        If[! zeroQ[mRe[[i]]], Sow[wrap[realify[mRe[[i]]]] s]],
        With[{a = (mRe[[i]] - I mIm[[i]])/2, c = (mRe[[i]] + I mIm[[i]])/2},
         If[! zeroQ[a], Sow[wrap[realify[a]] s]];
         If[! zeroQ[c], Sow[wrap[realify[c]] Conjugate[s]]]]]],
      {i, Length[sel]}]][[2]], 2];
(* the same for numerical multipliers, in a few vector operations *)
realParts[v_] := Module[{w = v, r = Pick[Range[Length[v]], Unitize[Im[v]], 0]}, If[r =!= {}, w[[r]] = Re[v[[r]]]]; w];
assembleNumbers[slots_, {mRe_, mIm_, sel_}, real_] := Module[{syms = slots["Syms"][[sel]], cx, rl, a, c, nz},
   If[sel === {}, Return[0]];
   If[real, nz = Pick[Range[Length[sel]], Unitize[mRe], 1]; Return[Total[mRe[[nz]] syms[[nz]]]]];
   cx = Pick[Range[Length[sel]], Unitize[slots["Im"][[sel]]], 1]; rl = Pick[Range[Length[sel]], Unitize[slots["Im"][[sel]]], 0];
   a = (mRe[[cx]] - I mIm[[cx]])/2; c = (mRe[[cx]] + I mIm[[cx]])/2;
   Total[Join[
     With[{v = realParts[mRe[[rl]]]}, nz = Pick[Range[Length[rl]], Unitize[Abs[v]], 1]; v[[nz]] syms[[rl[[nz]]]]],
     With[{v = realParts[a]}, nz = Pick[Range[Length[cx]], Unitize[Abs[v]], 1]; v[[nz]] syms[[cx[[nz]]]]],
     With[{v = realParts[c]}, nz = Pick[Range[Length[cx]], Unitize[Abs[v]], 1]; v[[nz]] (Conjugate /@ syms[[cx[[nz]]]])]]]];

scaleFunction[L_, label_][arr_] := MaeliEvolveScaleFunction[<|"Coefficients" -> Developer`ToPackedArray[arr], "PieceEdges" -> $data[L]["PieceEdges"],
    "TRange" -> {$data[L]["TMin"], $data[L]["TMax"]}, "TRef" -> $data[L]["TRef"], "LoopOrder" -> L, "DataID" -> $data[L]["DataID"], "Label" -> label|>];

(* ======================================================================================================
   MaeliEvolve
   ====================================================================================================== *)
Options[MaeliEvolve] = {"RGLoopOrder" -> 2, "Sources" -> All, "SourceContext" -> Automatic};
optsOK[f_, opts_List] := With[{bad = Complement[Keys[Flatten[{opts}]], Keys[Options[f]]]}, bad === {} || (Message[MaeliEvolve::opts, bad, Keys[Options[f]]]; False)];
sourcesFor[L_, wc_, src_, ctxOpt_] := Module[{ctx},
   Which[
    src === All,
    ctx = If[ctxOpt === Automatic, ctxOf[wc], ctxOpt];
    If[! contextQ[ctx], Message[MaeliEvolve::ctx, ctxOpt]; Return[$Failed]];
    slotsAll[L, ctx],
    ListQ[src], slotsOf[L, src, src],
    True, Message[MaeliEvolve::srcopt, src]; $Failed]];
MaeliEvolve[wc_, muF_, muI : Except[_?OptionQ], opts : OptionsPattern[]] := Module[{L, t, slots, tf, ti, real = False, mult, label},
   If[! optsOK[MaeliEvolve, {opts}], Return[$Failed]];
   L = OptionValue["RGLoopOrder"];
   If[! orderOK[L] || ! dataOK[L], Return[$Failed]];
   t = info[L, wc];
   If[MissingQ[t], Message[MaeliEvolve::nowc, wc]; Return[$Failed]];
   If[! NumericQ[muF], Message[MaeliEvolve::symfinal, muF]; Return[$Failed]];
   tf = tOf[L, muF]; If[tf === $Failed, Return[$Failed]];
   If[NumericQ[muI], ti = tOf[L, muI]; If[ti === $Failed, Return[$Failed]], ti = None];
   slots = sourcesFor[L, wc, OptionValue["Sources"], OptionValue["SourceContext"]];
   If[slots === $Failed, Return[$Failed]];
   mult = slotMultipliers[L, t, slots, tf, ti, real];
   label = ToString[wc, InputForm] <> " at " <> ToString[muF] <> " GeV, L" <> ToString[L];
   If[ti === None, assemble[slots, mult, real, scaleFunction[L, label][#][muI] &], assembleNumbers[slots, mult, real]]];

(* ======================================================================================================
   MaeliEvolveMatrix: the batch primitive in real variables
   ====================================================================================================== *)
Options[MaeliEvolveMatrix] = {"RGLoopOrder" -> 2, "Sources" -> All, "SourceMap" -> None};
(* an item: c (its real part), {c, "Re"} or {c, "Im"} -> {variable, sign} (variable 0: identically zero) *)
itemVar[L_, x_, isSource_] := Module[{c, part, r},
   {c, part} = Replace[x, {{y_, p : ("Re" | "Im")} :> {y, p}, y_ :> {y, "Re"}}];
   r = info[L, c];
   If[MissingQ[r], If[isSource, Message[MaeliEvolve::nosrc, c], Message[MaeliEvolve::nowc, c]]; Return[$Failed]];
   Which[part === "Re", {r["Re"], 1},
    r["Im"] == 0, If[isSource, Message[MaeliEvolve::noim, c]; $Failed, {0, 1}],
    True, {r["Im"], If[r["Conj"], -1, 1]}]];
itemsVars[L_, items_, isSource_] := Module[{v = itemVar[L, #, isSource] & /@ items, seen = <||>},
   If[MemberQ[v, $Failed], Return[$Failed]];
   If[isSource, Do[If[KeyExistsQ[seen, v[[i, 1]]], Message[MaeliEvolve::dupsrc, items[[seen[v[[i, 1]]]]], items[[i]], With[{w = $data[L]["Variables"][[v[[i, 1]]]]}, w[[3]] <> " " <> nameString[w[[;; 2]]]]]; Return[$Failed, Module]];
      seen[v[[i, 1]]] = i, {i, Length[v]}]];
   v];
(* the real matrix U[rows, cols] (numbers) or its Chebyshev array {pieces, orders, rows, cols} (ti = None) *)
uMatrix[L_, tf_, ti_, rv_, cv_] := Module[{m = $data[L], bR, bC, res, kk, np = $data[L]["NPieces"]},
   bR = If[#[[1]] == 0, 0, m["BlockOf"][[#[[1]]]]] & /@ rv; bC = m["BlockOf"][[cv[[All, 1]]]];
   kk = If[ti === None, Max[Flatten[{1, Table[piece[L, b, p]["kmax"], {b, Intersection[DeleteCases[bR, 0], bC]}, {p, np}]}]], 0];
   res = If[ti === None, ConstantArray[0., {np + 1, kk, Length[rv], Length[cv]}], ConstantArray[0., {Length[rv], Length[cv]}]];
   Do[Module[{ri = Flatten[Position[bR, b]], ci = Flatten[Position[bC, b]], rs, cs, sub, sg},
      rs = m["PosIn"][[rv[[ri, 1]]]]; cs = m["PosIn"][[cv[[ci, 1]]]]; sg = Outer[Times, rv[[ri, 2]], cv[[ci, 2]]];
      If[ti === None,
       Module[{ru = DeleteDuplicates[rs], cu = DeleteDuplicates[cs], ir, ic},
        ir = Lookup[First /@ PositionIndex[ru], rs]; ic = Lookup[First /@ PositionIndex[cu], cs];
        sub = chebU[L, b, tf, ru, cu][[All, All, ic, ir]];                    (* {pieces, orders, cols, rows} *)
        res[[All, ;; Dimensions[sub][[2]], ri, ci]] = Map[# sg &, Transpose[sub, {1, 2, 4, 3}], {2}]],
       res[[ri, ci]] = subU[L, b, tf, ti, rs, cs] sg]],
    {b, Intersection[DeleteCases[bR, 0], bC]}];
   Developer`ToPackedArray[res]];
(* ------------------------------------------------------------------------------------------------------
   "SourceMap" -> M (for Maeli's engine): the rows contracted with a real matrix M of dimensions {2499, n},
   res[r, a] = Sum_j U[r, j] M[j, a], without forming U[rows, all variables].  A row lives in one block b, so only the rows of M
   of that block enter: Mb (nb x n, in the block's order).  With X = W(tf)^-T e_r (xRows):
     numbers:    res = (Mb^T W(ti)^T X)^T, three small products;  tf = ti: Mb[rows] exactly.
     Chebyshev:  per piece and order k, res_k = Mb^T W_k^T X, for the rows of ALL low scales of the call at once (their X joined),
                 so each piece is set up once per call, and written straight into the result (peak memory: the result plus little).  Two orders of multiplication, the cheaper is taken: the map first
                 (G = W_k Mb, dense nb x n, then G^T X) when n is at most the number of rows, the rows first otherwise.
   mapBlocks: per block <|"MT" -> Mb^T (sparse), "J" -> the rows of Mb with a non-zero entry, "MJ" -> Mb[J] (dense), "MTJ" -> Mb[J]^T (sparse)|>.
   ------------------------------------------------------------------------------------------------------ *)
mapOK[L_, M_] := With[{nv = Length[$data[L]["Variables"]]},
   (MatchQ[Dimensions[M], {nv, n_ /; n >= 1}] && If[Head[M] === SparseArray, VectorQ[Flatten[{M["NonzeroValues"], M["Background"]}], Internal`RealValuedNumericQ],
       MatrixQ[M, Internal`RealValuedNumericQ]]) || (Message[MaeliEvolve::srcmap, nv, If[ArrayQ[M], "an array of dimensions " <> ToString[Dimensions[M]], Short[M]]]; False)];
mapBlocks[L_, M_] := Module[{m = $data[L], S = SparseArray[N[M]]},
   Association[Table[Module[{vb = Flatten[Position[m["BlockOf"], b]], Mb, J},
       vb = vb[[Ordering[m["PosIn"][[vb]]]]]; Mb = S[[vb]];
       J = Flatten[Position[Normal[Unitize[Total[Abs[Mb], {2}]]], 1, {1}, Heads -> False]];
       b -> <|"MT" -> Transpose[Mb], "J" -> J, "MJ" -> If[J === {}, {}, Normal[Mb[[J]]]], "MTJ" -> If[J === {}, {}, Transpose[Mb[[J]]]]|>], {b, Length[m["nb"]]}]]];
(* Chebyshev coefficients of Mb^T W(mu)^T X in block b (X: nb x R), written into the array res {pieces + 1, orders, rows, n}
   (held: no copy of the large array is made): the rows pos of res get the columns ic of X, times the signs sg. *)
SetAttributes[chebMapInto, HoldFirst];
chebMapInto[res_, L_, b_, X_, mbb_, pos_, ic_, sg_] := Module[{m = $data[L], nb, np, d, sa, sub, J = mbb["J"], n, R = Dimensions[X][[2]]},
   nb = m["nb"][[b]]; np = m["NPieces"]; n = Length[mbb["MT"]];
   Do[d = piece[L, b, p];
    If[d["kmax"] > 0,
     (* rows (k, j) hold the column j of W_k, as in chebU; always SparseArray . matrix (see chebU) *)
     sa = SparseArray[Automatic, {d["kmax"] nb, nb}, 0., {1, {Prepend[Accumulate[Join @@ d["cnt"]], 0], Partition[Mod[Join @@ d["pos"] - 1, nb] + 1, 1]}, Join @@ d["vals"]}];
     Do[sub = sa[[(k - 1) nb + J]];                                   (* nJ x nb: [j, i] = W_k[i, j] for j in J *)
      res[[p, k, pos]] = sg Transpose[If[n <= R,
           Transpose[Normal[Transpose[sub] . mbb["MJ"]]] . X,         (* G = W_k[:, J] Mb[J] (nb x n), then G^T X *)
           Normal[mbb["MTJ"] . Normal[sub . X]]]][[ic]], {k, d["kmax"]}]],
    {p, np}];
   res[[np + 1, 1, pos]] = sg Transpose[Normal[mbb["MTJ"] . X[[J]]]][[ic]];]                    (* at M_Z: W = 1 exactly *)
numMap[L_, b_, tf_, ti_, rs_, mbb_] := With[{tref = $data[L]["TRef"]},
   Which[tf == ti, Normal[Transpose[mbb["MT"]][[rs]]],
    ti == tref, Transpose[Normal[mbb["MT"] . xRows[L, b, tf, rs]]],
    True, Transpose[Normal[mbb["MT"] . wT[L, b, ti]] . xRows[L, b, tf, rs]]]];
(* groups: {{tf, positions of its rows in the result, their {variable, sign}}, ...}; nR rows in all.
   Numbers {nR, n} (ti a number) or the Chebyshev array {pieces + 1, orders, nR, n} (ti = None). *)
mapMatrix[L_, groups_, ti_, mb_, n_, nR_] := Module[{m = $data[L], np = $data[L]["NPieces"], res, blocks, kk, perB},
   (* per block: {positions in the result, sign, tf, position in the block} of every row *)
   perB = GroupBy[Join @@ Table[With[{g = grp}, Table[If[g[[3, i, 1]] == 0, Nothing,
          {m["BlockOf"][[g[[3, i, 1]]]], g[[2, i]], g[[3, i, 2]], g[[1]], m["PosIn"][[g[[3, i, 1]]]]}], {i, Length[g[[2]]]}]], {grp, groups}], First -> Rest];
   blocks = Select[Sort[Keys[perB]], mb[#]["J"] =!= {} &];
   If[ti =!= None,
    res = ConstantArray[0., {nR, n}];
    Do[Module[{rows = perB[b]},
       KeyValueMap[Function[{tf, rr}, Module[{ru = DeleteDuplicates[rr[[All, 4]]], ir, sub},
           ir = Lookup[First /@ PositionIndex[ru], rr[[All, 4]]];
           sub = numMap[L, b, tf, ti, ru, mb[b]];
           res[[rr[[All, 1]]]] = rr[[All, 2]] sub[[ir]]]], GroupBy[rows, #[[3]] &]]], {b, blocks}];
    Return[Developer`ToPackedArray[res]]];
   kk = Max[Flatten[{1, Table[piece[L, b, p]["kmax"], {b, blocks}, {p, np}]}]];
   res = ConstantArray[0., {np + 1, kk, nR, n}];
   Do[Module[{rows = perB[b], cols, X, ic},
      (* the distinct (tf, row) of the block: one column of X each *)
      cols = DeleteDuplicates[rows[[All, {3, 4}]]];
      X = Join @@ KeyValueMap[Function[{tf, cc}, Transpose[xRows[L, b, tf, cc[[All, 2]]]]], GroupBy[cols, First]];      (* R x nb, in the order of the groups *)
      cols = Join @@ Values[GroupBy[cols, First]];
      ic = Lookup[First /@ PositionIndex[cols], rows[[All, {3, 4}]]];
      chebMapInto[res, L, b, Transpose[X], mb[b], rows[[All, 1]], ic, rows[[All, 2]]]],
    {b, blocks}];
   res];
(* the "Sources" / "SourceMap" options of MaeliEvolveMatrix: {"cols", cv} | {"map", blocks, n} | $Failed *)
sourceSpec[L_, opts_List] := Module[{src = OptionValue[MaeliEvolveMatrix, opts, "Sources"], map = OptionValue[MaeliEvolveMatrix, opts, "SourceMap"], cv},
   If[map =!= None,
    If[src =!= All, Message[MaeliEvolve::srcboth]; Return[$Failed]];
    If[! mapOK[L, map], Return[$Failed]];
    Return[{"map", mapBlocks[L, map], Dimensions[map][[2]]}]];
   cv = Which[src === All, allSourceItems[L], ListQ[src], itemsVars[L, src, True], True, Message[MaeliEvolve::srcopt, src]; $Failed];
   If[cv === $Failed, $Failed, {"cols", cv}]];
allSourceItems[L_] := Lookup[$plans, Key[{L, "allvars"}], $plans[{L, "allvars"}] = Transpose[{Range[Length[$data[L]["Variables"]]], ConstantArray[1, Length[$data[L]["Variables"]]]}]];
MaeliEvolveMatrix[targets_List, muF_, muI : Except[_?OptionQ], opts : OptionsPattern[]] := Module[{L, rv, spec, tf, ti, arr, label, nc, mat},
   If[! optsOK[MaeliEvolveMatrix, {opts}], Return[$Failed]];
   L = OptionValue["RGLoopOrder"];
   If[! orderOK[L] || ! dataOK[L], Return[$Failed]];
   If[! NumericQ[muF], Message[MaeliEvolve::symfinal, muF]; Return[$Failed]];
   rv = itemsVars[L, targets, False]; If[rv === $Failed, Return[$Failed]];
   spec = sourceSpec[L, {opts}]; If[spec === $Failed, Return[$Failed]];
   tf = tOf[L, muF]; If[tf === $Failed, Return[$Failed]];
   If[NumericQ[muI], ti = tOf[L, muI]; If[ti === $Failed, Return[$Failed]], ti = None];
   mat[t_] := If[spec[[1]] === "map", mapMatrix[L, {{tf, Range[Length[rv]], rv}}, t, spec[[2]], spec[[3]], Length[rv]], uMatrix[L, tf, t, rv, spec[[2]]]];
   nc = If[spec[[1]] === "map", spec[[3]], Length[spec[[2]]]];
   If[ti =!= None, mat[ti],
    arr = mat[None];
    label = ToString[Length[targets]] <> " x " <> ToString[nc] <> If[spec[[1]] === "map", " (source map)", ""] <> " at " <> ToString[muF] <> " GeV, L" <> ToString[L];
    scaleFunction[L, label][arr][muI]]];
(* (target, low scale) pairs: one row each *)
MaeliEvolveMatrix[pairs_List, muI : Except[_?OptionQ], opts : OptionsPattern[]] := Module[{L, spec, cv, rv, groups, tfs, res, ti, kk, parts, label},
   If[! optsOK[MaeliEvolveMatrix, {opts}], Return[$Failed]];
   If[! MatchQ[pairs, {{_, _?NumericQ} ..}], Message[MaeliEvolve::pairs]; Return[$Failed]];
   L = OptionValue["RGLoopOrder"];
   If[! orderOK[L] || ! dataOK[L], Return[$Failed]];
   rv = itemsVars[L, pairs[[All, 1]], False]; If[rv === $Failed, Return[$Failed]];
   spec = sourceSpec[L, {opts}]; If[spec === $Failed, Return[$Failed]];
   tfs = tOf[L, #] & /@ pairs[[All, 2]]; If[MemberQ[tfs, $Failed], Return[$Failed]];
   If[NumericQ[muI], ti = tOf[L, muI]; If[ti === $Failed, Return[$Failed]], ti = None];
   groups = GroupBy[Range[Length[pairs]], tfs[[#]] &];
   If[spec[[1]] === "map",
    res = mapMatrix[L, KeyValueMap[{#1, #2, rv[[#2]]} &, groups], ti, spec[[2]], spec[[3]], Length[pairs]];
    Return[If[ti =!= None, res,
      scaleFunction[L, ToString[Length[pairs]] <> " (target, low scale) pairs x " <> ToString[spec[[3]]] <> " (source map), L" <> ToString[L]][res][muI]]]];
   cv = spec[[2]];
   parts = KeyValueMap[{#2, uMatrix[L, #1, ti, rv[[#2]], cv]} &, groups];
   If[ti =!= None,
    res = ConstantArray[0., {Length[pairs], Length[cv]}]; Do[res[[pt[[1]]]] = pt[[2]], {pt, parts}]; res,
    kk = Max[Dimensions[#[[2]]][[2]] & /@ parts];
    res = ConstantArray[0., {$data[L]["NPieces"] + 1, kk, Length[pairs], Length[cv]}];
    Do[res[[All, ;; Dimensions[pt[[2]]][[2]], pt[[1]]]] = pt[[2]], {pt, parts}];
    label = ToString[Length[pairs]] <> " (target, low scale) pairs x " <> ToString[Length[cv]] <> " sources, L" <> ToString[L];
    scaleFunction[L, label][res][muI]]];

(* ======================================================================================================
   MaeliEvolveScaleFunction: a function of the high scale that carries its data
   ====================================================================================================== *)
sfQ[a_Association] := SubsetQ[Keys[a], {"Coefficients", "PieceEdges", "TRange"}];
sfQ[_] := False;
(* "Coefficients": {pieces + 1, orders, ...}; piece p covers PieceEdges[[p]] .. PieceEdges[[p + 1]] in t = ln(mu/GeV); the last
   entry holds the value at M_Z (t within tol of "TRef") at order 0.  Value: T(x) . Coefficients[[p]] with the Chebyshev
   polynomials T_0 .. T_{orders-1} at the local coordinate x of t in the piece. *)
MaeliEvolveScaleFunction[a_Association?sfQ][mu_?NumericQ] := Module[{t, e = a["PieceEdges"], tr = a["TRange"], c = a["Coefficients"], p},
   If[! realScaleQ[mu], Message[MaeliEvolve::scale, mu]; Return[Indeterminate]];
   t = Log[N[mu]];
   If[t < tr[[1]] - tol || t > tr[[2]] + tol, Message[MaeliEvolve::range, mu, Exp[tr[[1]]], Exp[tr[[2]]]]; Return[Indeterminate]];
   If[Length[c] == Length[e] && NumericQ[Lookup[a, "TRef", None]] && Abs[t - a["TRef"]] <= tol, Return[c[[-1, 1]]]];
   t = Clip[t, tr]; p = pieceAt[e, t];
   chebT[localX[e, p, t], Length[c[[p]]] - 1] . c[[p]]];
Format[MaeliEvolveScaleFunction[a_Association?sfQ]] := Row[{"MaeliEvolveScaleFunction[", Lookup[a, "Label", "-"], If[ArrayDepth[a["Coefficients"]] > 2, ", array " <> ToString[Dimensions[a["Coefficients"]][[3 ;;]]], ""], "]"}];

(* ------------------------------------------------------------------------------------------------------
   Derivatives.  f["D", n]: the scale function of d^n f / dt^n, t = ln(mu/GeV), by the Chebyshev
   derivative recurrence on each piece [a, b] (d_{k-1} = d_{k+1} + 2 k c_k from the top order down, d_0 halved; times
   2/(b - a) per derivative, since x = (2t - a - b)/(b - a)).  The result has no entry at M_Z: "Coefficients" {pieces,
   orders - n, ...} (at least one order); the evaluator then takes M_Z, a piece edge, from the piece on the side to which
   ln(mu) rounds (the two differ by the jump of the derivative there, as at every edge).  It keeps the other keys of f and
   records "Derivative" (the total order in t) and "BaseLabel".
   Derivative[n][f] (so that D works): d^n/dmu^n f(ln mu) = mu^-n Sum_{k=1..n} S1(n, k) f^(k)(t), S1 the Stirling numbers of
   the first kind (n = 1: f'/mu; n = 2: (f'' - f')/mu^2).  These are upvalues of MaeliEvolveScaleFunction and MaeliSMCoupling;
   Derivative itself is not touched.
   ------------------------------------------------------------------------------------------------------ *)
chebD1[c_, s_] := Module[{nn = Length[c] - 1, d},
   If[nn == 0, Return[0. c]];
   d = ConstantArray[0. c[[1]], nn + 2];
   Do[d[[k]] = d[[k + 2]] + 2 k c[[k + 1]], {k, nn, 1, -1}];
   d[[1]] = d[[1]]/2;
   s Take[d, nn]];
derivLabel[k_, base_] := If[k == 1, "d/dt", "d^" <> ToString[k] <> "/dt^" <> ToString[k]] <> " of " <> ToString[base] <> " (t = ln(mu/GeV))";
sfDerivative[a_, 0] := MaeliEvolveScaleFunction[a];
sfDerivative[a_, n_] := Module[{e = a["PieceEdges"], c = N[a["Coefficients"]], k0 = Lookup[a, "Derivative", 0], base = Lookup[a, "BaseLabel", Lookup[a, "Label", "-"]]},
   MaeliEvolveScaleFunction[Join[a, <|"Coefficients" -> Developer`ToPackedArray[Table[Nest[chebD1[#, 2/(e[[p + 1]] - e[[p]])] &, c[[p]], n], {p, Length[e] - 1}]],
      "Derivative" -> k0 + n, "BaseLabel" -> base, "Label" -> derivLabel[k0 + n, base]|>]]];
MaeliEvolveScaleFunction[a_Association?sfQ]["D", n_Integer?NonNegative] := sfDerivative[a, n];
MaeliEvolveScaleFunction[a_Association?sfQ]["D", n_] := (Message[MaeliEvolve::dorder, n]; $Failed);
MaeliEvolveScaleFunction /: Derivative[n_Integer?Positive][MaeliEvolveScaleFunction[a_Association?sfQ]] :=
  With[{w = Table[StirlingS1[n, k], {k, n}], fs = Table[sfDerivative[a, k], {k, n}], nn = n}, Function[Evaluate[Total[w Through[fs[#]]]/#^nn]]];

(* ======================================================================================================
   SM couplings.  $sm: the contents of MaeliEvolve_SM.wxf, read once, lazily,
   on first use, with the CRC32 check, and checked like the loop-order files (the path at every call, date and size at
   most once a second).  Independent of the loop-order files: MaeliSMCoupling works without them, and everything else
   works without this file.  A file is used only if it is a MaeliEvolve SM data file of format version 1 whose data pass
   the CRC32 recorded with them.
   Each coupling is a MaeliEvolveScaleFunction with "Coefficients" {pieces + 1, orders} (scalars) or {pieces + 1, orders, 3, 3}
   (complex matrices, from the 18 stored series of real and imaginary parts, column-major); the last entry
   holds, at order 0, the exact value at M_Z (for yt, yb,
   ytau the largest singular values of the input matrices).  The objects carry "Coupling" and "SMDataID".
   Single entries of the matrices (for the basis map at a symbolic scale): {"Gu", i, j}, and with a fourth
   element "Conjugate", "Re" or "Im", are scalar objects cut out of the matrix series (the same numbers), so that an entry
   stays unevaluated for a symbolic scale and has D like every other coupling.
   ====================================================================================================== *)
$smFormatVersion = 1;
$smNames = {"g", "gp", "gs", "lambda", "yt", "yb", "ytau", "Gu", "Gd", "Ge"};
$smLabels = <|"g" -> "g (SU(2) gauge coupling)", "gp" -> "gp (U(1) gauge coupling)", "gs" -> "gs (SU(3) gauge coupling)",
   "lambda" -> "lambda (Higgs quartic, V = lambda/2 (H^+ H)^2)", "yt" -> "yt (largest singular value of Gu)", "yb" -> "yb (largest singular value of Gd)",
   "ytau" -> "ytau (largest singular value of Ge)", "Gu" -> "Gu (up-quark Yukawa matrix)", "Gd" -> "Gd (down-quark Yukawa matrix)", "Ge" -> "Ge (charged-lepton Yukawa matrix)"|>;
$sm = None; $smChecked = 0; $smEntries = <||>;
smFile[] := FileNameJoin[{$MaeliEvolveDataDirectory, "MaeliEvolve_SM.wxf"}];
smOK[] := Module[{f, st},
   If[! StringQ[$MaeliEvolveDataDirectory], Message[MaeliEvolve::dir, $MaeliEvolveDataDirectory]; Return[False]];
   f = smFile[];
   If[AssociationQ[$sm] && $sm["File"] === f && AbsoluteTime[] - $smChecked < 1, Return[True]];
   If[! FileExistsQ[f], Message[MaeliEvolve::nosm, f]; $sm = None; $smEntries = <||>; Return[False]];
   st = stampOf[f]; $smChecked = AbsoluteTime[];
   If[AssociationQ[$sm] && $sm["Stamp"] === st, Return[True]];
   $sm = None; $smEntries = <||>;
   loadSM[f, st]];
loadSM[f_, st_] := Module[{top, d, why, np, ko},
   top = Quiet[Check[BinaryDeserialize[ReadByteArray[f]], $Failed]];
   why = Which[
     ! AssociationQ[top] || Lookup[top, "Format", None] =!= "MaeliEvolve SM data", "it is not a MaeliEvolve SM data file",
     Lookup[top, "FormatVersion", None] =!= $smFormatVersion, "its format version is " <> ToString[Lookup[top, "FormatVersion", None]] <> ", this package reads " <> ToString[$smFormatVersion],
     ! ByteArrayQ[Lookup[top, "Data", None]] || Hash[top["Data"], "CRC32"] =!= Lookup[top, "DataCRC32", None], "its data are damaged (CRC32)",
     True, None];
   If[why === None,
    d = Quiet[Check[BinaryDeserialize[top["Data"]], $Failed]];
    why = Which[
      ! AssociationQ[d] || ! SubsetQ[Keys[d], {"Degree", "TMin", "TRef", "TMax", "PieceEdges", "Series", "ValuesAtMZ", "SingularValueNames", "SingularValueSeries", "SingularValuesAtMZ"}],
      "its data are incomplete",
      np = Length[d["PieceEdges"]] - 1; ko = d["Degree"] + 1;
      ! (IntegerQ[ko] && Dimensions[d["Series"]] === {ko, np, 58} && Dimensions[d["SingularValueSeries"]] === {ko, np, 3} && Dimensions[d["ValuesAtMZ"]] === {58} &&
         Dimensions[d["SingularValuesAtMZ"]] === {3} && d["SingularValueNames"] === {"yt", "yb", "ytau"} &&
         AllTrue[Flatten[{d["Series"], d["SingularValueSeries"], d["ValuesAtMZ"], d["SingularValuesAtMZ"], d["PieceEdges"]}], Internal`RealValuedNumericQ]),
      "its data do not have the expected form",
      True, None]];
   If[why =!= None, Message[MaeliEvolve::badfile, f, why]; Return[False]];
   $sm = <|"File" -> f, "Stamp" -> st, "DataID" -> top["DataID"], "Meta" -> Lookup[top, "Meta", <||>], "Top" -> KeyDrop[top, "Data"], "Objects" -> smObjects[d, top["DataID"]]|>;
   True];
smObjects[d_, id_] := Module[{s = d["Series"], v = d["ValuesAtMZ"], sv = d["SingularValueSeries"], np, ko, sf, scalar, matrix},
   np = Length[d["PieceEdges"]] - 1; ko = d["Degree"] + 1;
   sf[name_, coeffs_] := MaeliEvolveScaleFunction[<|"Coefficients" -> Developer`ToPackedArray[coeffs], "PieceEdges" -> d["PieceEdges"], "TRange" -> {d["TMin"], d["TMax"]},
       "TRef" -> d["TRef"], "Coupling" -> name, "SMDataID" -> id, "Label" -> $smLabels[name] <> ", SM trajectory"|>];
   scalar[ser_, mz_] := Append[Transpose[ser], Prepend[ConstantArray[0., ko - 1], mz]];             (* {orders, pieces} and the value at M_Z -> {pieces + 1, orders} *)
   matrix[y_, k_] := With[{b = 4 + 18 (k - 1)}, Transpose[Partition[y[[b + 1 ;; b + 9]] + I y[[b + 10 ;; b + 18]], 3]]];   (* k = 1, 2, 3: Gu, Gd, Ge *)
   Association[
    Table[$smNames[[j]] -> sf[$smNames[[j]], scalar[s[[All, All, j]], v[[j]]]], {j, 4}],
    Table[$smNames[[4 + j]] -> sf[$smNames[[4 + j]], scalar[sv[[All, All, j]], d["SingularValuesAtMZ"][[j]]]], {j, 3}],
    Table[$smNames[[7 + k]] -> sf[$smNames[[7 + k]], Append[Table[matrix[s[[o, p]], k], {p, np}, {o, ko}], Prepend[ConstantArray[0. matrix[v, k], ko - 1], matrix[v, k]]]], {k, 3}]]];
(* the entry objects, made from the matrix objects when first asked for *)
smEntryQ[n_] := MatchQ[n, {"Gu" | "Gd" | "Ge", 1 | 2 | 3, 1 | 2 | 3} | {"Gu" | "Gd" | "Ge", 1 | 2 | 3, 1 | 2 | 3, "Conjugate" | "Re" | "Im"}];
smEntry[n_] := Lookup[$smEntries, Key[n], $smEntries[n] = Module[{a = First[$sm["Objects"][n[[1]]]], c, part = If[Length[n] == 4, n[[4]], None]},
     c = a["Coefficients"][[All, All, n[[2]], n[[3]]]];
     c = Switch[part, "Conjugate", Conjugate[c], "Re", Re[c], "Im", Im[c], _, c];
     MaeliEvolveScaleFunction[Join[a, <|"Coefficients" -> Developer`ToPackedArray[c], "Coupling" -> n,
        "Label" -> Switch[part, "Conjugate", "conjugate of ", "Re", "Re ", "Im", "Im ", _, ""] <> n[[1]] <> "[" <> ToString[n[[2]]] <> ", " <> ToString[n[[3]]] <> "], SM trajectory"|>]]]];
smNameQ[n_] := (StringQ[n] && MemberQ[$smNames, n]) || smEntryQ[n];
smObject[name_] := Which[! smNameQ[name], Message[MaeliEvolve::smname, name, $smNames]; $Failed, ! smOK[], $Failed, StringQ[name], $sm["Objects"][name], True, smEntry[name]];

(* a number for a numerical scale (Indeterminate with a message outside the range, for 0, negative or complex scales, as
   MaeliEvolveScaleFunction); unevaluated for a symbolic scale; $Failed with a message for an unknown name, a wrong number of
   arguments, or a missing or unusable file *)
MaeliSMCoupling[name_, mu_?NumericQ] := With[{sf = smObject[name]}, If[sf === $Failed, $Failed, sf[mu]]];
MaeliSMCoupling[name_, _] /; ! smNameQ[name] := (Message[MaeliEvolve::smname, name, $smNames]; $Failed);
MaeliSMCoupling[name_] := smObject[name];
MaeliSMCoupling[args___] /; ! MemberQ[{1, 2}, Length[{args}]] := (Message[MaeliEvolve::smargs, Length[{args}]]; $Failed);
MaeliSMCoupling /: Derivative[0, n_Integer?Positive][MaeliSMCoupling] := Function[{nm, mu}, With[{sf = MaeliSMCoupling[nm]}, If[sf === $Failed, $Failed, Derivative[n][sf][mu]]]];
(* a name that is a list ({"Gu", i, j}): D writes the derivative as Derivative[{0, 0, 0}, n] *)
MaeliSMCoupling /: Derivative[{0 ..}, n_Integer?Positive][MaeliSMCoupling] := Function[{nm, mu}, With[{sf = MaeliSMCoupling[nm]}, If[sf === $Failed, $Failed, Derivative[n][sf][mu]]]];

(* ======================================================================================================
   Warsaw <-> Mainz basis map.  $map: the contents of MaeliEvolve_Map.wxf (made from
   the symbolic map of arXiv:2601.19974 v2, Appendix A, at xi_rp = 1), read once, lazily, with the CRC32 check, and checked
   like the other files.  Independent of the loop-order files; the SM file is needed for a numerical scale only.
   The file holds four tables of terms over the 1356 independent components of each basis (the Mainz components are those of
   the Warsaw counterpart, under the names of "MainzNames"),
       target  <-  coefficient (rational) x monomial of SM couplings x (source or its complex conjugate):
     F0, F1:  C_W = F0 C_M + kappa F1 C_M,  kappa = 1/(16 Pi^2);  F1 has only the columns of the tensor coefficient MzCluqe;
     G0 = F0^-1,  H = G0 F1 G0:  first-order inverse  C_M = G0 C_W - kappa H C_W,
                                 exact inverse        C_M = G0 C_W - kappa H C_W/(1 - 8 kappa a3),  a3 = gs^2/12 - 25 gp^2/288 - 3 g^2/32
     (the Clequ3 row is (-1/8 + kappa a3) MzCluqe alone, so F1 G0 F1 = -8 a3 F1).
   MaeliChangeBasis works on the complex components: a complex target is Sum c V or c Conjugate[V], with the Yukawa entries as
   MaeliSMCoupling[{"Gu", i, j}, mu] and {"Gu", i, j, "Conjugate"} at a symbolic scale; a target that is real by its symmetries
   is Sum (Re c Re V -+ Im c Im V), with {"Gu", i, j, "Re"} and {"Gu", i, j, "Im"}, so that it is real term by term.
   MaeliBasisMatrix gives the same map on the 2499 real variables (Re of the 1356 components, then Im of the 1143 complex ones).
   ====================================================================================================== *)
$mapFormatVersion = 1;
(* the layout as a string written here (strings, integers, truth values, lists), so that no option of the session enters; its SHA-256 *)
bmEncode[x_String] := "\"" <> x <> "\""; bmEncode[x_Integer] := If[x < 0, "-", ""] <> IntegerString[Abs[x]]; bmEncode[True] = "T"; bmEncode[False] = "F";
bmEncode[x_List] := "{" <> StringRiffle[bmEncode /@ x, ","] <> "}"; bmEncode[_] := "?";
$mapLayoutID = "f8398c493c8bd41001e9d0f6a8e6b1f2a48fb2209195723238b5b3f965b15058";
$kappa = 1/(16 Pi^2);
$map = None; $mapChecked = 0;
(* the bases: Warsaw is the hub; every other basis has its prefix of names, its file and its own map to and from Warsaw.
   A further basis is an entry here, a file, and its routines; the argument checks and MaeliEvolveInfo read this list. *)
$bmBases = <|"Warsaw" -> <|"Hub" -> True|>, "Mainz" -> <|"Hub" -> False, "Prefix" -> "Mz", "File" -> "MaeliEvolve_Map.wxf"|>|>;
$bmBaseNames = Keys[$bmBases];
$bmDirections = Flatten[{"WarsawFrom" <> #, # <> "FromWarsaw"} & /@ Keys[Select[$bmBases, ! #["Hub"] &]]];
bmFile[] := FileNameJoin[{$MaeliEvolveDataDirectory, $bmBases["Mainz"]["File"]}];
bmOK[] := Module[{f, st},
   If[! StringQ[$MaeliEvolveDataDirectory], Message[MaeliEvolve::dir, $MaeliEvolveDataDirectory]; Return[False]];
   f = bmFile[];
   If[AssociationQ[$map] && $map["File"] === f && AbsoluteTime[] - $mapChecked < 1, Return[True]];
   If[! FileExistsQ[f], Message[MaeliEvolve::nomap, f]; $map = None; Return[False]];
   st = stampOf[f]; $mapChecked = AbsoluteTime[];
   If[AssociationQ[$map] && $map["Stamp"] === st, Return[True]];
   $map = None;
   loadMap[f, st]];
loadMap[f_, st_] := Module[{top, d, why, comps, cx, nc, nm, tb, mons, mzOf, compsM, idxW, red, res, heads, imVar, tabs},
   top = Quiet[Check[BinaryDeserialize[ReadByteArray[f]], $Failed]];
   why = Which[
     ! AssociationQ[top] || Lookup[top, "Format", None] =!= "MaeliEvolve map data", "it is not a MaeliEvolve map data file",
     Lookup[top, "FormatVersion", None] =!= $mapFormatVersion, "its format version is " <> ToString[Lookup[top, "FormatVersion", None]] <> ", this package reads " <> ToString[$mapFormatVersion],
     ! ByteArrayQ[Lookup[top, "Data", None]] || Hash[top["Data"], "CRC32"] =!= Lookup[top, "DataCRC32", None], "its data are damaged (CRC32)",
     True, None];
   If[why === None,
    d = Quiet[Check[BinaryDeserialize[top["Data"]], $Failed]];
    why = Which[
      ! AssociationQ[d] || ! SubsetQ[Keys[d], {"XiRP", "Components", "Complex", "MainzNames", "Reduction", "Monomials", "Coefficients", "A3", "Tables"}], "its data are incomplete",
      comps = d["Components"]; cx = d["Complex"]; nc = Length[comps]; nm = Length[d["Monomials"]]; tb = d["Tables"]; mons = None;
      ! (MatchQ[comps, {{_String, {___Integer}} ..}] && VectorQ[cx, MatchQ[0 | 1]] && Length[cx] == nc && MatchQ[d["MainzNames"], {{_String, _String, _String} ..}] &&
         MatchQ[d["Reduction"], {{_String, {___Integer}, {___Integer}, True | False} ..}] && MatchQ[d["A3"], {{"g" | "gp" | "gs", _Rational | _Integer} ..}] &&
         MatchQ[d["Monomials"], {{{"g" | "gp" | "gs" | "lambda" | "Gu" | "Gd" | "Ge", _Integer, _Integer, 0 | 1, _Integer} ...} ..}] &&
         VectorQ[d["Coefficients"], MatchQ[_Rational | _Integer]] && AssociationQ[tb] && Sort[Keys[tb]] === {"F0", "F1", "G0", "H"} &&
         AllTrue[Values[tb], MatchQ[Dimensions[#], {5, _}] && VectorQ[Flatten[#], IntegerQ] && Min[#] >= 0 && Max[#[[1]]] <= nc && Min[#[[1]]] >= 1 && Max[#[[2]]] <= nc && Min[#[[2]]] >= 1 &&
             Max[#[[3]]] <= 1 && Max[#[[4]]] <= Length[d["Coefficients"]] && Min[#[[4]]] >= 1 && Max[#[[5]]] <= nm && Min[#[[5]]] >= 1 &]),
      "its data do not have the expected form",
      d["XiRP"] =!= 1, "it is made for xi_rp = " <> ToString[d["XiRP"]] <> ", this package uses 1",
      (* the layout the package and its users rely on: 1356 components, 1143 of them complex (2499 real variables), each once; one Mainz name per Warsaw
         head; every reduction record points at a stored component; Yukawa entries with indices 1..3, the other couplings without *)
      nc =!= 1356 || Total[cx] =!= 1143 || ! DuplicateFreeQ[comps], "its component list is not that of the 2499 variables",
      ! (DuplicateFreeQ[d["MainzNames"][[All, 1]]] && DuplicateFreeQ[d["MainzNames"][[All, 2]]] && Sort[d["MainzNames"][[All, 1]]] === Union[comps[[All, 1]]] &&
         Intersection[d["MainzNames"][[All, 1]], d["MainzNames"][[All, 2]]] === {}), "its name table does not match its components",
      ! (SubsetQ[comps, d["Reduction"][[All, {1, 3}]]] && DuplicateFreeQ[d["Reduction"][[All, {1, 2}]]] && SubsetQ[d["Reduction"][[All, {1, 2}]], comps] &&
         AllTrue[d["Reduction"], Length[#[[2]]] == Length[#[[3]]] && (#[[2]] === {} || 1 <= Min[#[[2]]] <= Max[#[[2]]] <= 3) &]), "its table of dependent components is not consistent with its components",
      (* the layout is a convention of this package, not data: the ordered components, their reality, the names and the records of the dependent
         components must be exactly those the package was written for *)
      Hash[bmEncode[{comps, cx, d["MainzNames"], d["Reduction"]}], "SHA256", "HexString"] =!= $mapLayoutID, "its variables, names or dependent components are not those of this package",
      (* a factor to the power zero is dropped *)
      mons = DeleteCases[#, {_, _, _, _, 0}] & /@ d["Monomials"];
      ! AllTrue[Flatten[mons, 1], If[MemberQ[{"Gu", "Gd", "Ge"}, #[[1]]], #[[5]] >= 1 && 1 <= #[[2]] <= 3 && 1 <= #[[3]] <= 3, #[[2]] == 0 && #[[3]] == 0 && #[[4]] == 0] &],
      "its coupling monomials are not valid",
      True, None]];
   If[why =!= None, Message[MaeliEvolve::badfile, f, why]; Return[False]];
   mzOf = Association[(#[[1]] -> #[[2]]) & /@ d["MainzNames"]];
   compsM = {mzOf[#[[1]]], #[[2]]} & /@ comps;
   idxW = AssociationThread[comps -> Range[nc]];
   red = Select[d["Reduction"], KeyExistsQ[idxW, {#[[1]], #[[3]]}] &];
   res[ren_] := Association[Function[r, {ren[r[[1]]], r[[2]]} -> With[{i = idxW[{r[[1]], r[[3]]}]}, <|"Rep" -> i, "Conj" -> TrueQ[r[[4]]] && cx[[i]] == 1|>]] /@ red];
   heads = Association[(#[[1]] -> Length[#[[2]]]) & /@ comps];
   imVar = cx (nc + Accumulate[cx]);
   tabs = Map[<|"T" -> #[[1]], "S" -> #[[2]], "C" -> #[[3]], "Coef" -> d["Coefficients"][[#[[4]]]], "Mono" -> #[[5]], "BySource" -> PositionIndex[#[[2]]]|> &, tb];
   $map = <|"File" -> f, "Stamp" -> st, "DataID" -> top["DataID"], "Meta" -> Lookup[top, "Meta", <||>], "Top" -> KeyDrop[top, "Data"],
     "Comps" -> <|"Warsaw" -> comps, "Mainz" -> compsM|>, "Complex" -> cx, "ImVar" -> imVar, "NVar" -> nc + Total[cx],
     "Resolve" -> <|"Warsaw" -> res[Identity], "Mainz" -> res[mzOf]|>, "Heads" -> <|"Warsaw" -> heads, "Mainz" -> KeyMap[mzOf, heads]|>,
     "MainzNames" -> d["MainzNames"], "Monomials" -> mons, "A3" -> d["A3"], "Tables" -> tabs|>;
   True];

(* an expression that can stand for a number.  Refused: a list, string, rule, association, array object, truth value, relation or logical
   expression, Null, an infinity or Indeterminate at top level, and an expression that becomes a list when a Yukawa matrix in it is written out (the bare
   matrix MaeliSMCoupling["Gu", mu]; its trace or determinant is a scalar).  An infinity inside (a limit of a sum) is no reason to refuse. *)
$bmProbe = Array[bmP, {3, 3}];
bmScalarQ[e_] := ! MatchQ[e, _List | _String | _Rule | _RuleDelayed | _Association | _SparseArray | _ByteArray | True | False | Null | _DirectedInfinity | Indeterminate | _Missing | $Failed |
      _Greater | _Less | _GreaterEqual | _LessEqual | _Equal | _Unequal | _Inequality | _And | _Or | _Not | _Element] && FreeQ[e, Indeterminate] &&
   (FreeQ[e, MaeliSMCoupling | MaeliEvolveScaleFunction] ||
    ! ListQ[Quiet[e /. {HoldPattern[MaeliSMCoupling["Gu" | "Gd" | "Ge", _]] :> $bmProbe, (MaeliEvolveScaleFunction[a_Association] /; ArrayDepth[Lookup[a, "Coefficients", {}]] > 2)[_] :> $bmProbe}]]);
(* the scale: {"num", mu} (a positive real within the range of the SM data), {"sym", mu}, or $Failed with a message *)
bmScale[mu_] := Module[{sf, tr, t},
   If[! NumericQ[mu], Return[If[! bmScalarQ[mu], Message[MaeliEvolve::scale, mu]; $Failed, {"sym", mu}]]];
   If[! realScaleQ[mu], Message[MaeliEvolve::scale, mu]; Return[$Failed]];
   sf = smObject["g"]; If[sf === $Failed, Return[$Failed]];
   tr = First[sf]["TRange"]; t = Log[N[mu]];
   If[t < tr[[1]] - tol || t > tr[[2]] + tol, Message[MaeliEvolve::range, mu, Exp[tr[[1]]], Exp[tr[[2]]]]; Return[$Failed]];
   {"num", N[mu]}];
(* the monomials: numbers for a numerical scale (complex), forms for a symbolic one *)
bmCouplings[mu_] := AssociationMap[smObject[#][mu] &, {"g", "gp", "gs", "lambda", "Gu", "Gd", "Ge"}];
atomNum[cv_, {nm_, p_, r_, c_, pw_}] := If[p == 0, cv[nm], If[c == 1, Conjugate[cv[nm][[p, r]]], cv[nm][[p, r]]]]^pw;
monoNumbers[cv_] := (Times @@ (atomNum[cv, #] & /@ #)) & /@ $map["Monomials"];
atomSym[mu_, {nm_, p_, r_, c_, pw_}] := If[p == 0, MaeliSMCoupling[nm, mu], MaeliSMCoupling[If[c == 1, {nm, p, r, "Conjugate"}, {nm, p, r}], mu]]^pw;
atomReIm[mu_, {nm_, p_, r_, c_, pw_}] := If[p == 0, MaeliSMCoupling[nm, mu]^pw,
   (MaeliSMCoupling[{nm, p, r, "Re"}, mu] + If[c == 1, -I, I] MaeliSMCoupling[{nm, p, r, "Im"}, mu])^pw];
(* without a scale: the couplings as symbols of the caller, $bmInertSym = <|"g" -> g, ..., "lambda" -> \[Lambda], "Gu" -> Gu, ...|>,
   set for the duration of a call; $bmInertYuk: the three Yukawa heads *)
$bmInertSym = <||>; $bmInertYuk = {};
$bmCoupNames = {"g" -> "g", "gp" -> "gp", "gs" -> "gs", "lambda" -> "\[Lambda]", "Gu" -> "Gu", "Gd" -> "Gd", "Ge" -> "Ge"};
atomInert[{nm_, p_, r_, c_, pw_}] := If[p == 0, $bmInertSym[nm], If[c == 1, Conjugate[$bmInertSym[nm][p, r]], $bmInertSym[nm][p, r]]]^pw;
atomInertRI[{nm_, p_, r_, c_, pw_}] := If[p == 0, $bmInertSym[nm]^pw, (Re[$bmInertSym[nm][p, r]] + If[c == 1, -I, I] Im[$bmInertSym[nm][p, r]])^pw];
(* the factor of the complex-conjugate monomial *)
atomFlip[{nm_, p_, r_, c_, pw_}] := {nm, p, r, 1 - c, pw};
(* real and imaginary part of a product of forms that are real apart from explicit complex numbers.  The forms are written at the placeholder
   scale bmS while this is done, so that a complex number inside the caller's scale expression is never touched *)
reOf[e_] := Expand[e] /. z_Complex :> Re[z];
(* ------------------------------------------------------------------------------------------------------
   Values given by the caller: complex conjugate, reality, real and imaginary parts.
   Rule: nothing is conjugated unless the step is an identity for all values the assumptions allow; what cannot be decided stays inside Conjugate,
   which is right once numbers are put in.
   1. Tokens.  The coupling forms in a value are replaced by tokens, so that nothing reaches into a scale argument or the data of an object:
      bmZ[k]  a Yukawa entry (or its n-th scale derivative); its "Conjugate", "Re", "Im" forms are Conjugate, Re, Im of the token;
      bmR[k]  a real coupling or its derivative;  bmW[k]  anything else of the package (a matrix, an object of another file): complex, opaque;
      bmU[k]  an expression with a head of the caller's (c[1, 2], f[x], Subscript[c, 1]): never entered; real with rp True, complex with rp False.
   2. The conjugate (bmConj): numbers; symbols real (rp True) or Conjugate[s] (rp False); Re, Im, Abs, Arg real; Conjugate[e] gives e; through sums,
      products, integer powers, E^x, positive-number^x and the functions of $bmReflect (entire or meromorphic and real on the real axis, so that
      conj f(z) = f(conj z) everywhere).  Anything else (Log, roots, PolyLog, inverse functions, If, ...): Refine[Conjugate[...]] with the real tokens
      and symbols declared real and the caller's $Assumptions (Assuming[x > 0, ...]); what Refine leaves stays inside Conjugate.
   3. Real and imaginary part for the components that are real by symmetry: with bmZ = bmA + I bmB (real tokens, the "Re" and "Im" forms) the
      expanded (e + conj e)/2 and (e - conj e)/(2 I) are used if they hold no complex number and no Conjugate (so the result is real term by term
      and has a scale derivative); otherwise Re[value], Im[value].
   4. Reality of a value for a component that is real by its symmetries: "real" if e = conj e identically (after Expand); "not real" if conj e is
      fully decided and differs (the value is then refused); otherwise undecided: the caller's statement.
   ------------------------------------------------------------------------------------------------------ *)
$bmRealNames = {"g", "gp", "gs", "lambda", "yt", "yb", "ytau"};
$bmPositiveNames = {"g", "gp", "gs", "yt", "yb", "ytau"};
$bmReflect = Sin | Cos | Tan | Cot | Sec | Csc | Sinh | Cosh | Tanh | Coth | Sech | Csch | Exp | Gamma | Zeta | Erf | Erfc;
$bmIndexHeads = {Subscript, Superscript, Subsuperscript, Indexed, OverHat, OverTilde};
$bmOwnHeads = {bmZ, bmR, bmW, bmU, bmA, bmB, MaeliSMCoupling, MaeliEvolveScaleFunction};
SetAttributes[{bmUserQ, bmUserHeadQ}, HoldAllComplete];
bmUserQ[h_[___]] := bmUserHeadQ[h]; bmUserQ[_] := False;
bmUserHeadQ[h_Symbol] := (Context[h] =!= "System`" && ! MemberQ[$bmOwnHeads, Unevaluated[h]]) || MemberQ[$bmIndexHeads, Unevaluated[h]];
(* a compound head: a derivative of a function of the caller's (f'[x]), or a head built on a symbol of the caller's (f[1][x]); an object of the
   system applied to arguments (an InterpolatingFunction) is not the caller's and stays inside Conjugate *)
bmUserHeadQ[Derivative[__][h_]] := bmUserHeadQ[h];
bmUserHeadQ[h_[___]] := bmUserHeadQ[h]; bmUserHeadQ[_] := False;
bmEntryNameQ[y_, i_, j_] := MemberQ[{"Gu", "Gd", "Ge"}, y] && MatchQ[{i, j}, {1 | 2 | 3, 1 | 2 | 3}];
(* the form of a coupling: MaeliSMCoupling[name, s] itself, or for n > 0 the object of its n-th derivative in ln(s) applied to s *)
bmForm[{y_, i_, j_}, 0, "inert"] := $bmInertSym[y][i, j];
bmForm[{y_, i_, j_, part_}, 0, "inert"] := Switch[part, "Conjugate", Conjugate, "Re", Re, "Im", Im][$bmInertSym[y][i, j]];
bmForm[name_, 0, s_] := MaeliSMCoupling[name, s];
bmForm[name_, n_, s_] := sfDerivative[First[smObject[name]], n][s];
bmTokens[v_] := Module[{fw = <||>, n = 0, id, e, ent, obj},
   id[key_] := Lookup[fw, Key[key], n++; fw[key] = n];
   ent[y_, i_, j_, part_, k_, s_] := With[{t = bmZ[id[{"Z", y, i, j, k, s}]]}, Switch[part, "Conjugate", Conjugate[t], "Re", Re[t], "Im", Im[t], _, t]];
   (* an object applied to a scale: of this package's SM data if it is the object the package would make now *)
   obj[a_, s_, whole_] := Module[{cp = Lookup[a, "Coupling", None], k = Lookup[a, "Derivative", 0]},
     Which[
      ! (IntegerQ[k] && k >= 0 && (MemberQ[$bmRealNames, cp] || MatchQ[cp, {y_, i_, j_, ___} /; bmEntryNameQ[y, i, j]])) || Quiet[sfDerivative[First[smObject[cp]], k]] =!= MaeliEvolveScaleFunction[a],
      bmW[id[{"W", HoldComplete[whole]}]],
      StringQ[cp], bmR[id[{"R", cp, k, s}]],
      True, ent[cp[[1]], cp[[2]], cp[[3]], If[Length[cp] == 4, cp[[4]], None], k, s]]];
   (* With[{t = ...}, t /; True]: the token is made before it is put in, also where the value holds its parts unevaluated (a branch of If) *)
   (* one traversal, the caller's own expressions first: they are stored as given, with whatever they hold *)
   e = v /. {
      (* without a scale: a Yukawa entry written as a symbol of the caller is the coupling, a complex number whatever "RealParameters" says *)
      (h_Symbol)[i_Integer, j_Integer] /; MemberQ[$bmInertYuk, Unevaluated[h]] && MatchQ[{i, j}, {1 | 2 | 3, 1 | 2 | 3}] :>
        With[{t = bmZ[id[{"Z", First[Keys[Select[$bmInertSym, # === h &]]], i, j, 0, "inert"}]]}, t /; True],
      c_?bmUserQ :> With[{t = bmU[id[{"U", HoldComplete[c]}]]}, t /; True],
      HoldPattern[MaeliSMCoupling[{y_String, i_Integer, j_Integer}, s_]] /; bmEntryNameQ[y, i, j] :> With[{t = ent[y, i, j, None, 0, s]}, t /; True],
      HoldPattern[MaeliSMCoupling[{y_String, i_Integer, j_Integer, part : ("Conjugate" | "Re" | "Im")}, s_]] /; bmEntryNameQ[y, i, j] :> With[{t = ent[y, i, j, part, 0, s]}, t /; True],
      HoldPattern[MaeliSMCoupling[nm_String, s_]] /; MemberQ[$bmRealNames, nm] :> With[{t = bmR[id[{"R", nm, 0, s}]]}, t /; True],
      c : HoldPattern[MaeliEvolveScaleFunction[a_Association][s_]] :> With[{t = obj[a, s, c]}, t /; True],
      c : (HoldPattern[MaeliSMCoupling[___]] | HoldPattern[(_MaeliEvolveScaleFunction)[___]] | HoldPattern[Derivative[__][MaeliSMCoupling][___]]) :> With[{t = bmW[id[{"W", HoldComplete[c]}]]}, t /; True]};
   {e, Association[(#[[2]] -> #[[1]]) & /@ Normal[fw]]}];
(* the rules that put the forms back: explicit rules, so that they also work inside a held branch (If, Piecewise) *)
bmUntokenRules[bk_] := Flatten[KeyValueMap[Function[{k, q}, Switch[q[[1]],
      "Z", With[{f = Function[part, bmForm[If[part === None, q[[2 ;; 4]], Append[q[[2 ;; 4]], part]], q[[5]], q[[6]]]]},
       {Conjugate[bmZ[k]] -> f["Conjugate"], Re[bmZ[k]] -> f["Re"], Im[bmZ[k]] -> f["Im"], bmZ[k] -> f[None], bmA[k] -> f["Re"], bmB[k] -> f["Im"]}],
      "R", {bmR[k] -> bmForm[q[[2]], q[[3]], q[[4]]]},
      _, {Replace[q[[2]], HoldComplete[c_] :> (HoldPattern[(bmW | bmU)[k]] :> c)]}]], bk]];
(* rs: symbols that are real whatever rp says (those of the scales); asOf[x]: the assumptions for the parameters in x *)
$bmMemo = <||>;
bmRefineConj[x_, as_] := Lookup[$bmMemo, Key[{x, as}], $bmMemo[{x, as}] = Quiet[TimeConstrained[Refine[Conjugate[x], as], 2, Conjugate[x]]]];
bmConj[rp_, rs_, asOf_][e_] := Module[{c},
   c[x_] := Which[
     NumericQ[x], Conjugate[x],
     AtomQ[x], If[rp || Head[x] =!= Symbol || MemberQ[rs, x], x, Conjugate[x]],
     MatchQ[x, _bmR | _bmA | _bmB | (Re | Im | Abs | Arg)[_]], x,
     MatchQ[x, _bmU], If[rp, x, Conjugate[x]],
     MatchQ[x, _bmZ | _bmW], Conjugate[x],
     MatchQ[x, Conjugate[_]], First[x],
     MatchQ[x, _Plus | _Times], c /@ x,
     MatchQ[x, Power[_, _Integer]], Power[c[x[[1]]], x[[2]]],
     MatchQ[x, Power[b_ /; b === E || (NumericQ[b] && TrueQ[Quiet[Positive[b]]]), _]], Power[x[[1]], c[x[[2]]]],
     MatchQ[x, ($bmReflect)[_]], Head[x][c[x[[1]]]],
     True, bmRefineConj[x, asOf[x]]];
   c[e]];
bmSymbols[e_] := Union[Cases[e, x_Symbol /; Context[x] =!= "System`", {0, Infinity}]];
(* <|"Conj", "Re", "Im", "Real" (True, False or Undecided), "RealForm" (the value as a real expression)|> of a value that is not a number.
   scales: the scale of the call if it is symbolic.  It and the scales of the coupling forms in the value are positive, their symbols real. *)
bmValueParts[v_, rp_, scales_List, reals_List : {}] := Module[{e, bk, back, scl, rs, pos, asOf, cj, eR, n0, n1, d, real, rePart, imPart, clean, conj},
   {e, bk} = bmTokens[v]; back = bmUntokenRules[bk];
   scl = DeleteCases[Union[scales, Cases[Values[bk], {"Z" | "R", ___, sx_} :> sx]], _?NumericQ | "inert"]; rs = Join[bmSymbols[scl], reals];
   pos = Association[KeyValueMap[If[#2[[1]] === "R" && #2[[3]] === 0 && MemberQ[$bmPositiveNames, #2[[2]]], bmR[#1] -> True, Nothing] &, bk]];
   asOf[x_] := With[{sy = bmSymbols[x], tk = Union[Cases[x, _bmR | _bmA | _bmB | If[rp, _bmU, Nothing], {0, Infinity}]]},
     And @@ Join[Element[#, Reals] & /@ Join[tk, If[rp, sy, Intersection[sy, rs]]], (# > 0) & /@ Select[tk, KeyExistsQ[pos, #] &], (# > 0) & /@ Select[scl, SubsetQ[sy, bmSymbols[#]] &], {$Assumptions}]];
   conj = bmConj[rp, rs, asOf];
   eR = e /. {Conjugate[bmZ[k_]] :> bmA[k] - I bmB[k], Re[bmZ[k_]] :> bmA[k], Im[bmZ[k_]] :> bmB[k], bmZ[k_] :> bmA[k] + I bmB[k]};
   cj = conj[e]; n0 = conj[eR]; n1 = conj[n0];
   clean[x_] := FreeQ[x, _Complex | Conjugate];
   d = n1 - n0; If[d =!= 0, d = Expand[d]];
   (* real: the value equals its conjugate identically; not real: the conjugate is fully decided and differs; else undecided.  No numerical test. *)
   real = Which[d === 0, True, ! FreeQ[{n0, n1}, Conjugate], Undecided, True, False];
   (* a value without complex pieces that equals its conjugate as it stands is used as given: expanding it could cost precision *)
   If[n1 === n0 && FreeQ[e, _Complex | _bmZ | _bmW | Conjugate], Return[<|"Conj" -> (cj /. back), "Real" -> True, "Re" -> v, "Im" -> 0, "RealForm" -> v|>]];
   rePart = Expand[(n1 + n0)/2]; imPart = Expand[(n1 - n0)/(2 I)];
   <|"Conj" -> (cj /. back), "Real" -> real,
     "Re" -> If[clean[rePart], rePart /. back, Re[v]], "Im" -> If[clean[imPart], imPart /. back, Im[v]],
     "RealForm" -> Which[FreeQ[e, _Complex | _bmZ | _bmW | Conjugate], v, real === True && clean[rePart], rePart /. back, True, v]|>];
a3Of[val_] := Total[(#[[2]] val[#[[1]]]^2) & /@ $map["A3"]];

(* the real matrix of a table for the monomial values mv: entries of Re and Im rows against Re and Im columns *)
bmRealMatrix[tab_, mv_] := Module[{c = N[tab["Coef"]] mv[[tab["Mono"]]], cr, ci, sg, ti = tab["T"], sj = tab["S"], tI, sI, imVar = $map["ImVar"], n = $map["NVar"],
    rows, cols, vals, keep, ord, key, len},
   cr = Re[c]; ci = Im[c]; sg = 1 - 2 tab["C"]; tI = imVar[[ti]]; sI = imVar[[sj]];
   rows = Join[ti, ti, tI, tI]; cols = Join[sj, sI, sj, sI]; vals = Join[cr, -sg ci, ci, sg cr];
   keep = Pick[Range[Length[vals]], Unitize[rows cols] Unitize[vals], 1];
   If[keep === {}, Return[SparseArray[{}, {n, n}, 0.]]];
   rows = rows[[keep]]; cols = cols[[keep]]; vals = vals[[keep]];
   key = (rows - 1) n + cols; ord = Ordering[key]; key = key[[ord]]; vals = vals[[ord]];
   len = Length /@ Split[key];
   vals = Total /@ TakeList[vals, len]; key = key[[Accumulate[len]]];
   SparseArray[Transpose[{Quotient[key - 1, n] + 1, Mod[key - 1, n] + 1}] -> vals, {n, n}, 0.]];

Options[MaeliBasisMatrix] = {"MapOrder" -> 1, "Inverse" -> "Exact"};
bmOptsOK[f_, opts_List] := optsOK[f, opts] &&
   (MemberQ[{0, 1}, OptionValue[f, opts, "MapOrder"]] || (Message[MaeliEvolve::maporder, OptionValue[f, opts, "MapOrder"]]; False)) &&
   (MemberQ[{"Exact", "FirstOrder"}, OptionValue[f, opts, "Inverse"]] || (Message[MaeliEvolve::mapinv, OptionValue[f, opts, "Inverse"]]; False));
MaeliBasisMatrix[dir_, mu : Except[_?OptionQ], opts : OptionsPattern[]] := Module[{sc, cv, mv, ord, k = N[$kappa], tb},
   If[! bmOptsOK[MaeliBasisMatrix, {opts}], Return[$Failed]];
   If[! MemberQ[$bmDirections, dir], Message[MaeliEvolve::mapdir, dir]; Return[$Failed]];
   If[! bmOK[], Return[$Failed]];
   If[! NumericQ[mu], Message[MaeliEvolve::mapsym, mu]; Return[$Failed]];
   sc = bmScale[mu]; If[sc === $Failed, Return[$Failed]];
   cv = bmCouplings[sc[[2]]]; mv = monoNumbers[cv]; ord = OptionValue["MapOrder"]; tb = $map["Tables"];
   If[dir === "WarsawFromMainz",
    If[ord == 0, bmRealMatrix[tb["F0"], mv], bmRealMatrix[tb["F0"], mv] + k bmRealMatrix[tb["F1"], mv]],
    If[ord == 0, bmRealMatrix[tb["G0"], mv],
     bmRealMatrix[tb["G0"], mv] - (k/If[OptionValue["Inverse"] === "Exact", 1 - 8 k a3Of[cv], 1]) bmRealMatrix[tb["H"], mv]]]];

Options[MaeliChangeBasis] = {"From" -> Automatic, "MapOrder" -> 1, "Inverse" -> "Exact", "RealParameters" -> Automatic, "Context" -> Automatic};
(* the symbol of a component for the caller: as the name would be read where MaeliChangeBasis is called (an existing symbol
   on the context path, else a new one in the current context), or in the context given *)
bmSym[ctx_, {name_, ix_}, tag_ : "cbout"] := Module[{full = If[ctx === Automatic, name, ctx <> name], h, e, msg},
   msg[x_] := With[{tg = tag}, Message[MessageName[MaeliEvolve, tg], nameString[{name, ix}], x]];
   (* the name is read without being evaluated: a symbol that has a value, or a component with a definition, would otherwise put that value in the
      place of the coefficient *)
   h = Quiet[ToExpression[full, InputForm, HoldComplete], {General::shdw}];
   If[! MatchQ[h, HoldComplete[_Symbol]] || Replace[h, HoldComplete[s_] :> OwnValues[s] =!= {}],
    msg[Short[ReleaseHold[h]]]; Throw[$Failed, $bmTag]];
   If[ix === {}, Return[ReleaseHold[h]]];
   e = Replace[h, HoldComplete[s_] :> s @@ ix];
   If[! (MatchQ[e, _Symbol[__Integer]] && HoldComplete @@ {Head[e]} === h && List @@ e === ix), msg[Short[e]]; Throw[$Failed, $bmTag]];
   e];
(* a coupling written in a value of the caller is recognised by its name, whatever its context (as the names of the coefficients are), and written
   as the coupling symbol of the call: with "Context" the caller's g or Gu[1, 3] is another symbol than the one of the result and would otherwise
   be taken for a parameter of the caller's.  Heads are left alone: g[x] is a function. *)
SetAttributes[bmCoupKey, HoldAllComplete];
bmCoupKey[s_Symbol] := If[Context[s] === "System`", None, Lookup[$bmCoupByName, SymbolName[Unevaluated[s]], None]];
bmCoupKey[_] := None;
$bmCoupByName := $bmCoupByName = Association[Reverse /@ $bmCoupNames];
bmCoupNormal[v_] := Replace[v, {
     (h_Symbol)[i_Integer, j_Integer] /; MemberQ[{"Gu", "Gd", "Ge"}, bmCoupKey[h]] && MatchQ[{i, j}, {1 | 2 | 3, 1 | 2 | 3}] :> With[{t = $bmInertSym[bmCoupKey[h]][i, j]}, t /; True],
     s_Symbol /; MemberQ[{"g", "gp", "gs", "lambda"}, bmCoupKey[s]] :> With[{t = $bmInertSym[bmCoupKey[s]]}, t /; True]}, {0, Infinity}];
(* the coupling symbols of a call without a scale; every one of them, and every Yukawa entry, must stand for itself *)
bmInertSymbols[ctx_] := Module[{a = Association[(#[[1]] -> bmSym[ctx, {#[[2]], {}}, "cbcoup"]) & /@ $bmCoupNames]},
   Do[bmSym[ctx, {y, {i, j}}, "cbcoup"], {y, {"Gu", "Gd", "Ge"}}, {i, 3}, {j, 3}];
   If[! DuplicateFreeQ[Values[a]], Message[MaeliEvolve::cbcoup, "(all)", Short[Values[a]]]; Throw[$Failed, $bmTag]];
   a];
numZeroQ[x_] := NumericQ[x] && x == 0;
bmTotal[terms_List] := With[{t = DeleteCases[terms, _?numZeroQ]}, If[t === {}, 0, Total[t]]];
(* ms: {mu}, or {} for a call without a scale.  rules: the rules of the caller, or the name of a basis: then the values are the symbols of the
   independent components of that basis themselves (the map as rules) *)
bmChange[rules_, ms_List, opts_List] := Block[{$bmInertSym = <||>, $bmInertYuk = {}}, Catch[Module[{list = StringQ[rules], inert = ms === {}, realOut, conjSum, monoCb, rl, from, to, keys, ord, exact, realPar, ctx, sc, sym, resolve, heads, other, r, slots = <||>, first = <||>,
    cx, V = <||>, Vb = <||>, VR = <||>, VI = <||>, k, val, mc, monoC, monoRI, tabs, den, out, tb, mons, pieces, coef, vals, bmS},
   If[! bmOptsOK[MaeliChangeBasis, opts], Throw[$Failed, $bmTag]];
   If[list && ! MemberQ[$bmBaseNames, rules], Message[MaeliEvolve::cbbasis, rules, $bmBaseNames]; Throw[$Failed, $bmTag]];
   rl = Which[list, {}, AssociationQ[rules], Normal[rules], MatchQ[rules, _Rule | _RuleDelayed], {rules}, True, rules];
   If[! MatchQ[rl, {(_Rule | _RuleDelayed) ...}], Message[MaeliEvolve::cbrules, Short[rules]]; Throw[$Failed, $bmTag]];
   realPar = OptionValue[MaeliChangeBasis, opts, "RealParameters"];
   If[realPar === Automatic, realPar = ! inert];
   If[! MemberQ[{True, False}, realPar], Message[MaeliEvolve::cbpar, realPar]; Throw[$Failed, $bmTag]];
   ctx = OptionValue[MaeliChangeBasis, opts, "Context"];
   If[ctx =!= Automatic && ! contextQ[ctx], Message[MaeliEvolve::cbctx, ctx]; Throw[$Failed, $bmTag]];
   from = OptionValue[MaeliChangeBasis, opts, "From"];
   If[! MemberQ[Prepend[$bmBaseNames, Automatic], from] || (list && from =!= Automatic && from =!= rules), Message[MaeliEvolve::cbfrom, from]; Throw[$Failed, $bmTag]];
   If[list, from = rules];
   If[! bmOK[], Throw[$Failed, $bmTag]];
   keys = keyOf /@ rl[[All, 1]];
   Do[If[keys[[i]] === $Failed, Message[MaeliEvolve::cblhs, rl[[i, 1]]]; Throw[$Failed, $bmTag]], {i, Length[rl]}];
   heads = $map["Heads"];
   If[rl === {} && ! list, Throw[{}, $bmTag]];
   If[from === Automatic,
    from = Which[KeyExistsQ[heads["Mainz"], keys[[1, 1]]], "Mainz", KeyExistsQ[heads["Warsaw"], keys[[1, 1]]], "Warsaw", True, Message[MaeliEvolve::cbname, rl[[1, 1]], "Warsaw or the Mainz", ""]; Throw[$Failed, $bmTag]]];
   to = If[from === "Mainz", "Warsaw", "Mainz"]; other = to;
   resolve = $map["Resolve"][from]; cx = $map["Complex"];
   If[inert,
    sc = {"inert", "inert"}; $bmInertSym = bmInertSymbols[ctx]; $bmInertYuk = Lookup[$bmInertSym, {"Gu", "Gd", "Ge"}],
    sc = bmScale[First[ms]]; If[sc === $Failed, Throw[$Failed, $bmTag]]];
   sym = sc[[1]] =!= "num"; $bmMemo = <||>;
   (* the map as rules with real coordinates: every right-hand side is a real part, so every target goes the real route.
      Complex parameters, for the map as rules and without a scale: a target that is real by its symmetries is written (X + conj X)/2 *)
   realOut = list && realPar; conjSum = ! realPar && (list || inert);
   If[list, Do[With[{v = bmSym[ctx, $map["Comps"][from][[j]]]}, V[j] = VR[j] = v; VI[j] = 0; Vb[j] = If[realPar || cx[[j]] == 0, v, Conjugate[v]]], {j, Length[cx]}]];
   (* the values of the independent components named: V, its conjugate Vb, and for the real route Re V, Im V *)
   Do[Module[{ky = keys[[i]], v = rl[[i, 2]], j, vp},
     If[! KeyExistsQ[heads[from], ky[[1]]],
      Message[MaeliEvolve::cbname, rl[[i, 1]], from, If[KeyExistsQ[heads[other], ky[[1]]], " It is a coefficient of the " <> other <> " basis (\"From\" -> \"" <> other <> "\").", ""]]; Throw[$Failed, $bmTag]];
     r = Lookup[resolve, Key[ky], Missing[]];
     If[MissingQ[r], Message[MaeliEvolve::cbidx, rl[[i, 1]], ky[[1]], heads[from][ky[[1]]]]; Throw[$Failed, $bmTag]];
     j = r["Rep"];
     If[KeyExistsQ[first, j], Message[MaeliEvolve::cbdup, rl[[first[j], 1]], rl[[i, 1]], nameString[$map["Comps"][from][[j]]]]; Throw[$Failed, $bmTag]];
     first[j] = i;
     If[inert, v = bmCoupNormal[v]];
     If[! bmScalarQ[v], Message[MaeliEvolve::cbval, rl[[i, 1]], Short[v]]; Throw[$Failed, $bmTag]];
     If[NumericQ[v], v = realify[v]; vp = <|"Conj" -> Conjugate[v], "Re" -> Re[v], "Im" -> Im[v], "Real" -> (Im[v] == 0), "RealForm" -> Re[v]|>, vp = bmValueParts[v, realPar, If[sc[[1]] === "sym", {sc[[2]]}, {}], If[inert, Lookup[$bmInertSym, {"g", "gp", "gs", "lambda"}], {}]]];
     If[cx[[j]] == 0,
      (* real by the symmetries of the coefficient: the value must be real.  A number: its imaginary part is zero.  An expression: refused if it
         is shown not to be real (bmValueParts); if that cannot be decided, its reality is the caller's statement. *)
      If[vp["Real"] === False, Message[MaeliEvolve::cbim, rl[[i, 1]], v]; Throw[$Failed, $bmTag]];
      V[j] = Vb[j] = VR[j] = vp["RealForm"]; VI[j] = 0,
      (* a dependent component that is the conjugate of the stored one: the stored one has the conjugate value *)
      If[r["Conj"], V[j] = vp["Conj"]; Vb[j] = v; VR[j] = vp["Re"]; VI[j] = -vp["Im"], V[j] = v; Vb[j] = vp["Conj"]; VR[j] = vp["Re"]; VI[j] = vp["Im"]]]],
    {i, Length[rl]}];
   ord = OptionValue[MaeliChangeBasis, opts, "MapOrder"]; exact = OptionValue[MaeliChangeBasis, opts, "Inverse"] === "Exact"; mons = $map["Monomials"];
   (* monomials: complex value or form, and {real part, imaginary part}; made when first needed *)
   Which[
    inert,
    val = $bmInertSym; k = $kappa;
    monoC[m_] := monoC[m] = Times @@ (atomInert /@ mons[[m]]);
    monoCb[m_] := monoCb[m] = Times @@ (atomInert[atomFlip[#]] & /@ mons[[m]]);
    monoRI[m_] := monoRI[m] = With[{e = Times @@ (atomInertRI /@ mons[[m]])}, {reOf[e], reOf[-I e]}],
    sym,
    val = MaeliSMCoupling[#, sc[[2]]] &; k = $kappa;
    monoC[m_] := monoC[m] = Times @@ (atomSym[sc[[2]], #] & /@ mons[[m]]);
    monoCb[m_] := monoCb[m] = Times @@ (atomSym[sc[[2]], atomFlip[#]] & /@ mons[[m]]);
    monoRI[m_] := monoRI[m] = With[{e = Times @@ (atomReIm[bmS, #] & /@ mons[[m]])}, {reOf[e], reOf[-I e]} /. bmS -> sc[[2]]],
    True,
    With[{cv = bmCouplings[sc[[2]]]}, val = cv; k = N[$kappa]; mc = monoNumbers[cv]];
    monoC[m_] := mc[[m]]; monoCb[m_] := Conjugate[mc[[m]]]; monoRI[m_] := {Re[mc[[m]]], Im[mc[[m]]]}];
   den = If[exact, 1 - 8 k a3Of[val], 1];
   tabs = If[from === "Mainz", {{"F0", 1}, If[ord == 1, {"F1", k}, Nothing]}, {{"G0", 1}, If[ord == 1, {"H", -k/den}, Nothing]}];
   (* the pieces of the coefficient of each value, tagged {target, source, kind, table}; kind 1: V, 2: its conjugate (complex
      targets), 3: Re V, 4: Im V (targets that are real by their symmetries: Re(c V) = Re c Re V - Im c Im V, the sign of the
      second term reversed for the conjugate) *)
   pieces = Reap[Do[tb = $map["Tables"][tabs[[a, 1]]];
       Do[With[{t = tb["T"][[q]], s = tb["S"][[q]], c = tb["Coef"][[q]], m = tb["Mono"][[q]], cj = tb["C"][[q]]},
         Which[
          realOut || (cx[[t]] == 0 && ! conjSum), With[{ri = monoRI[m]}, Sow[c ri[[1]], {{t, s, 3, a}}]; Sow[If[cj == 1, 1, -1] c ri[[2]], {{t, s, 4, a}}]],
          cx[[t]] == 1, Sow[c monoC[m], {{t, s, If[cj == 1, 2, 1], a}}],
          True, Sow[c monoC[m]/2, {{t, s, If[cj == 1, 2, 1], a}}]; Sow[c monoCb[m]/2, {{t, s, If[cj == 1, 1, 2], a}}]]],
        {q, Join @@ Lookup[tb["BySource"], Keys[V], {}]}], {a, Length[tabs]}], _, Rule][[2]];
   (* per table the sum of the pieces (expanded on the real route, where the two terms of a conjugate pair combine), times the
      prefactor of the table; then the coefficient times its value, summed per target *)
   coef = GroupBy[pieces, (#[[1, ;; 3]] &) -> (tabs[[#[[1, 4]], 2]] If[sym && #[[1, 3]] >= 3, Expand[Total[#[[2]]]], Total[#[[2]]]] &), Total];
   vals = {V, Vb, VR, VI};
   out = GroupBy[Normal[coef], (#[[1, 1]] &) -> (If[numZeroQ[#[[2]]], 0, #[[2]] vals[[#[[1, 3]]]][#[[1, 2]]]] &), bmTotal];
   (* the finished rule is compared with its key: a definition attached to the symbol (an upvalue for Rule) must not replace it *)
   (* an entry that is exactly zero is left out; the map as rules has a rule for every component *)
   KeyValueMap[Function[{t, x}, If[! list && numZeroQ[x], Nothing, With[{key = bmSym[ctx, $map["Comps"][to][[t]]]}, With[{rule = key -> x},
       If[Head[Unevaluated[rule]] =!= Rule || First[rule] =!= key, Message[MaeliEvolve::cbout, nameString[$map["Comps"][to][[t]]], Short[rule]]; Throw[$Failed, $bmTag]]; rule]]]], KeySort[out]]], $bmTag]];
MaeliChangeBasis[rules_, mu : Except[_?OptionQ], opts : OptionsPattern[]] := bmChange[rules, {mu}, {opts}];
(* without a scale: the couplings as symbols.  The options: rules with a string as the name, or a list of them that is not empty (a list of
   options kept in a variable).  An empty list, or a list of rules for coefficients, in the place of
   the scale is not taken here and gives the message "scale" below. *)
bmOptQ[(_String -> _) | (_String :> _)] := True;
bmOptQ[l_List] := l =!= {} && AllTrue[l, bmOptQ];
bmOptQ[_] := False;
MaeliChangeBasis[rules_, opts : OptionsPattern[]] /; AllTrue[{opts}, bmOptQ] := bmChange[rules, {}, Flatten[{opts}]];
(* a list as the scale (an empty one is read as "no options" above and would leave the call unevaluated) *)
MaeliChangeBasis[_, mu_List, OptionsPattern[]] /; ! MatchQ[mu, {(_Rule | _RuleDelayed) ..}] := (Message[MaeliEvolve::scale, mu]; $Failed);
MaeliBasisMatrix[_, mu_List, OptionsPattern[]] /; ! MatchQ[mu, {(_Rule | _RuleDelayed) ..}] := (Message[MaeliEvolve::scale, mu]; $Failed);
(* every other call that the definitions above do not take: a rule or a list of rules where the scale should be, or no scale at all *)
MaeliChangeBasis[_, mu_, ___] := (Message[MaeliEvolve::scale, mu]; $Failed);
MaeliBasisMatrix[_, mu_, ___] := (Message[MaeliEvolve::scale, mu]; $Failed);
MaeliChangeBasis[] := (Message[MaeliEvolve::cbargs, "MaeliChangeBasis[rules, mu]", 0, "at least one argument"]; $Failed);
MaeliBasisMatrix[a___] /; Length[{a}] < 2 := (Message[MaeliEvolve::cbargs, "MaeliBasisMatrix[direction, mu]", Length[{a}], "two arguments"]; $Failed);

(* ======================================================================================================
   MaeliEvolveInfo
   ====================================================================================================== *)
$verified = <||>;
MaeliEvolveInfo[] := Module[{ords = Select[{1, 2}, Quiet[dataOK[#]] &], first, smOn = TrueQ[Quiet[smOK[]]], mapOn = TrueQ[Quiet[bmOK[]]]},
   first = If[ords === {}, None, $data[First[ords]]];
   <|"Package" -> "MaeliEvolve " <> $packageVersion, "TestedWith" -> "Wolfram 15.0", "DataDirectory" -> $MaeliEvolveDataDirectory,
     "LoopOrders" -> ords, "Files" -> AssociationMap[fileOf, ords], "DataIDs" -> AssociationMap[$data[#]["DataID"] &, ords],
     If[first === None, Nothing, Sequence @@ {
        "Range" -> Exp[{first["TMin"], first["TMax"]}], "MZ" -> Exp[first["TRef"]], "PieceEdges" -> first["PieceEdges"], "Degree" -> first["Degree"],
        "Cut" -> first["Cut"], "Quantum" -> first["Quantum"], "Basis" -> "Warsaw", "FlavourBasis" -> Lookup[first["Meta"], "FlavourBasis", None],
        "BelowMZ" -> Lookup[first["Meta"], "BelowMZ", None],
        "Variables" -> ({nameString[#[[;; 2]]], #[[3]]} & /@ first["Variables"]),
        "Source" -> KeyTake[first["Meta"]["Source"], {"File", "SHA256", "SizeBytes", "ModifiedUTC"}]}],
     (* the SM file: these keys only if it is there and usable *)
     If[smOn, Sequence @@ {"SMFile" -> $sm["File"], "SMDataID" -> $sm["DataID"], "SMCouplings" -> $smNames}, Nothing],
     (* the basis-map file: these keys only if it is there and usable *)
     If[mapOn, Sequence @@ {"MapFile" -> $map["File"], "MapDataID" -> $map["DataID"], "Bases" -> $bmBaseNames}, Nothing]|>];
MaeliEvolveInfo["Map"] := Module[{s, vn},
   If[! bmOK[], Return[$Failed]];
   s = $map;
   If[! KeyExistsQ[$verified, {"Map", s["Stamp"]}],
    $verified[{"Map", s["Stamp"]}] = Hash[BinaryDeserialize[ReadByteArray[s["File"]]]["Data"], "SHA256", "HexString"] === s["DataID"]];
   vn[cs_] := Join[{nameString[#], "re"} & /@ cs, {nameString[#], "im"} & /@ Pick[cs, s["Complex"], 1]];
   Join[<|"File" -> s["File"], "FormatVersion" -> s["Top"]["FormatVersion"], "DataID" -> s["DataID"], "DataIDVerified" -> $verified[{"Map", s["Stamp"]}],
     "Names" -> s["MainzNames"], "WarsawVariables" -> vn[s["Comps"]["Warsaw"]], "MainzVariables" -> vn[s["Comps"]["Mainz"]]|>,
    KeyDrop[s["Meta"], {"File", "FormatVersion", "DataID", "DataIDVerified", "Names", "WarsawVariables", "MainzVariables"}]]];
MaeliEvolveInfo["SM"] := Module[{s},
   If[! smOK[], Return[$Failed]];
   s = $sm;
   If[! KeyExistsQ[$verified, {"SM", s["Stamp"]}],
    $verified[{"SM", s["Stamp"]}] = Hash[BinaryDeserialize[ReadByteArray[s["File"]]]["Data"], "SHA256", "HexString"] === s["DataID"]];
   Join[<|"File" -> s["File"], "FormatVersion" -> s["Top"]["FormatVersion"], "DataID" -> s["DataID"], "DataIDVerified" -> $verified[{"SM", s["Stamp"]}]|>, s["Meta"]]];
MaeliEvolveInfo[L_Integer] := Module[{m},
   If[! orderOK[L] || ! dataOK[L], Return[$Failed]];
   m = $data[L];
   If[! KeyExistsQ[$verified, {L, m["Stamp"]}],
    $verified[{L, m["Stamp"]}] = Hash[BinaryDeserialize[ReadByteArray[m["File"]]]["Data"], "SHA256", "HexString"] === m["DataID"]];
   Join[<|"File" -> m["File"], "FormatVersion" -> m["Top"]["FormatVersion"], "DataID" -> m["DataID"], "DataIDVerified" -> $verified[{L, m["Stamp"]}]|>, m["Meta"]]];

End[];
EndPackage[];
