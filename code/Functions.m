(* ============================================================
   code/Functions.m  --  Chi^2 builder + diagnostics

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

   Vector-valued schema. Each entry of ObsRegistry is a multi-bin
   observable; each block in the dataset list groups one or more
   observables and (optionally) declares cross-observable shared
   systematics.

   Conventions
   -----------
   - Theory:    T_i = SMValue_i + BSMShift_i    (additive, in observable units)
   - Block Sigma:
       Sigma_block = block-diagonal  (per-obs internal sigma * CorrMat * sigma
                                      + per-obs theory contribution)
                   + sum over shared systematic vectors v_k . v_k^T
   - chi^2_block = (data - T)^T . Sigma_block^{-1} . (data - T)
   - chi^2_obs (for diagnostics) = uses each observable's INTERNAL sigma
     only (no shared-sys, no cross-observable correlation). For NBins=1
     observables this reduces to ((T - data) / sigma_total)^2.

   Block schema (in Datasets/.../*.m)
   ----------------------------------
     <| "Class"        -> "ZandWpole_ee"|"Top_LHC"|...,  (* optional, for filtering *)
        "Subclass"     -> "Z_pole"|"tt"|...,   (* optional, for filtering *)
        "Name"         -> "block label",       (* optional, for diagnostics *)
        "Observables"  -> {"obs1","obs2",...},
        "Experiment"   -> "LEP"|"SLD"|"ATLAS_8TeV"|...,
        "CorrMat"      -> {{...}},             (* optional inter-observable; identity if absent *)
        "SharedSys"    -> {                     (* optional, see below *)
          <| "Name" -> "ATLASLUMI12",
             "Vec"  -> <| "obs1" -> {bin_values...},
                          "obs2" -> {bin_values...} |> |>, ...
        }
     |>

   Each "SharedSys" entry contributes  v . v^T  to the block Sigma, where
   v is the per-bin concatenation of the per-observable Vec values (in
   the order they appear in "Observables"). This is the named-systematic
   representation -- keeps the logical structure of the data (e.g. "this
   group shares ATLASLUMI12") without flattening to a precomputed Sigma.

   To avoid double-counting, per-observable internal CorrMats must NOT
   contain the systematics that appear in a parent block's SharedSys.

   API
   ---
     BuildLikelihood[name, datasetDef, opts]   -- main builder
     EvalPullTable[lik, nonZeroWCRule]         -- numeric pulls at a WC point
     ConstrainingObs[lik, nonZeroWCRule]       -- the first row of EvalPullTable ("RankBy")
     Chi2Function / Chi2Gradient / Chi2Hessian / Chi2Slice /
     Chi2QuadraticForm[lik, ...]               -- the chi^2 from the arrays

   How a likelihood is built: the shifts (buildShiftInputs: raw shifts,
   rgeFunc calls, K-factor vectors), then the ARRAYS (buildArrays: per bin
   a linear vector, a quadratic matrix and the running matrix; per block
   data - SM and the inverse covariance), which are the source of
   everything else: lik["Variables"] are their coordinates, and
   lik["Chi2"], lik["PullTable"] and the pull rows of EvalPullTable are
   written from them.

   Options for BuildLikelihood:
     "RGEFunc"    -> None      RGE function f[wc, loScale, hiScale];
                               must internally apply any high-scale WC
                               filtering.
     "HiScale"    -> None      High scale to run up to. Given WITHOUT
                               "RGEFunc", Maeli runs itself (native
                               running, evolution/MaeliEvolve.wl), at
                               "RGLoopOrder" -> 2 (default) or 1, with
                               "FlavorSymmetry" -> None | symmetry and
                               "Coefficients" -> All | list saying what
                               the coordinates at the high scale are.
     "BypassRGE"  -> False     If True, force the RGE step off regardless
                               of any RGEFunc / HiScale that were passed.
                               Equivalent to setting both to None for this
                               build. The header line of the build says so when
                               RGEFunc or HiScale was given and is ignored.
                               Useful for quick no-RGE checks without
                               having to clear an existing RGE config.
     "Overrides"  -> {}        Per-observable shift overrides, {name -> shift}
                               (name as a String, or a bare Symbol for names
                               without "_"); taken as-is: no RGE, K-lift
                               or truncation
     "DataOverrides" -> {}     Per-observable DATA-side overrides applied
                               only for this build. List of rules:
                                 {path} -> replacementValue
                               where path reaches a leaf in the Observable
                               Association. Allowed leaves are
                                 {name, "Measurements", expt, "Central"}
                                 {name, "Measurements", expt, "ExpErr"}
                                 {name, "Measurements", expt, "StatErr"}
                                 {name, "Measurements", expt, "SystErr"}
                                 {name, "Measurements", expt, "ThErr"}
                                 {name, "CorrMat"}
                                 {name, "StatCorrMat"}
                                 {name, "SystCorrMat"}
                                 {name, "ThCorrMat"}
                                 {name, "Scale"}
                               Overrides on a leaf that doesn't match the
                               observable's schema (Combined ExpErr/CorrMat
                               vs Split Stat/SystErr/Stat/SystCorrMat), and
                               any other invalid override, stop the build
                               with an ERROR.
                               ObsRegistry is never mutated.
                               Implemented via Block on a dynamically
                               scoped $DataOverrides Association; each
                               accessor falls through to ObsRegistry when
                               no override is set for its path.

   Schema -- experimental error decomposition
   ------------------------------------------
   Each Observable carries the EXP error in one of two equivalent forms:

     Combined:  per-expt "ExpErr" vector + per-obs
       "CorrMat" matrix. Sigma_block = diag(ExpErr).CorrMat.diag(ExpErr).

     Split:  per-expt "StatErr"
       and "SystErr" vectors + per-obs "StatCorrMat" and "SystCorrMat"
       matrices. Sigma_block =
         diag(StatErr).StatCorrMat.diag(StatErr)
       + diag(SystErr).SystCorrMat.diag(SystErr).
     Usually StatCorrMat is the identity (stat uncorrelated within a
     dataset); data may use a non-identity StatCorrMat for correlated
     stat errors.

   Override priority: combined > split. If both pairs are present in
   the registry (rare), ExpErr+CorrMat win. getObsExpCov handles the
   dispatch internally; GetExpErr returns sqrt(stat^2 + syst^2) when
   only the split fields are present.
     "EFTtruncation" -> "Linear"      "Linear" or "Quadratic". Linear keeps
                                       only c L; Quadratic adds c c Q.
                                       (Saved likelihoods keep their
                                       stamped value.)
     "PertOrder"  -> "NLO"     "LO" or "NLO". Selects which BSMShift sub-key
                               to read per observable. "NLO" reads the NLO
                               sub-key when present (what it contains is
                               stated in the header of the BSMtheory
                               file).
                               If a dataset has no NLO sub-key (an LO-only
                               prediction), "NLO" silently falls
                               back to "LO" so mixed-availability builds
                               just work.
     "SMPredictions" -> "Best"  "Best" or "OrderMatched". Picks
                               which SMValue sub-key is used at WC=0:
                                 Best         -> SMValue["best"] (the
                                   preferred SM prediction stored for the
                                   observable, typically NNLO QCD or
                                   NLO+EW).
                                 OrderMatched -> SMValue["NLO"] when
                                   PertOrder = "NLO", SMValue["LO"] when
                                   PertOrder = "LO" (silent fallback to
                                   LO if NLO sub-key is missing): the
                                   stored SM slot labeled with that
                                   order. A dataset may hold the same
                                   value in both slots (the ttbar data
                                   store their LO SM as LO and NLO).
                               For Pole observables it's a no-op (the
                               three sub-keys hold identical
                               content). An SMValue that is a flat list
                               (no sub-keys) is returned as-is for any
                               choice.
     "BSMKFactorLift" -> False  If True, rescale the BSM shift in each
                               bin by the per-bin K-factor
                               K_bin = SMValue[smPredictionsKey]_bin
                                     / SMValue[PertOrder]_bin
                               This is the "multiplicative method" --
                               the BSM coefficients (computed at the
                               PertOrder you selected) are lifted to
                               match whatever higher-order SM is being
                               used as the baseline. Composition with
                               SMPredictions:
                                 Best + Lift          -> canonical lift
                                   T = sm_best + shift * (sm_best/sm_PertOrder)
                                 OrderMatched + Lift  -> K = 1 (silent
                                   no-op, identical to Additive)
                                 (any) + no Lift      -> additive
                                   T = sm_baseline + shift
                               Per-bin fallback K_bin = 1 wherever
                               SMValue[PertOrder]_bin is below 1e-30
                               (handles L0 projection bins where the
                               fixed-order SM is zero). Pole tree's
                               SMValue is degenerate so K = 1 trivially
                               there too. Applied to the raw shift of each
                               non-overridden observable.
     "Parallel"   -> False     If True, batch the rgeFunc evaluations via
                               ParallelMap (one call per unique (wc, scale)
                               tuple). Worth it when rgeFunc is slow
                               (>~10 ms/call). Requires rgeFunc to be
                               parallel-safe -- no shared mutable state,
                               no non-cloneable external resources --
                               and any DEPENDENCIES rgeFunc relies on
                               (DsixTools, custom packages, cached state,
                               etc.) must be loaded on each worker kernel
                               via "ParallelInit" below.
                               Only these calls run in parallel. rgeFunc
                               receives (coefficient, low scale, high
                               scale) and must not read the settings of
                               the build. A call that fails (Null,
                               $Aborted, $Failed) stops the build with an
                               ERROR, in serial and in parallel.
     "ParallelInit"            Held code (Hold[expr] or Hold[expr1; expr2; ...])
                  -> Hold[Null]  ParallelEvaluate'd on every worker kernel
                               BEFORE the parallel rgeFunc map. Use to
                               load packages, initialize state, etc.,
                               e.g.:
                                 "ParallelInit" -> Hold[Needs["DsixTools`"]]
                                 "ParallelInit" -> Hold[<<MyRGESetup.m]
                               Always runs with $Output redirected to {}
                               on each kernel, which silences Print[]
                               output (e.g. package load banners). Real
                               load failures still surface via Message[]s.
                               DistributeDefinitions[rgeFunc] runs after
                               ParallelInit, so any helper functions defined
                               in rgeFunc's main-kernel session are also
                               cloned to workers automatically.
     "SymbolicChi2" -> Automatic   Write lik["Chi2"] and the symbolic pull
                               table from the arrays: True; False (both
                               Missing["NotBuilt"]; the accessors and
                               EvalPullTable work from the arrays); or
                               Automatic: written when the chi^2 has at
                               most $SymbolicChi2MaxTerms terms (an upper
                               bound), otherwise skipped with one NOTE.
                               The chi^2 is written as a sum of squares of
                               collected polynomials (arraysSymbolicChi2).
     "Verbose"    -> True      Print progress messages
     "BuildPullTable" -> True  If False, skip the pull rows (lik["PullTable"]
                               and lik["PullArrays"] -> Missing["NotBuilt"]);
                               no observable's own covariance is then
                               validated. EvalPullTable / ConstrainingObs
                               tell the user to call BuildPullTable[lik],
                               which replays the stored Dataset and Options
                               ("Overrides" and "DataOverrides" are stamped
                               as the actual rule lists) from the registry
                               as it is at the time of that call.
   ============================================================ *)

(* ============================================================
   $DataOverrides -- per-build observable parameter overrides.

   Default <||>. Populated by BuildLikelihood (via Block) when the
   "DataOverrides" option is non-empty. Keyed by the *list* path
   reaching a leaf in the Observable Association; value is the
   replacement at that leaf.

   Example after parsing:
     <|
       {"AeLR", "Measurements", "LEP", "ExpErr"} -> {0.001},
       {"GamZ", "CorrMat"}                       -> {{1.}}
     |>

   Looked up via overrideOrDefault below. Uses Key[path] to disambiguate
   the list-key from a multi-key Lookup. Block scoping ensures the
   override is local to one BuildLikelihood call and never mutates the
   global ObsRegistry.

   It is read on the main kernel only: the parallel kernels run nothing
   but the calls of rgeFunc.
   ============================================================ *)
$DataOverrides = <||>;

overrideOrDefault[path_List, default_] :=
  Lookup[$DataOverrides, Key[path], default];

(* ============================================================
   $ErrScales -- per-build dynamic Association of multiplicative
   scale factors applied to the experimental and theory error
   vectors. Acts ON sigma (so covariance picks up f^2).

   Keys: "Stat", "Syst", "Exp", "Th". Default all 1.0 (no-op).

   Set via Block by BuildLikelihood when any of the four
   "StatErrScale" / "SystErrScale" / "ExpErrScale" / "ThErrScale"
   options is non-unity. Consumed by GetStatErr / GetSystErr /
   GetExpErr / GetThErr accessors, so any code path that reads
   experimental / theory errors through the accessors picks up
   the scale automatically.

   Schema interaction (no effect + one NOTE
   at build start for each scale that has no effect):
     - StatErrScale / SystErrScale only bite on obs whose
       Measurement carries the corresponding Split vector.
       Combined-only (ExpErr) obs see GetStatErr / GetSystErr
       return the zero-vector default; scaling 0 is still 0.
     - ExpErrScale only bites on obs whose Measurement carries
       an ExpErr vector. Split-only obs see GetExpErr's Split
       fallback (sqrt(stat^2 + syst^2)) where StatErrScale and
       SystErrScale are already applied; ExpErrScale is not
       re-applied in that branch.
     - ThErrScale applies uniformly; obs without ThErr have a
       zero-vector default so the scale is a silent no-op.
   ============================================================ *)
$ErrScales = <|"Stat" -> 1., "Syst" -> 1., "Exp" -> 1., "Th" -> 1.|>;

errScaleFor[which_String] := Lookup[$ErrScales, which, 1.];

(* ============================================================
   $AsimovKey -- per-build dynamic flag selecting which
   SMValue sub-key to use as the data central. When non-None,
   GetCentral returns ObsRegistry[obs]["SMValue"][$AsimovKey]
   instead of the registry central (DataOverrides still win).

   Values:
     None        -- AsimovCentrals option off (default)
     "best"      -- data = SMValue["best"]   (MATRIX / NNLO)
     "NLO"       -- data = SMValue["NLO"]    (silent fallback to "LO"
                                              when "NLO" absent)
     "LO"        -- data = SMValue["LO"]

   Set via Block by BuildLikelihood when "AsimovCentrals" is on;
   resolution from the user-facing value (True / "Best" /
   "OrderMatched" / False) to a sub-key is done at build time
   (factoring in SMPredictions + PertOrder); see resolveAsimovKey
   in the BuildLikelihood body.

   Schema notes:
     - SMValue is a per-bin list (length NBins); GetCentral
       returns the same shape, so no broadcasting needed.
     - An SMValue that is a flat list (no sub-keys, e.g. in an
       observable registered by the user) is returned as-is
       regardless of $AsimovKey, as in GetSMValue.
   ============================================================ *)
$AsimovKey = None;

getAsimovCentral[obsName_String, expt_String] := Module[{entry, alt},
  If[$AsimovKey === None, Return[Missing["AsimovOff"]]];
  entry = ObsRegistry[obsName]["SMValue"];
  (* EWPOSMSet variant: under "Legacy" on a current-data experiment the
     Asimov central must track the SAME SM the chi^2 baseline uses
     (SMValueAlt), otherwise chi^2(SM) would not be 0. Mirrors the
     GetSMValue gate; no-op for FCC-ee, for the default variant, and
     for any obs lacking an SMValueAlt overlay (i.e. all non-Pole). *)
  If[$EWPOSMSet === "Legacy" && currentDataExptQ[expt],
    alt = Lookup[ObsRegistry[obsName], "SMValueAlt", Missing[]];
    If[AssociationQ[alt] || ListQ[alt], entry = alt]];
  (* a flat list: returned as it is *)
  If[ListQ[entry], Return[entry]];
  (* an Association with three keys: the requested key first;
     mirror GetSMValue's defensive fallback if absent. *)
  Which[
    KeyExistsQ[entry, $AsimovKey],                   entry[$AsimovKey],
    $AsimovKey === "NLO" && KeyExistsQ[entry, "LO"], entry["LO"],
    KeyExistsQ[entry, "best"],                       entry["best"],
    KeyExistsQ[entry, "LO"],                         entry["LO"],
    True,                                            Missing["NoSMValue"]]
];

(* ============================================================
   $EWPOSMSet -- per-build dynamic flag selecting which set of
   EWPO Standard-Model predictions (+ their theory errors) to
   use for the Z/W-pole observables.

   Values:
     "PDG2025" -- default. Base SMValue (PDG 2025, Table 10.3 of
                  rpp2025-rev-standard-model; R_e, R_mu, R_tau and
                  A_FB^s from the closed-form SM source) + base ThErr
                  (intrinsic SM theory errors).
     "Legacy"  -- the SM predictions of arXiv:2103.12074 (Table 1;
                  A_FB^s 0.10308 is an older value), stored as the
                  SMValueAlt overlay, + ThErrAlt (= 0), for the Current
                  Z-pole observables only: the W predictions and their
                  theory errors stay. It does not by itself replay an
                  older fit.

   EXPERIMENT-AWARE: the Legacy overlay is applied ONLY for
   current-data experiments (LEP / SLD), never for the
   FCC-ee projections. The projections are Asimov against the
   PDG SM and must stay that way regardless of the variant, so
   currentDataExptQ gates the alternate lookup. A Pole obs is
   shared across eras (one merged ObsRegistry entry), so this
   per-experiment gate -- not file omission -- is what keeps
   Legacy out of FCC-ee.

   Consumed by GetSMValue (4-arg form, with expt) and GetThErr.
   Block-scoped by BuildLikelihood (and the BuildPullTable replay).
   ============================================================ *)
$EWPOSMSet = "PDG2025";

(* ============================================================
   $ParametricSM -- per-build dynamic mode for the parametric-SM
   prediction layer (BuildLikelihood option "ParametricSM").

     False        -- (default) SM centrals are the stored numeric
                     SMValue vectors.
     "Linear"     -- every observable with an entry in SMShiftTable
                     (the ZandWpole_ee data, from the tables in
                     code/SMPredictions/ when installed) gets
                     SMShiftTable[obs]["Linear"]
                     -- the first-order shift in the five fractional
                     input shifts SMInputShifts = {SMP["dMZ"],
                     SMP["dmt"], SMP["dMH"], SMP["dalphas"],
                     SMP["dalphaMZ"]} -- added to its SM vector inside
                     GetSMValue. chi^2 becomes a function of WCs AND
                     input shifts; with EFTtruncation -> "Linear" the
                     whole likelihood is then Gaussian.
     "Quadratic"  -- adds SMShiftTable[obs]["Quadratic"] on top of
                     "Linear" (full second-order; same Linear/Quadratic
                     split as the BSM side).
     "Exact"      -- uses SMShiftTable[obs]["Exact"], the nonlinear
                     P(centrals*(1+dx)) - P(centrals).
     True         -- alias for "Linear" (the recommended Gaussian path).

   At dx = 0 the "Linear"/"Quadratic" shifts are EXACTLY 0 (polynomials,
   no constant term), so chi^2(mode, dx -> 0) == chi^2(False) exactly;
   "Exact" agrees to ~1e-15 per observable (Plus constant-merging).
   With False nothing of this layer is used.
   The Asimov data path (getAsimovCentral) reads the registry SMValue
   directly and never sees the shift -- Asimov data stays numeric.

   Block-scoped by BuildLikelihood (and the BuildPullTable replay),
   mirroring $EWPOSMSet. *)
$ParametricSM = False;

(* parametricSMActiveQ[obs] -- is the parametric-SM shift switched on
   for this observable under the current $ParametricSM mode? Defensive
   AssociationQ (BuildLikelihood already refuses ParametricSM when
   code/SMPredictions/ is not loaded). parametricSMSlot maps the mode
   string to the additive shift (a length-NBins vector). *)
parametricSMActiveQ[obsName_String] :=
  $ParametricSM =!= False &&
  AssociationQ[SMShiftTable] &&
  KeyExistsQ[SMShiftTable, obsName];

parametricSMSlot[obsName_String] := Module[{e = SMShiftTable[obsName]},
  Switch[$ParametricSM,
    "Linear" | True, e["Linear"],
    "Quadratic",     e["Linear"] + e["Quadratic"],
    "Exact",         e["Exact"],
    _,               0 * e["Linear"]]];   (* defensive: zero vector *)

(* True for current-data experiments (Legacy is allowed); False
   for future projections -- FCC-ee (always PDG, never Legacy).
   None/non-string -> False (a bare GetSMValue[obs] never applies
   Legacy). *)
currentDataExptQ[expt_] := StringQ[expt] && !StringStartsQ[expt, "FCCee"];

(* The future scenarios stored as separate experiments: FCC-ee,
   theory scenarios S0-S3. They are ALTERNATIVES: each is a projection of the
   same measurements under different assumptions. *)
$futureScenarioExpts = {"FCCee0", "FCCee1", "FCCee2", "FCCee3"};

(* checkScenarioMixing[fn, blocks] -- refuse a block list in
   which one observable is selected under more than one future scenario
   (e.g. a Join of the blocks of two scenarios):
   building them together counts that measurement several times. ERROR +
   Abort. Different observables under different scenarios (say the pole
   observables in S0 and the top threshold in S2) are allowed, with a NOTE.
   The same observable in Current and Future data is not affected here (LHC
   blocks of both eras: checkLHCEraMixing). *)
checkScenarioMixing[fn_String, blocks_List] := Module[{pairs, byObs, clash, used},
  pairs = Flatten[Function[b, {#, b["Experiment"]} & /@ b["Observables"]] /@
            Select[blocks, MemberQ[$futureScenarioExpts, #["Experiment"]] &], 1];
  byObs = DeleteDuplicates /@ GroupBy[pairs, First -> Last];
  clash = Select[byObs, Length[#] > 1 &];
  If[Length[clash] > 0,
    Print["ERROR: ", fn, " -- ", Length[clash], " observable(s) are selected under ",
      "more than one future scenario (",
      StringRiffle[KeyValueMap[#1 <> ": " <> StringRiffle[#2, ", "] &,
        Take[clash, UpTo[3]]], "; "],
      If[Length[clash] > 3, "; ...", ""],
      "). The scenarios are alternatives, so this would count the same ",
      "measurement several times. Select one scenario, e.g. with ",
      "GetObservables[..., EWPOTheory -> ...]."];
    Abort[]];
  used = Union[Last /@ pairs];
  If[Length[used] > 1,
    Print["NOTE: ", fn, " -- the selection mixes future scenarios (",
      StringRiffle[used, ", "], ") for different observables."]]];

(* checkLHCEraMixing[fn, blocks] -- refuse a block list that
   holds LHC blocks (the classes whose name contains "_LHC", e.g. Top_LHC, Higgs_LHC)
   of both eras. A Future LHC block is the HL-LHC
   projection of the same ATLAS or CMS measurement to 3000/fb: it contains
   the Run 2 events and uses the same SM prediction, so the sum would count
   them twice. ERROR + Abort. Current and Future e+e- data (LEP/SLD with
   FCC-ee: different machines) may be combined, and so may LHC data
   of one era with e+e- data of the other. A block without a class or era
   (a user's own) is not checked. *)
lhcBlockQ[b_] := With[{c = Lookup[b, "Class", None]}, StringQ[c] && StringContainsQ[c, "_LHC"]];
checkLHCEraMixing[fn_String, blocks_List] := Module[{lhc, byEra, show, fix},
  lhc = Select[blocks, AssociationQ[#] && lhcBlockQ[#] &];
  byEra = GroupBy[lhc, Lookup[#, "Era", None] &, DeleteDuplicates[#["Name"] & /@ #] &];
  If[KeyExistsQ[byEra, "Current"] && KeyExistsQ[byEra, "Future"],
    show = Function[l, StringRiffle[Take[l, UpTo[4]], ", "] <> If[Length[l] > 4, ", ... (" <> ToString[Length[l]] <> ")", ""]];
    fix = Which[
      StringStartsQ[fn, "BuildLikelihood"],
        "For a projection select GetObservables[\"Future\", ...]; for today's data GetObservables[\"Current\", ...]",
      StringStartsQ[fn, "MergeLikelihoods"],
        "Merge likelihoods whose LHC blocks are of one era",
      True,
        "Draw the eras side by side without \"Combine\", or combine likelihoods whose LHC blocks are of one era"];
    Print["ERROR: ", fn, " -- LHC blocks of both eras in one likelihood (Current: ", show[byEra["Current"]],
      "; Future: ", show[byEra["Future"]], "). The HL-LHC projections are projections of the same ATLAS and CMS ",
      "measurements to 3000/fb: they contain the Run 2 events and use the same SM predictions, so the sum would ",
      "count them twice. ", fix, ". Current and Future e+e- data (LEP/SLD with FCC-ee) may be combined, ",
      "and so may LHC data of one era with e+e- data of the other."];
    Abort[]]];

(* validateDataOverride[rule] -- returns the rule if valid; an invalid
   rule is an ERROR (skipped with a WARNING, a typo would give a
   likelihood without that override). Failure modes:
     - malformed path (not a list, or first elt not a String)
     - first elt not in AllObsNames
     - tail not one of the permitted targets
     - Measurements path with unknown experiment for that observable
     - dimension mismatch between value and the original at the path *)
validateDataOverride[(path_List -> value_)] :=
  Module[{name, tail, obsAssoc, original, allowedTail},
    If[Length[path] < 2 || ! StringQ[First[path]],
      Print["ERROR: BuildLikelihood DataOverrides -- malformed path: ",
            path, "."];
      Abort[]];
    name = First[path];
    tail = Rest[path];

    If[!MemberQ[AllObsNames, name],
      Print["ERROR: BuildLikelihood DataOverrides -- unknown observable: \"",
            name, "\"."];
      Abort[]];

    obsAssoc = ObsRegistry[name];

    allowedTail = MatchQ[tail,
      {"Measurements", _String,
        "Central" | "ExpErr" | "StatErr" | "SystErr" | "ThErr"} |
      {"CorrMat" | "StatCorrMat" | "SystCorrMat" | "ThCorrMat" | "Scale"}];
    If[!allowedTail,
      Print["ERROR: BuildLikelihood DataOverrides -- path is not a ",
            "permitted target: ", path,
            ". Allowed leaves: {name, \"Measurements\", expt, ",
            "\"Central\"|\"ExpErr\"|\"StatErr\"|\"SystErr\"|\"ThErr\"}, ",
            "{name, \"CorrMat\"|\"StatCorrMat\"|\"SystCorrMat\"",
            "|\"ThCorrMat\"|\"Scale\"}."];
      Abort[]];

    (* Measurements paths: experiment must exist in the Observable. *)
    If[MatchQ[tail, {"Measurements", _String, _String}],
      With[{expt = tail[[2]]},
        If[!KeyExistsQ[obsAssoc["Measurements"], expt],
          Print["ERROR: BuildLikelihood DataOverrides -- observable \"",
                name, "\" has no Measurements entry for experiment \"",
                expt, "\"."];
          Abort[]]]];

    (* Mode-mismatch detection: an ERROR if the override targets a
       schema (Combined: ExpErr/CorrMat, or Split: StatErr/SystErr/StatCorrMat/
       SystCorrMat) that the observable doesn't carry in its registry. *)
    Module[{leaf, isCombinedLeaf, isSplitLeaf, hasCombinedExp, hasSplitExp,
            hasCombinedCM, hasSplitCM, expt0, measurements},
      leaf = Last[tail];
      measurements = obsAssoc["Measurements"];
      expt0 = If[MatchQ[tail, {"Measurements", _String, _String}], tail[[2]], None];
      hasCombinedExp = expt0 =!= None &&
                      KeyExistsQ[measurements[expt0], "ExpErr"];
      hasSplitExp    = expt0 =!= None &&
                      (KeyExistsQ[measurements[expt0], "StatErr"] ||
                       KeyExistsQ[measurements[expt0], "SystErr"]);
      hasCombinedCM  = KeyExistsQ[obsAssoc, "CorrMat"];
      hasSplitCM     = KeyExistsQ[obsAssoc, "StatCorrMat"] ||
                       KeyExistsQ[obsAssoc, "SystCorrMat"];
      isCombinedLeaf = MatchQ[leaf, "ExpErr" | "CorrMat"];
      isSplitLeaf    = MatchQ[leaf, "StatErr" | "SystErr" | "StatCorrMat" | "SystCorrMat"];
      Which[
        (* combined override on split-only obs *)
        leaf === "ExpErr" && !hasCombinedExp && hasSplitExp,
          Print["ERROR: BuildLikelihood DataOverrides -- observable \"",
                name, "\" uses split (StatErr/SystErr) schema; cannot ",
                "override ExpErr. ",
                "(Override StatErr or SystErr instead.)"];
          Abort[],
        leaf === "CorrMat" && !hasCombinedCM && hasSplitCM,
          Print["ERROR: BuildLikelihood DataOverrides -- observable \"",
                name, "\" uses split (StatCorrMat/SystCorrMat) schema; ",
                "cannot override CorrMat. ",
                "(Override StatCorrMat or SystCorrMat instead.)"];
          Abort[],
        (* split override on combined-only obs *)
        MatchQ[leaf, "StatErr" | "SystErr"] && hasCombinedExp && !hasSplitExp,
          Print["ERROR: BuildLikelihood DataOverrides -- observable \"",
                name, "\" uses combined (ExpErr) schema; cannot override ",
                leaf, ". (Override ExpErr instead.)"];
          Abort[],
        (* a split matrix with no measurement on split vectors alone: ExpErr wins
           the vector axis, so the matrix would not be used (it was ignored) *)
        MatchQ[leaf, "StatCorrMat" | "SystCorrMat"] && !hasCombinedCM &&
          NoneTrue[Values[measurements], !KeyExistsQ[#, "ExpErr"] && (KeyExistsQ[#, "StatErr"] || KeyExistsQ[#, "SystErr"]) &],
          Print["ERROR: BuildLikelihood DataOverrides -- observable \"",
                name, "\" has no measurement with split errors alone (StatErr/SystErr without ExpErr); ",
                "an override of ", leaf, " would not be used. (Override CorrMat instead.)"];
          Abort[],
        MatchQ[leaf, "StatCorrMat" | "SystCorrMat"] && hasCombinedCM && !hasSplitCM,
          Print["ERROR: BuildLikelihood DataOverrides -- observable \"",
                name, "\" uses combined (CorrMat) schema; cannot override ",
                leaf, ". (Override CorrMat instead.)"];
          Abort[]
      ]
    ];

    (* Resolve original at the path for the dimension check. If the
       leaf is missing in the registry (legit for ThErr, or for split
       components being override-added), default-fill with the
       leaf's natural shape so a correctly-shaped override passes
       the dimension check. Vector leaves -> zero vector of length
       NBins; matrix leaves -> identity matrix of size NBins. *)
    original = Quiet[Check[obsAssoc[Sequence @@ tail], $Failed]];
    If[MissingQ[original] || original === $Failed,
      original = If[MatchQ[Last[tail],
                     "CorrMat" | "StatCorrMat" | "SystCorrMat" | "ThCorrMat"],
                    IdentityMatrix[obsAssoc["NBins"]],
                    ConstantArray[0., obsAssoc["NBins"]]]];

    If[Dimensions[value] =!= Dimensions[original],
      Print["ERROR: BuildLikelihood DataOverrides -- dimension mismatch ",
            "for ", path, ": expected ", Dimensions[original], ", got ",
            Dimensions[value], "."];
      Abort[]];

    (* The entries: a central value is a number, or an expression that is
       a number once its parameter atoms have values (a symbolic central
       is allowed); errors are real numbers that are not negative; a
       correlation matrix holds real numbers; a scale is a positive real
       number. Without this check a string or another object of the right
       shape would pass and end up in the chi^2. *)
    With[{leaf = Last[tail], flat = Flatten[{value}], realQ = (NumericQ[#] && TrueQ[Im[N[#]] == 0] &)},
      If[!Which[
          leaf === "Central", AllTrue[flat, numberOnceValuedQ],
          leaf === "Scale", AllTrue[flat, realQ[#] && N[#] > 0 &],
          MatchQ[leaf, "ExpErr" | "StatErr" | "SystErr" | "ThErr"], AllTrue[flat, realQ[#] && N[#] >= 0 &],
          True, AllTrue[flat, realQ]],
        Print["ERROR: BuildLikelihood DataOverrides -- the value for ", path,
              " has an entry that is not ", Which[leaf === "Central", "a number or an expression in the parameters",
                leaf === "Scale", "a positive real number",
                MatchQ[leaf, "ExpErr" | "StatErr" | "SystErr" | "ThErr"], "a real number >= 0", True, "a real number"],
              ": ", ToString[Short[InputForm[value], 2]], "."];
        Abort[]];
      (* a correlation matrix: unit diagonal, entries in [-1, 1], symmetric *)
      If[MatchQ[leaf, "CorrMat" | "StatCorrMat" | "SystCorrMat" | "ThCorrMat"],
        With[{pr = corrMatUnitsProblem[value], asym = Max[Abs[N[value] - Transpose[N[value]]]]},
          If[pr =!= "" || asym > 1.*^-12,
            Print["ERROR: BuildLikelihood DataOverrides -- the value for ", path, " is not a correlation matrix: ",
                  If[pr =!= "", pr, "it is not symmetric (max |M - M^T| = " <> ToString[asym, InputForm] <> ")"],
                  ". Give correlations, not covariances; the errors go in the error vectors."];
            Abort[]]]]];

    path -> value
  ];
(* corrMatUnitsProblem[m] -- "" for a correlation matrix (unit diagonal and
   every entry in [-1, 1], to 1e-9), else what is wrong with it. A variance
   typed in place of a correlation would otherwise pass, because the
   covariance assembled from it stays positive-definite (0.008^2 in MW's
   1 x 1 CorrMat moves its chi^2 from 0.3125 to 1.5621). A component matrix
   may be only semidefinite (fully correlated errors): that is not tested
   here. *)
corrMatUnitsProblem[m_] := Module[{d = Diagonal[N[m]], big = Max[Abs[N[m]]]},
  Which[
    Max[Abs[d - 1.]] > 1.*^-9, "a diagonal entry is not 1 (" <> ToString[First[SortBy[d, -Abs[# - 1.] &]], InputForm] <> ")",
    big > 1. + 1.*^-9, "an entry is outside [-1, 1] (" <> ToString[big, InputForm] <> ")",
    True, ""]];
(* bothFormsCheck[fn, overrides] -- a CorrMat and a StatCorrMat / SystCorrMat override of one
   observable: the CorrMat would be used and the others ignored. An ERROR in builds and in replays
   (a saved file may hold both) *)
bothFormsCheck[fn_String, parsed_Association] := With[{ks = Keys[parsed]},
  With[{both = Select[DeleteDuplicates[First /@ ks], MemberQ[ks, {#, "CorrMat"}] &&
                 (MemberQ[ks, {#, "StatCorrMat"}] || MemberQ[ks, {#, "SystCorrMat"}]) &]},
    If[both =!= {},
      Print["ERROR: ", fn, " DataOverrides -- ", StringRiffle[("\"" <> # <> "\"") & /@ both, ", "],
            ": a CorrMat and a StatCorrMat or SystCorrMat override of one observable; the CorrMat would be used ",
            "and the others ignored. Give one form."];
      Abort[]]]];
(* blockNameCheck[fn, blocks] -- a block given twice counts once (a repeated
   selection); one name for blocks with different contents is an ERROR naming
   the keys that differ (keeping the first of them would make the chi^2 depend
   on the order of the input, silently).
   Across the inputs of a merge every repeated name is an ERROR already
   (CHECK 1 of likCombinationChecks). *)
blockNameCheck[fn_String, blocks_List] := Module[{groups, bad, diff},
  (* the same block with its keys in another order is the same block *)
  groups = GroupBy[Select[blocks, AssociationQ], Lookup[#, "Name", Missing["NoName"]] &, DeleteDuplicatesBy[#, KeySort] &];
  bad = Select[groups, Length[#] > 1 &];
  diff[g_] := Select[Union @@ (Keys /@ g), Length[DeleteDuplicates[Lookup[g, #, Missing[]]]] > 1 &];
  If[Length[bad] > 0,
    Print["ERROR: ", fn, " -- one block name for different blocks: ",
          StringRiffle[KeyValueMap[(ToString[#1, InputForm] <> " (" <> ToString[Length[#2]] <> " blocks; they differ in " <>
            StringRiffle[diff[#2], ", "] <> ")") &, bad], "; "],
          ". A name identifies a block: give each block its own name."];
    Abort[]]];
validateDataOverride[other_] := (
  Print["ERROR: BuildLikelihood DataOverrides -- entry is not a ",
        "path-rule: ", other, "."];
  Abort[]);


(* ============================================================
   "Overrides" keys -> observable-name strings.

   A String key is taken as-is; a Symbol key by its SymbolName, so
   GamZ, Global`GamZ and System`Re all work. Anything else is not a
   name (an ERROR of checkOverrides): e.g. a key whose
   symbol had a value assigned (MW = 80.37 turns `MW -> x` into
   `80.37 -> x`), or ToExpression of a name containing "_", which
   parses as a pattern. On duplicate names the first rule wins, as
   with the ReplaceAll this replaces.
   ============================================================ *)
overrideKeyName[k_String] := k;
overrideKeyName[k_Symbol] := SymbolName[k];
overrideKeyName[_]        := Missing["NotAName"];

(* checkOverrides[fn, overrides] -- "Overrides": a list of rules observable
   name -> shift. An entry that is not a rule, a key that is not a name
   and a name that is not in the registry are ERRORs (ignored with a
   WARNING, a typo would give a likelihood without the override). A name of
   the registry that is not in the dataset is not used. Also for the
   stamped overrides of a replay. *)
checkOverrides[fn_String, overrides_] := Module[{badKeys, unknown},
  If[!(ListQ[overrides] && AllTrue[overrides, MatchQ[#, (Rule | RuleDelayed)[_, _]] &]),
    Print["ERROR: ", fn, " -- \"Overrides\" must be a list of rules ",
          "observable name -> shift; got ", ToString[Short[InputForm[overrides], 2]], "."];
    Abort[]];
  (* the key normalization of the lookup (overrideAssociation), so that a
     key that passes here is one that is applied *)
  badKeys = Select[First /@ overrides, !StringQ[overrideKeyName[#]] &];
  If[badKeys =!= {},
    Print["ERROR: ", fn, " -- override key(s) ", badKeys, " are not observable names. ",
          "Use the name as a string, e.g. \"ATLAS_tW_8TeV_inc\" -> ...; a symbol key works only for ",
          "names without \"_\" and only if the symbol has no value assigned."];
    Abort[]];
  unknown = Select[overrideKeyName /@ (First /@ overrides), StringQ[#] && !MemberQ[AllObsNames, #] &];
  If[unknown =!= {},
    Print["ERROR: ", fn, " -- unknown observable(s) in \"Overrides\": ",
          StringRiffle[(# <> " (did you mean " <>
            First[Nearest[AllObsNames, #, DistanceFunction ->
              (EditDistance[ToLowerCase[#1], ToLowerCase[#2]] &)]] <> "?)") & /@ unknown, ", "], "."];
    Abort[]]];

(* resolveOverrides[overrides] -- the overrides as the build uses them: each key the observable name as a string, each
   value evaluated once (a delayed rule now, in the session of the build), the first rule of a name kept. The likelihood
   stores this list, so that a replay, a merge or a file uses the expressions its chi^2 was built with (a delayed rule
   evaluated again at the replay could differ: a loop variable without a value would become a coordinate at 0, and a key
   symbol with a value at the replay would name another observable). *)
resolveOverrides[overrides_List] := DeleteDuplicatesBy[(overrideKeyName[First[#]] -> Last[#]) & /@ overrides, First];
(* the overrides stored in a likelihood are plain rules; a delayed one (in a file changed by hand, say) is refused when,
   evaluated now, it depends on a symbol that is not a variable of the likelihood: its value at the build is not known *)
delayedOverrideCheck[fn_String, lik_Association] := Module[{dl, extra},
  dl = Cases[Lookup[Lookup[lik, "Options", <||>], "Overrides", {}], _RuleDelayed];
  If[dl === {}, Return[Null, Module]];
  extra = Complement[likelihoodVariables[Last /@ dl], Lookup[lik, "Variables", {}]];
  If[extra =!= {},
    Print["ERROR: ", fn, " -- the likelihood holds a delayed override (", ToString[First[dl], InputForm], ") that now ",
          "depends on ", StringRiffle[ToString[#, InputForm] & /@ extra, ", "], ", which ",
          If[Length[extra] == 1, "is not a variable", "are not variables"], " of the likelihood: the value it had when the ",
          "likelihood was built is lost. Build it again (overrides are stored as evaluated at the build)."];
    Abort[]]];

overrideAssociation[overrides_List] := Association @ Reverse[
  (overrideKeyName[First[#]] -> Last[#]) & /@
    Select[overrides,
      MatchQ[#, (Rule | RuleDelayed)[_, _]] &&
        StringQ[overrideKeyName[First[#]]] &]];


(* ============================================================
   GetBSMShift -- per-observable shift, as a vector of length NBins.

   Truncation:
     "Linear"    -> entry["Linear"]                  (only c L terms)
     "Quadratic" -> entry["Linear"] + entry["Quadratic"]

   Overrides bypass RGE and truncation -- the user's override is
   taken as-is (whatever its shape). They are looked up by observable
   name via overrideAssociation.

   When rgeFunc and hiScale are both supplied, applies the RGE
   pipeline to the (possibly truncated) shift, per bin. The RGE
   pipeline here is the SINGLE-OBSERVABLE path, a helper that nothing in
   the build uses: BuildLikelihood goes through buildShiftInputs (batched
   rgeFunc calls) and the arrays.

   Implementation notes:
     - No `Expand` after substitution. The post-RGE shift sits in
       unexpanded tree form, which is sufficient for everything
       downstream and avoids the polynomial blowup.
     - The outputs of rgeFunc are not filtered: the user's rgeFunc is
       responsible for returning real-valued outputs already projected
       onto whatever high-scale WC subset they want to keep.
   ============================================================ *)
GetBSMShift[obsName_String, rgeFunc_, hiScale_,
            overrides_List, truncation_String:"Quadratic",
            pertOrder_String:"NLO"] :=
  Module[{ov = overrideAssociation[overrides], entry, orderEntry, shifts, scales, nBins, i},

    If[KeyExistsQ[ov, obsName], Return[ov[obsName]]];

    entry = ObsRegistry[obsName]["BSMShift"];

    (* Resolve perturbative order. New BSMShift entries are keyed by
       "LO" and (optionally) "NLO" sub-associations. NLO falls back to
       LO silently if the "NLO" sub-key is absent. *)
    orderEntry = Which[
      pertOrder === "NLO" && KeyExistsQ[entry, "NLO"], entry["NLO"],
      KeyExistsQ[entry, "LO"],                          entry["LO"],
      True,                                              entry];

    shifts = Switch[truncation,
      "Linear",    orderEntry["Linear"],
      "Quadratic", orderEntry["Linear"] + orderEntry["Quadratic"],
      _, Print["GetBSMShift: unknown EFTtruncation \"", truncation,
               "\". Falling back to Linear."];
         orderEntry["Linear"]];

    scales = overrideOrDefault[{obsName, "Scale"}, ObsRegistry[obsName]["Scale"]];
    nBins  = ObsRegistry[obsName]["NBins"];

    If[rgeFunc === None || hiScale === None, Return[shifts]];

    Table[
      Module[{shift = shifts[[i]], obsScale = scales[[i]], vars, evolved},
        vars    = Variables[shift];
        evolved = (rgeFunc[#, obsScale, hiScale]& /@ vars);
        shift /. Thread[vars -> evolved]],
      {i, nBins}]
  ];


(* ============================================================
   GetSMValue -- per-observable SM vector at the requested
   `smPredictions` and `pertOrder` choice.

     "OrderMatched"  -> SMValue["NLO"] when pertOrder="NLO"
                        (silent fallback to "LO" when "NLO" missing);
                        SMValue["LO"] when pertOrder="LO".
     "Best"          -> SMValue["best"] (the preferred stored SM,
                        typically NNLO QCD or NLO+EW).

   If SMValue is a flat list (no sub-keys, e.g. in an observable
   registered by the user), the list is returned as-is for any
   (smPredictions, pertOrder) request.
   ============================================================ *)
(* The optional `expt` arg drives the EWPOSMSet variant gate: when
   $EWPOSMSet === "Legacy" AND expt is a current-data experiment
   (LEP/SLD), the per-obs "SMValueAlt" overlay is used instead of
   the base "SMValue" (PDG 2025). FCC-ee experiments and the 3-arg
   form (expt -> None) always read the base PDG values, so the
   projections stay Asimov regardless of variant. *)
GetSMValue[obsName_String, smPredictions_String:"Best",
           pertOrder_String:"NLO", expt_:None] :=
  Module[{entry, alt, base},
    entry = ObsRegistry[obsName]["SMValue"];
    If[$EWPOSMSet === "Legacy" && currentDataExptQ[expt],
      alt = Lookup[ObsRegistry[obsName], "SMValueAlt", Missing[]];
      If[AssociationQ[alt] || ListQ[alt], entry = alt]];
    base = Which[
      (* a flat list, no sub-keys *)
      ListQ[entry], entry,
      (* an Association with three keys *)
      smPredictions === "Best" && KeyExistsQ[entry, "best"],
        entry["best"],
      smPredictions === "OrderMatched" && pertOrder === "NLO" &&
        KeyExistsQ[entry, "NLO"],
        entry["NLO"],
      smPredictions === "OrderMatched" && pertOrder === "LO" &&
        KeyExistsQ[entry, "LO"],
        entry["LO"],
      (* Defensive fallbacks: prefer LO over NLO over best. *)
      KeyExistsQ[entry, "LO"],   entry["LO"],
      KeyExistsQ[entry, "NLO"],  entry["NLO"],
      KeyExistsQ[entry, "best"], entry["best"],
      (* Last resort: just return whatever's there. *)
      True, entry];
    (* Parametric-SM layer: additive input-shift (SMShiftTable slot for
       the active mode) on top of whichever base set (PDG2025 / Legacy)
       is active; 0 at input shifts = 0. See $ParametricSM above. *)
    If[parametricSMActiveQ[obsName],
      base + parametricSMSlot[obsName],
      base]];

(* SMPrediction[obs, opts] -- public, read-only. The SM central
   value of an observable, one entry per bin: the SM baseline BuildLikelihood
   uses (via GetSMValue), so a shift r known relative to the SM becomes the
   absolute "Overrides" shift SMPrediction[obs] r (r one expression for every
   bin, or a list with one per bin). Options as in BuildLikelihood. Returns the
   default PDG 2025 set for the Z/W-pole observables ("EWPOSMSet" -> "Legacy"
   and "ParametricSM" are not covered). *)
Options[SMPrediction] = {"SMPredictions" -> "Best", "PertOrder" -> "NLO"};
SMPrediction[obs_String, opts : OptionsPattern[]] /;
  checkOptionNames[SMPrediction, Hold[{opts}], Keys[Options[SMPrediction]]] :=
  Module[{smp = OptionValue["SMPredictions"], po = OptionValue["PertOrder"]},
    If[!KeyExistsQ[ObsRegistry, obs],
      Print["ERROR: SMPrediction -- unknown observable \"", obs, "\" (did you mean \"",
        First[Nearest[AllObsNames, obs,
          DistanceFunction -> (EditDistance[ToLowerCase[#1], ToLowerCase[#2]] &)]], "\"?)."];
      Abort[]];
    If[!optionIsQ[smp, {"Best", "OrderMatched"}] || !optionIsQ[po, {"NLO", "LO"}],
      Print["ERROR: SMPrediction -- use \"SMPredictions\" -> \"Best\" | \"OrderMatched\" and ",
        "\"PertOrder\" -> \"NLO\" | \"LO\"; got ", ToString[smp, InputForm], " and ",
        ToString[po, InputForm], "."];
      Abort[]];
    (* never the parametric-SM shift, even when called during a parametric build *)
    Block[{$ParametricSM = False}, GetSMValue[obs, smp, po]]];
SMPrediction[args___] := (
  Print["ERROR: SMPrediction -- expected SMPrediction[\"observable\", opts]; got SMPrediction[",
        StringRiffle[ToString[#, InputForm] & /@ {args}, ", "], "]."];
  Abort[]);

(* BSMShift[obs, opts] -- public, read-only. The stored BSM shift of an observable at its own
   scale: <|"Linear" -> {one polynomial per bin}, "Quadratic" -> {one per bin}|>, the parts a build adds to
   SMPrediction[obs] (the quadratic part only under "EFTtruncation" -> "Quadratic"); "PertOrder" -> "NLO"
   (default) or "LO", the LO entry where an observable has no NLO one, as a build does. No running, no
   K-factor lift, no override. Named for any shift beyond the SM, not only in Wilson coefficients. *)
Options[BSMShift] = {"PertOrder" -> "NLO"};
BSMShift[obs_String, opts : OptionsPattern[]] /;
  checkOptionNames[BSMShift, Hold[{opts}], Keys[Options[BSMShift]]] :=
  Module[{po = OptionValue["PertOrder"], entry, e},
    If[!KeyExistsQ[ObsRegistry, obs],
      Print["ERROR: BSMShift -- unknown observable \"", obs, "\" (did you mean \"",
        First[Nearest[AllObsNames, obs,
          DistanceFunction -> (EditDistance[ToLowerCase[#1], ToLowerCase[#2]] &)]], "\"?)."];
      Abort[]];
    If[!optionIsQ[po, {"NLO", "LO"}],
      Print["ERROR: BSMShift -- \"PertOrder\" must be \"NLO\" or \"LO\"; got ", ToString[po, InputForm], "."];
      Abort[]];
    entry = ObsRegistry[obs]["BSMShift"];
    e = Which[po === "NLO" && KeyExistsQ[entry, "NLO"], entry["NLO"], KeyExistsQ[entry, "LO"], entry["LO"], True, entry];
    <|"Linear" -> e["Linear"], "Quadratic" -> Lookup[e, "Quadratic", 0 e["Linear"]]|>];
BSMShift[args___] := (
  Print["ERROR: BSMShift -- expected BSMShift[\"observable\", opts]; got BSMShift[",
        StringRiffle[ToString[#, InputForm] & /@ {args}, ", "], "]."];
  Abort[]);


(* ============================================================
   getBSMKFactorVec[obsName, pertOrder, smPredictions]
   ------------------------------------------------------------
   Returns the per-bin K-factor vector (length NBins) used to
   rescale the BSM shift when "BSMKFactorLift" -> True.

     K_bin = SMValue[smPredictionsKey]_bin / SMValue[pertOrder]_bin

   With the K-formula K = SM_baseline / sm_fixed_order, this gives:

     BSMKFactorLift + SMPredictions=Best:
        K = SMValue["best"] / SMValue[PertOrder]
        --> canonical multiplicative K-factor lift.

     BSMKFactorLift + SMPredictions=OrderMatched:
        K = 1 identically (the baseline is the fixed-order SM itself, also
        where an observable lacks the SM value at PertOrder)
        --> silent no-op (matches the additive prescription).

   Zero-fallback: any bin where SMValue[PertOrder] is below
   bsmKFactorZeroTol gets K_bin = 1 (no rescale).  This handles
   the L0 projection bins where SM_PertOrder = 0 cleanly without
   producing Infinity / NaN.
   ============================================================ *)
bsmKFactorZeroTol = 1.*^-30;

getBSMKFactorVec[obsName_String, pertOrder_String, smPredictions_String] :=
 Module[{nBin, smValueEntry, smBaselineVec, smFixedOrderVec, baselineKey, i},
  nBin = ObsRegistry[obsName]["NBins"];
  smValueEntry = ObsRegistry[obsName]["SMValue"];

  (* a flat list, without the sub-keys "LO", "NLO", "best": K is identically 1. *)
  If[ListQ[smValueEntry], Return[ConstantArray[1., nBin]]];
  (* OrderMatched: the baseline IS the fixed-order SM (GetSMValue falls back to "LO" where the order is
     missing, as the shift does), so the lift is the identity, also for an observable with "LO" and "best"
     but no "NLO" value (a baseline taken from "best" would give K = best/LO under "PertOrder" -> "NLO"). *)
  If[smPredictions === "OrderMatched", Return[ConstantArray[1., nBin]]];

  baselineKey = If[smPredictions === "Best", "best", pertOrder];

  smBaselineVec   = N @ Lookup[smValueEntry, baselineKey,
                       Lookup[smValueEntry, "best",
                         Lookup[smValueEntry, "LO", ConstantArray[1., nBin]]]];
  smFixedOrderVec = N @ Lookup[smValueEntry, pertOrder,
                       Lookup[smValueEntry, "LO",
                         Lookup[smValueEntry, "best", ConstantArray[1., nBin]]]];

  (* Length sanity: if either vector is the wrong length, bail to 1s. *)
  If[Length[smBaselineVec] =!= nBin || Length[smFixedOrderVec] =!= nBin,
    Return[ConstantArray[1., nBin]]];

  Table[
    If[Abs[smFixedOrderVec[[i]]] > bsmKFactorZeroTol,
       smBaselineVec[[i]] / smFixedOrderVec[[i]],
       1.],
    {i, nBin}]
];


(* ============================================================
   Internal accessors. All return vectors of length NBins.
   Each routes through overrideOrDefault so per-build "DataOverrides"
   transparently substitute the underlying ObsRegistry value.
   ============================================================ *)

(* obsMeas[obsName, expt] -- guarded fetch of the per-(obs, expt)
   Measurement Association. Turns a missing observable, or a block whose
   "Experiment" doesn't match any registered measurement, into a clear
   error (naming the available experiments) instead of a cryptic Part
   failure deep in the chi^2 build. Every data accessor routes its
   Measurements lookup through this. A missing *experiment* aborts; a
   missing inner *field* (e.g. StatErr on a combined-mode obs) is still
   handled by each accessor's own Lookup-with-default, so valid data is
   unaffected. *)
obsMeas[obsName_, expt_] := Module[{entry, meas},
  entry = Lookup[ObsRegistry, obsName, Missing["UnknownObs"]];
  If[!AssociationQ[entry],
    Print["ERROR: data accessor -- unknown observable \"", obsName,
          "\" (not in ObsRegistry)."];
    Abort[]];
  meas = Lookup[entry, "Measurements", <||>];
  If[!KeyExistsQ[meas, expt],
    Print["ERROR: data accessor -- observable \"", obsName,
          "\" has no measurement at experiment \"", expt,
          "\".  Available experiment(s): ", Keys[meas], "."];
    Abort[]];
  meas[expt]];

(* safeInverse[m, label] -- invert a covariance matrix with a clear
   diagnostic on singularity. A degenerate covariance (a zero error
   vector, or a rank-deficient CorrMat supplied via DataOverrides) would
   otherwise surface as a raw Inverse::sing or silently propagate
   ComplexInfinity into the chi^2. Failure is detected from the RESULT
   (unevaluated, or carrying ComplexInfinity/Indeterminate) rather than
   from Det: a small-scale-but-invertible covariance (e.g. FCC-ee with
   ~1e-5 errors) has a tiny nonzero Det and must NOT trip the guard. *)
safeInverse[m_, label_:"a block"] := Module[{inv},
  inv = Quiet[Inverse[m]];
  If[!MatrixQ[inv, NumericQ] ||
     !FreeQ[inv, DirectedInfinity | Indeterminate],
    Print["ERROR: chi^2 build -- singular / non-invertible covariance ",
          "for ", label, ".  Check for a zero error vector or a ",
          "degenerate correlation matrix (e.g. set via DataOverrides)."];
    Abort[]];
  inv];

(* checkOptionNames[fn, Hold[{opts}], valid] -- used as a Condition on
   every public function that takes options: True if each given option
   name is valid, else an ERROR naming the unknown option(s) with the
   closest valid name, then Abort[]. (Mathematica alone only prints
   OptionValue::nodef and carries on with the DEFAULT, so a typo such as
   "EFTTruncation" or "Scenarios" silently changed the result.) Names are
   read from the HELD options, so no option VALUE is evaluated
   (BuildLikelihood is HoldRest to keep ParallelInit unevaluated). String
   and Symbol names are equivalent (Scenario / "Scenario"). Option
   containers are unpacked: lists nested to any depth, and a variable
   holding options (o = {...}; f[..., o]) -- read from its STORED value
   (OwnValues, held), so nothing in it is evaluated, not even a value
   defined later with := ; a variable that refers to itself is visited
   once. A variable used as a NAME (op = "X"; f[..., op -> v]) is checked
   by its value, as OptionValue would read it. *)
heldOptionNames[h_] := heldOptionNames[h, {}];
heldOptionNames[Hold[(Rule | RuleDelayed)[n_, _]], _] := {heldOptionName[Hold[n]]};
heldOptionNames[Hold[l_List], seen_] :=
  Join @@ (heldOptionNames[#, seen] & /@ Cases[Hold[l], e_ :> Hold[e], {2}]);
heldOptionNames[Hold[s_Symbol], seen_] /; OwnValues[s] =!= {} && !MemberQ[seen, Hold[s]] :=
  heldOptionNames[Replace[Extract[OwnValues[s], {1, 2}, Hold], Hold[x___] :> Hold[{x}]],
                  Append[seen, Hold[s]]];
heldOptionNames[_, _] := {};
heldOptionName[Hold[n_String]] := n;
heldOptionName[Hold[n_Symbol]] /; OwnValues[n] =!= {} :=
  With[{v = n}, Which[StringQ[v], v, Head[v] === Symbol, SymbolName[v],
                      True, ToString[v, InputForm]]];
heldOptionName[Hold[n_Symbol]] := SymbolName[Unevaluated[n]];
heldOptionName[Hold[n_]] := ToString[Unevaluated[n], InputForm];

checkOptionNames[fn_Symbol, held_Hold, valid_List] := Module[
  {given, validS, bad},
  validS = Replace[valid, s_Symbol :> SymbolName[s], {1}];
  given = heldOptionNames[held];
  bad = DeleteDuplicates @ Select[given, !MemberQ[validS, #] &];
  If[bad =!= {},
    Print["ERROR: ", SymbolName[fn], " -- unknown option name(s): ",
      StringRiffle[("\"" <> # <> "\" (did you mean \"" <>
          First[Nearest[validS, #, DistanceFunction ->
            (EditDistance[ToLowerCase[#1], ToLowerCase[#2]] &)]] <> "\"?)") & /@ bad,
        ", "],
      ". Valid options: ", StringRiffle[validS, ", "], "."];
    Abort[]];
  True];

(* checkBlockSigma[sigma, name, expt] -- the assembled block covariance must
   be a valid covariance: numeric, positive variances, symmetric and
   positive-definite. PD is tested on the correlation-normalized matrix
   (scale-free, so FCC-ee's tiny errors don't matter) with a Cholesky
   decomposition; no eigenvalue threshold (the smallest normalized
   eigenvalue of a valid, strongly correlated block can be 1e-5 or
   less). Catches user-supplied correlations (|rho| > 1, inconsistent
   or asymmetric matrices via DataOverrides / custom blocks) and zero
   errors, which safeInverse would only catch if exactly singular.
   Symmetry is also tested on the normalized matrix (tolerance 1e-10 in
   correlation units): relative to the largest entry, an asymmetry between
   bins with small variances would pass unseen. *)
checkBlockSigma[sigma_, name_, expt_] := Module[{d, asym, c},
  If[!MatrixQ[sigma, NumericQ],
    Print["ERROR: BuildBlockSigma -- block \"", name, "\" (experiment \"",
          expt, "\"): the covariance is not a numeric matrix."];
    Abort[]];
  d = Diagonal[sigma];
  If[!AllTrue[d, Positive],
    Print["ERROR: BuildBlockSigma -- block \"", name, "\" (experiment \"",
          expt, "\"): non-positive variance at bin(s) ",
          Flatten @ Position[d, x_ /; !Positive[x], {1}, Heads -> False],
          " -- check for zero errors (e.g. an error scale of 0)."];
    Abort[]];
  c = sigma / Outer[Times, Sqrt[d], Sqrt[d]];
  asym = Max[Abs[c - Transpose[c]]];
  If[!(asym <= 1.*^-10),
    Print["ERROR: BuildBlockSigma -- block \"", name, "\" (experiment \"",
          expt, "\"): the covariance is not symmetric (largest asymmetry of ",
          "the correlation-normalized matrix ", asym,
          "). Check its correlation matrices."];
    Abort[]];
  c = (c + Transpose[c]) / 2;
  If[!MatrixQ[Quiet[CholeskyDecomposition[c]], NumericQ],
    Print["ERROR: BuildBlockSigma -- block \"", name, "\" (experiment \"",
          expt, "\"): the covariance is not positive-definite (smallest ",
          "eigenvalue of the correlation-normalized matrix ",
          Min[Eigenvalues[c]], "). Check the correlations (|rho| <= 1 and ",
          "mutually consistent)."];
    Abort[]];
  sigma];

(* Priority: explicit DataOverride > AsimovCentrals (if $AsimovKey
   is set) > registry. The Asimov branch only fires when there's
   no per-(obs, expt) DataOverride on "Central"; this lets the
   user mix Asimov-for-most + real-data-for-some via DataOverrides.
   Note: KeyExistsQ does not interpret Key[list] the same way Lookup
   does, so we use Lookup with a sentinel instead of KeyExistsQ. *)
GetCentral[obsName_, expt_] := Module[
  {path = {obsName, "Measurements", expt, "Central"}, ov, asim},
  ov = Lookup[$DataOverrides, Key[path], $unsetCentral];
  If[ov =!= $unsetCentral, Return[ov]];
  If[$AsimovKey =!= None,
    asim = getAsimovCentral[obsName, expt];
    If[!MissingQ[asim], Return[asim]]];
  obsMeas[obsName, expt]["Central"]];

(* GetStatErr / GetSystErr: split-schema per-bin error vectors.
   Default to zero vector if absent (combined-mode observables won't
   have these and will be exposed only via GetExpErr).
   Multiplied by $ErrScales["Stat"|"Syst"] on read (defaults 1.0). *)
GetStatErr[ obsName_, expt_] :=
  errScaleFor["Stat"] *
  overrideOrDefault[{obsName, "Measurements", expt, "StatErr"},
    Lookup[obsMeas[obsName, expt], "StatErr",
           ConstantArray[0., ObsRegistry[obsName]["NBins"]]]];

GetSystErr[ obsName_, expt_] :=
  errScaleFor["Syst"] *
  overrideOrDefault[{obsName, "Measurements", expt, "SystErr"},
    Lookup[obsMeas[obsName, expt], "SystErr",
           ConstantArray[0., ObsRegistry[obsName]["NBins"]]]];

(* GetExpErr: combined per-bin exp error. Honours combined > split
   priority -- if "ExpErr" is in the registry (one combined error), use
   it directly; otherwise compute sqrt(stat^2 + syst^2) from the
   split fields. DataOverrides on "ExpErr" still take effect via
   overrideOrDefault. Combined branch is multiplied by
   $ErrScales["Exp"]; the Split fallback receives Stat/Syst scales
   transitively via GetStatErr/GetSystErr (ExpErrScale is not
   re-applied there -- it would double-scale).  *)
GetExpErr[ obsName_, expt_] := Module[{registryExp},
  registryExp = Lookup[obsMeas[obsName, expt], "ExpErr",
                       Missing["NotInRegistry"]];
  If[!MissingQ[registryExp],
    errScaleFor["Exp"] *
      overrideOrDefault[{obsName, "Measurements", expt, "ExpErr"}, registryExp],
    (* Split mode: combine stat and syst (each already scaled). *)
    Sqrt[GetStatErr[obsName, expt]^2 + GetSystErr[obsName, expt]^2]
  ]];

(* GetThErr: per-bin theory error. Multiplied by $ErrScales["Th"]
   on read (default 1.0). Scaling a scalar 0 or zero-vector default
   is still zero, so the multiplication is safe across both forms.
   EWPOSMSet variant: under "Legacy" on a current-data experiment
   (LEP/SLD), the per-measurement "ThErrAlt" overlay is used if
   present (= 0 for the Current Z-pole observables; the W-pole ones have
   none and keep their theory error); otherwise the base "ThErr" (the
   intrinsic SM theory error under the default). FCC-ee always reads base ThErr.
   A "DataOverrides" rule for "ThErr" wins in every mode, also over the
   Legacy overlay. *)
GetThErr[  obsName_, expt_] := Module[{meas, base},
  meas = obsMeas[obsName, expt];
  base = overrideOrDefault[{obsName, "Measurements", expt, "ThErr"},
    If[$EWPOSMSet === "Legacy" && currentDataExptQ[expt] && KeyExistsQ[meas, "ThErrAlt"],
      meas["ThErrAlt"],
      Lookup[meas, "ThErr", ConstantArray[0., ObsRegistry[obsName]["NBins"]]]]];
  errScaleFor["Th"] * base];

(* For ThErr: an error stored as one number (0, say) is taken for every
   bin: a vector of length NBins. *)
broadcastVec[v_?NumericQ, n_Integer] := ConstantArray[v, n];
broadcastVec[v_List, n_Integer]      := If[Length[v] === n, v, ConstantArray[v, n][[1]]];

(* getObsExpCov -- per-observable nBin x nBin experimental covariance
   matrix. Resolves the (vector, matrix) input combination using
   Combined > Split priority applied INDEPENDENTLY at each axis:

   Vector resolution (effective per-bin sigma):
     1. If "ExpErr" present at the (obs, expt) Measurement: use it.
     2. Else if "StatErr" or "SystErr" present: sqrt(stat^2 + syst^2)
        (missing component defaults to zero vector).
     3. Else: load-time error (caught by scanObsRegistrySchema).

   Matrix resolution (correlation structure -> full Sigma):
     1. If "CorrMat" present at obs level:
          Sigma = diag(sigma) . CorrMat . diag(sigma)
        Used uniformly whether sigma came from ExpErr or sqrt(stat^2+syst^2).
        This is the "promote CorrMat to Combined" rule for mixed inputs.
     2. Else if any Split matrix ("StatCorrMat" or "SystCorrMat") present
        AND Split vectors are available:
          Sigma = diag(stat) . StatCorrMat . diag(stat)
                + diag(syst) . SystCorrMat . diag(syst)
        Missing component matrix defaults to identity.
     3. Else if Split matrices present but only ExpErr (no Split vectors):
        Split matrices cannot be applied to a Combined vector. Fall back
        to identity correlation: Sigma = diag(ExpErr^2).
        (Diagnosed once at load time.)
     4. Else (no matrices): Sigma = diag(sigma^2).

   Honors DataOverrides on whichever fields the observable carries.  *)
getObsExpCov[obsName_String, expt_String] := Module[
  {nBin, measEntry, hasExpErr, hasStatErr, hasSystErr,
   hasCorrMat, hasStatCM, hasSystCM,
   ee, cm, stat, syst, statCM, systCM, sigma},
  nBin       = ObsRegistry[obsName]["NBins"];
  measEntry  = obsMeas[obsName, expt];
  hasExpErr  = KeyExistsQ[measEntry, "ExpErr"];
  hasStatErr = KeyExistsQ[measEntry, "StatErr"];
  hasSystErr = KeyExistsQ[measEntry, "SystErr"];
  (* a matrix given in "DataOverrides" counts as a stored one: otherwise an
     override of a matrix the registry does not carry would not be used (the
     identity would be taken) *)
  hasCorrMat = KeyExistsQ[ObsRegistry[obsName], "CorrMat"] || MemberQ[Keys[$DataOverrides], {obsName, "CorrMat"}];
  hasStatCM  = KeyExistsQ[ObsRegistry[obsName], "StatCorrMat"] || MemberQ[Keys[$DataOverrides], {obsName, "StatCorrMat"}];
  hasSystCM  = KeyExistsQ[ObsRegistry[obsName], "SystCorrMat"] || MemberQ[Keys[$DataOverrides], {obsName, "SystCorrMat"}];

  (* ---- Vector resolution: build the effective per-bin sigma. ---- *)
  Which[
    hasExpErr,
      (* Combined vector wins. Route via GetExpErr so $ErrScales["Exp"]
         applies uniformly (the accessor handles DataOverrides too). *)
      sigma = N[GetExpErr[obsName, expt]],
    hasStatErr || hasSystErr,
      (* Split vectors -> quadrature combine; missing defaults to 0 *)
      stat = N[GetStatErr[obsName, expt]];
      syst = N[GetSystErr[obsName, expt]];
      sigma = Sqrt[stat^2 + syst^2],
    True,
      (* Should be caught by scanObsRegistrySchema, but fail safe. *)
      Print["ERROR: getObsExpCov[", obsName, ", ", expt,
            "] -- no experimental error specified (need ExpErr, ",
            "or StatErr/SystErr in the Measurement)."];
      Abort[]];

  (* ---- Matrix resolution: combine sigma with correlation structure. *)
  Which[
    hasCorrMat,
      (* Combined matrix wins (covers cases 2, 3, 6, 8 in the
         resolution table, plus case 10 sub-case where CorrMat is
         present alongside Split inputs). DataOverrides on CorrMat
         applied. *)
      cm = N[overrideOrDefault[{obsName, "CorrMat"},
                               Lookup[ObsRegistry[obsName], "CorrMat", IdentityMatrix[nBin]]]];
      Return[DiagonalMatrix[sigma] . cm . DiagonalMatrix[sigma]],
    !hasExpErr && (hasStatCM || hasSystCM) && (hasStatErr || hasSystErr),
      (* Pure Split formula -- ExpErr is NOT present (otherwise it would
         have won the vector axis; Split CMs cannot be combined with a
         Combined sigma vector). GetStatErr / GetSystErr are called
         unconditionally so DataOverrides on a missing component
         (e.g. override-adds StatErr to an obs that has only SystErr in
         the registry) participate -- the accessors default missing
         registry entries to zero and honor overrides. *)
      stat   = N[GetStatErr[obsName, expt]];
      syst   = N[GetSystErr[obsName, expt]];
      statCM = N[overrideOrDefault[{obsName, "StatCorrMat"},
                  Lookup[ObsRegistry[obsName], "StatCorrMat", IdentityMatrix[nBin]]]];
      systCM = N[overrideOrDefault[{obsName, "SystCorrMat"},
                  Lookup[ObsRegistry[obsName], "SystCorrMat", IdentityMatrix[nBin]]]];
      Return[DiagonalMatrix[stat] . statCM . DiagonalMatrix[stat]
           + DiagonalMatrix[syst] . systCM . DiagonalMatrix[syst]],
    True,
      (* No usable correlation matrix. Cases:
           5: Split vectors, no CMs
           7: ExpErr + Split CMs but no Split vectors (Split CMs unusable
              with a Combined sigma -- diagnosed once at load time)
           9: ExpErr only, no matrices
          10: ExpErr + Split inputs but no CorrMat (ExpErr won on the
              vector axis; Split CMs cannot be applied to a Combined
              sigma -- same as case 7 outcome)
         Identity correlation: Sigma = diag(sigma^2). *)
      Return[DiagonalMatrix[sigma^2]]
  ]
];


(* ============================================================
   BuildBlockSigma -- assemble the full (sum NBins) x (sum NBins)
   covariance matrix for one block (buildArrays inverts it once).

   Recipe:
     - For each observable in the block, contribute a per-obs
       block-diagonal piece:
           sigE_i CorrMat_ij sigE_j  +  sigT_i ThCorrMat_ij sigT_j
       placed at the observable's slice on the diagonal.
     - For each shared systematic vector v in block["SharedSys"],
       concatenate per-obs Vec values into a length-(sum NBins) vector
       and add v . Transpose[v] (rank-1 outer product).
     - For block-level inter-observable CorrMat (used e.g. by the
       Z-pole blocks of LEP/SLD and FCC-ee): treat as identity if
       absent. If present it must be a numeric totalN x totalN matrix,
       otherwise the build stops with an ERROR. For new cross-obs
       experimental correlations, prefer SharedSys.
   ============================================================ *)
BuildBlockSigma[block_Association] :=
  Module[{obsList, expt, n, slices, totalN, sigTFull,
          sigmaExpBlocks, sigmaExp, corrMatTh, sigma, sharedSys, i, j, k, sys},

    obsList = block["Observables"];
    expt    = block["Experiment"];
    n       = ObsRegistry[#]["NBins"]& /@ obsList;
    totalN  = Total[n];

    (* every correlation matrix of its observables, stored or overridden, at each build: also one
       registered after the load (RegisterObs in a loaded kernel) *)
    Scan[Function[o, Scan[Function[leaf,
        With[{m = overrideOrDefault[{o, leaf}, Lookup[ObsRegistry[o], leaf, Missing[]]]},
          If[MatrixQ[m, NumericQ] && corrMatUnitsProblem[m] =!= "",
            Print["ERROR: BuildBlockSigma -- the ", leaf, " of observable \"", o, "\" is not a correlation matrix: ",
                  corrMatUnitsProblem[m], ". Give correlations; the errors go in the error vectors."];
            Abort[]]]],
      {"CorrMat", "StatCorrMat", "SystCorrMat", "ThCorrMat"}]], obsList];

    slices = FoldList[Plus, 0, n];
    slices = Table[Range[slices[[k]] + 1, slices[[k+1]]], {k, Length[obsList]}];

    sigTFull = Flatten[Table[N[broadcastVec[GetThErr[obsList[[k]], expt], n[[k]]]],
                              {k, Length[obsList]}]];

    (* Experimental covariance for the block.
       Block-level "CorrMat" path (blocks with correlations between
       observables): treat the block CorrMat as the full totalN x totalN
       correlation matrix and use the stacked GetExpErr vector.
       Default path: per-observable cov blocks (via getObsExpCov, which
       handles combined vs split mode) assembled block-diagonal.
       A present-but-malformed block CorrMat (e.g. an undefined symbol
       because the file defining it was not loaded) is a hard error, not
       a silent fall-through to the block-diagonal path. *)
    If[KeyExistsQ[block, "CorrMat"] &&
       !(MatrixQ[block["CorrMat"], NumericQ] &&
         Dimensions[block["CorrMat"]] === {totalN, totalN}),
      Print["ERROR: BuildBlockSigma -- block \"", block["Name"],
            "\" (experiment \"", expt, "\") has a \"CorrMat\" that is ",
            With[{cm = block["CorrMat"]},
              If[MatrixQ[cm],
                "a " <> StringRiffle[ToString /@ Dimensions[cm], " x "] <>
                  " matrix" <> If[MatrixQ[cm, NumericQ], "",
                                  " with non-numeric entries"],
                ToString[Short[InputForm[cm], 1]]]],
            "; expected a numeric ", totalN, " x ", totalN, " matrix. ",
            "An undefined symbol usually means the file defining it was ",
            "not loaded (e.g. loadEras)."];
      Abort[]];
    If[KeyExistsQ[block, "CorrMat"] && corrMatUnitsProblem[block["CorrMat"]] =!= "",
      Print["ERROR: BuildBlockSigma -- the \"CorrMat\" of block \"", block["Name"], "\" (experiment \"", expt,
            "\") is not a correlation matrix: ", corrMatUnitsProblem[block["CorrMat"]], "."];
      Abort[]];
    sigmaExp = If[KeyExistsQ[block, "CorrMat"] &&
                  Dimensions[block["CorrMat"]] === {totalN, totalN},
      Module[{sigEFull, k, full, own, blk, sc, dev},
        sigEFull = Flatten[Table[N[GetExpErr[obsList[[k]], expt]],
                                  {k, Length[obsList]}]];
        full = Outer[Times, sigEFull, sigEFull] * N[block["CorrMat"]];
        (* each observable's own experimental covariance (its matrices, or a
           DataOverrides of them), which its pull row uses, must be the
           block's for it: otherwise an edited file or an override would move
           the pull row and leave the chi^2 as it was; in builds and in
           replays *)
        Do[own = getObsExpCov[obsList[[k]], expt];
          blk = full[[slices[[k]], slices[[k]]]];
          sc  = Outer[Times, Abs[sigEFull[[slices[[k]]]]], Abs[sigEFull[[slices[[k]]]]]];
          dev = Max[Abs[own - blk] / (sc + 10.^-300)];
          If[!(dev <= 1.*^-9),
            Print["ERROR: BuildBlockSigma -- observable \"", obsList[[k]], "\" in block \"", block["Name"],
                  "\" (experiment \"", expt, "\"): its own experimental correlations (its CorrMat / StatCorrMat / ",
                  "SystCorrMat, or a \"DataOverrides\" of them) differ from those the block's \"CorrMat\" gives it ",
                  "(largest difference ", ToString[dev, InputForm], " in correlation units). The block's matrix sets the ",
                  "chi^2, the observable's its pull row: make them agree, or isolate the observable (which drops its ",
                  "correlations with the other observables of the block)."];
            Abort[]],
          {k, Length[obsList]}];
        full
      ],
      sigmaExpBlocks = Table[getObsExpCov[obsList[[k]], expt],
                              {k, Length[obsList]}];
      ArrayFlatten[Table[
        If[i === j, sigmaExpBlocks[[i]], 0.],
        {i, Length[obsList]}, {j, Length[obsList]}]]
    ];

    (* Theory correlation is currently per-observable only (no block-level
       cross-obs theory correlations defined). Same block-diagonal shape
       via ArrayFlatten. *)
    corrMatTh = Module[{cmsTh, i, j, k},
      cmsTh = Table[
        N[overrideOrDefault[{obsList[[k]], "ThCorrMat"},
            ObsRegistry[obsList[[k]]]["ThCorrMat"]]],
        {k, Length[obsList]}];
      ArrayFlatten[Table[
        If[i === j, cmsTh[[i]], 0],
        {i, Length[obsList]}, {j, Length[obsList]}]]];

    sigma = sigmaExp + (Outer[Times, sigTFull, sigTFull] * corrMatTh);

    (* Shared systematics: each contributes a rank-1 outer product. *)
    sharedSys = Lookup[block, "SharedSys", {}];
    Do[
      Module[{perObs = sys["Vec"], v, k},
        v = Flatten[Table[Lookup[perObs, obsList[[k]],
                                 ConstantArray[0., n[[k]]]], {k, Length[obsList]}]];
        v = N[v];
        sigma += Outer[Times, v, v]
      ],
      {sys, sharedSys}];

    checkBlockSigma[sigma, block["Name"], expt]
  ];


(* ============================================================
   obsOwnSigma[obs, expt] -- the observable's OWN covariance, for its
   pull rows: its experimental covariance (getObsExpCov, combined or
   split) plus its theory covariance, validated. Not a slice of the
   block's covariance (no block CorrMat, no shared systematics): an
   invalid own correlation can hide behind a valid block covariance and
   would give a negative pull, so it is validated here, and only when
   pull rows are built.
   pullBinNames[obs, nk] -- the names of the rows of "Pulls" -> "bins":
   the observable's "BinLabels"; else its display name (with [i] for
   several bins); else obs[i].
   ============================================================ *)
obsOwnSigma[obs_, expt_] := Module[
  {nk = ObsRegistry[obs]["NBins"], sigT, sigmaExpObs, sigmaObs},
  sigT        = N[broadcastVec[GetThErr[obs, expt], nk]];
  sigmaExpObs = getObsExpCov[obs, expt];
  sigmaObs    = With[
    {cmTh = N[overrideOrDefault[{obs, "ThCorrMat"}, ObsRegistry[obs]["ThCorrMat"]]]},
    sigmaExpObs + (Outer[Times, sigT, sigT] * cmTh)];
  checkBlockSigma[sigmaObs,
    ToString[obs] <> " (its own covariance, for its pull row)", expt]];

pullBinNames[obs_, nk_] := Lookup[ObsRegistry[obs], "BinLabels",
  With[{dn = If[AssociationQ[ObsDisplayNames],
               Lookup[ObsDisplayNames, obs, None], None]},
    Which[
      StringQ[dn] && nk === 1, {dn},
      StringQ[dn], Module[{i}, Table[dn <> "[" <> ToString[i] <> "]", {i, nk}]],
      True, Module[{i}, Table[ToString[obs] <> "[" <> ToString[i] <> "]", {i, nk}]]]]];

(* THE NUMBER OF THREADS. Mathematica splits the larger matrix operations over as many threads as there are fast
   cores. For Maeli's functions 4 are as fast as more on a quiet computer (a build with a variable high scale is
   twice as fast as with 1, most else does not depend on the number), and on a busy computer the many threads wait
   for one another: 12 threads on 12 busy cores were more than six times slower than 4. So a function of Maeli runs
   with at most $MaeliThreads threads, by default 4, or half the number of cores if that is less. The number of the
   session is put back when the function ends, also after an abort: it is the user's, whose own large matrix
   products do gain from more threads. It is only ever lowered: parallel kernels, which have 1, keep it; it is put
   back in any case, since a running function of the user may have changed it.
   maeliThreads[body] does this; inside a function of Maeli it does nothing. *)
If[!ValueQ[$MaeliThreads], $MaeliThreads = Max[1, Min[4, Quotient[$ProcessorCount, 2]]]];
$maeliThreadsOn = False;     (* True while a function of Maeli runs *)
(* the names of the numbers in the system options (the second one exists on Intel processors only) *)
$maeliThreadsKeys = Intersection[{"ParallelThreadNumber", "MKLThreadNumber"}, First /@ ("ParallelOptions" /. SystemOptions["ParallelOptions"])];
(* {the numbers now, the numbers for Maeli}, as system options *)
maeliThreadsPlan[] := With[{now = $maeliThreadsKeys /. ("ParallelOptions" /. SystemOptions["ParallelOptions"])},
  Which[
    $MaeliThreads === Automatic, {None, None},
    !(IntegerQ[$MaeliThreads] && $MaeliThreads > 0),
      Print["ERROR: $MaeliThreads must be a positive whole number or Automatic; got ", ToString[$MaeliThreads, InputForm], "."];
      Abort[],
    True, {"ParallelOptions" -> Thread[$maeliThreadsKeys -> now],
           "ParallelOptions" -> Thread[$maeliThreadsKeys -> (Min[#, $MaeliThreads] & /@ now)]}]];
SetAttributes[maeliThreads, HoldAll];
maeliThreads[body_] /; TrueQ[$maeliThreadsOn] := body;
maeliThreads[body_] := Block[{$maeliThreadsOn = True, $maeliThreadsNow = maeliThreadsPlan[]},
  If[First[$maeliThreadsNow] === None, body,
    Internal`WithLocalSettings[SetSystemOptions[Last[$maeliThreadsNow]], body, SetSystemOptions[First[$maeliThreadsNow]]]]];
(* maeliThreadsFor[f]: a call of f from outside runs within maeliThreads. The rule stands before the definitions of f, which
   stay as they are; f must have a definition for every argument (an unevaluated call would be tried again for ever) *)
maeliThreadsFor[f_Symbol] := (DownValues[f] = Prepend[DeleteCases[DownValues[f], r_ /; !FreeQ[r, maeliThreads]],
  HoldPattern[f[args___] /; !TrueQ[$maeliThreadsOn]] :> maeliThreads[f[args]]];);

(* "SymbolicChi2" -> Automatic writes lik["Chi2"] and the symbolic pull
   table when the chi^2 has at most this many terms (an upper bound,
   arraysSymbolicBound); above it they are Missing["NotBuilt"] and the
   likelihood is used through the accessors. *)
$SymbolicChi2MaxTerms = 1000000;

Options[BuildLikelihood] = {
  "RGEFunc"            -> None,
  "HiScale"            -> None,
  "BypassRGE"          -> False,
  "RGLoopOrder"        -> 2,         (* native running: 2 | 1 *)
  "FlavorSymmetry"     -> None,      (* None | a preset name | factors *)
  "Coefficients"       -> All,       (* All | the coordinates that are not
                                        zero at the high scale *)
  "Model"              -> None,      (* None | rules coefficient -> expression
                                        in the parameters of a model *)
  "Overrides"          -> {},
  "DataOverrides"      -> {},
  "EFTtruncation"      -> "Linear",    (* "Linear" | "Quadratic" *)
  "PertOrder"          -> "NLO",
  "SMPredictions"      -> "Best",
  "BSMKFactorLift"     -> False,
  "StatErrScale"       -> 1.,
  "SystErrScale"       -> 1.,
  "ExpErrScale"        -> 1.,
  "ThErrScale"         -> 1.,
  "AsimovCentrals"     -> False,
  "EWPOSMSet"          -> "PDG2025",
  "ParametricSM"       -> False,     (* False | True | "Linear" |
                                        "Quadratic" | "Exact"
                                        (True = "Linear"); see
                                        $ParametricSM. *)
  "SMInputPriors"      -> None,      (* None | priors on the SM-input shifts:
                                        the inputs are then integrated out
                                        (the block "THE SM INPUTS INTEGRATED
                                        OUT") *)
  "Parallel"           -> False,
  "ParallelInit"       :> Hold[Null],
  "Verbose"            -> True,
  "BuildPullTable"     -> True,
  "Pulls"              -> "blocks",  (* pull-table granularity: "blocks"
                                        (per-observable, full covariance) or
                                        "bins" (per-bin, correlations dropped). *)
  "SymbolicChi2"       -> Automatic  (* write lik["Chi2"] and the symbolic
                                        pull table: True, False, or
                                        Automatic (when the chi^2 has at
                                        most $SymbolicChi2MaxTerms terms). *)
};

(* The shifts of a build (buildShiftInputs, below): the raw shift of each
   observable, with batched rgeFunc calls when (rgeFunc, hiScale) are given.

   Cache key: {wc, lowScale}. Each unique (wc, lowScale) pair triggers
   exactly one rgeFunc call. Same low scale shared across observables
   (e.g. all Z-pole at 91.1876 GeV) collapses to a single set of calls.
   Per-bin substitution rule is built ONCE per low scale and applied to
   every bin at that scale.

   `Monitor` shows a progress bar in notebook front-ends; in
   wolframscript it's a silent no-op. *)

(* Predicate for "looks like a Warsaw-basis SMEFT Wilson coefficient":
   either a bare Symbol (CG, CHB, CW, ...) or a Symbol indexed by
   integers (CHl3[1,1], Cqq1[1,3,3,1], CuG[3,3]). Anything else is
   not passed to rgeFunc. *)
isWCQ[_Symbol] := True;
isWCQ[(_Symbol)[args__]] := AllTrue[{args}, IntegerQ];
isWCQ[_] := False;

(* flavorInvariantQ[x] -- x is the name of a flavor-symmetric parameter: one of the 44 fermionic
   operator heads, by NAME, with ONE string that is a well-formed index pattern for it, written as
   the generator writes it: as many positions as
   the operator has flavor indices, each a generation 1-3 or a letter (i j k l for a pair of
   generations, p r s t for a triplet); a letter that appears twice is a Kronecker delta, between
   a barred index (odd position) and an unbarred one (even position); a letter that appears once
   must be in a bracketed pair after a bar ("i3j1|[ij]"), two indices of the same kind of a pair of
   generations; the letters of each set come in order (the first pair letter is i, the next j);
   at least one letter (a name without letters has integer indices). So CHq1["ii"] and CHq1["pp"]
   are names, CHq1["jj"], CHq1["ij|[ij]"] and CHq1["pr|[pr]"] are not. These names are RESERVED: an
   expression of this form anywhere in an override or a remainder is a coordinate, in any context.
   Such a parameter is a coordinate of a likelihood, can carry a prior and has the units of a Wilson
   coefficient; it is never passed to the running function (isWCQ does not take it). The test is
   deliberately this narrow: a general "head with a string" would turn f["text"] inside an override
   or a remainder into a coordinate. *)
$flavorOperatorIndices = Join[
  AssociationMap[2 &, {"CeH", "CuH", "CdH", "CeW", "CeB", "CuG", "CuW", "CuB", "CdG", "CdW", "CdB",
    "CHl1", "CHl3", "CHe", "CHq1", "CHq3", "CHu", "CHd", "CHud"}],
  AssociationMap[4 &, {"Cll", "Cqq1", "Cqq3", "Clq1", "Clq3", "Cee", "Cuu", "Cdd", "Ceu", "Ced", "Cud1", "Cud8",
    "Cle", "Clu", "Cld", "Cqe", "Cqu1", "Cqu8", "Cqd1", "Cqd8", "Cledq", "Cquqd1", "Cquqd8", "Clequ1", "Clequ3"}]];
flavorPatternQ[n_Integer, s_String] := Module[
  {parts = StringSplit[s, "|", All], pos, br, t, lab, cnt = <|2 -> 0, 3 -> 0|>, eps = {}, ok = True, m, o, delta,
   letters = <|2 -> {"i", "j", "k", "l"}, 3 -> {"p", "r", "s", "t"}|>, k},
  If[Length[parts] > 2, Return[False]];
  pos = Characters[parts[[1]]];
  If[Length[pos] =!= n || !AllTrue[pos, StringMatchQ[#, Characters["123ijklprst"]] &], Return[False]];
  br = If[Length[parts] === 2,
    If[!StringMatchQ[parts[[2]], ("[" ~~ Characters["ijklprst"] ~~ Characters["ijklprst"] ~~ "]") ..], Return[False]];
    Partition[Characters[StringDelete[parts[[2]], "[" | "]"]], 2], {}];
  t = Tally[Select[pos, LetterQ]];
  If[!(t =!= {} && DuplicateFreeQ[Flatten[br]] && AllTrue[t, #[[2]] === If[MemberQ[Flatten[br], #[[1]]], 1, 2] &] &&
       SubsetQ[t[[All, 1]], Flatten[br]]), Return[False]];
  (* the name as the generator writes it (flavorMakeCandidate, code/FlavorSymmetry.m): slot by slot,
     the next letter of the multiplet's set; a delta joins a barred slot (odd position) and an
     unbarred one (even position), an antisymmetric pair two slots of the same kind, of a pair of
     generations only, and takes two letters *)
  lab = ConstantArray[None, n];
  Do[If[DigitQ[pos[[k]]], lab[[k]] = pos[[k]],
    If[lab[[k]] === None,
      m = If[MemberQ[letters[2], pos[[k]]], 2, 3];
      delta = Count[pos, pos[[k]]] === 2;
      o = If[delta, Last[Flatten[Position[pos, pos[[k]]]]],
            First[Flatten[Position[pos, First[DeleteCases[SelectFirst[br, MemberQ[#, pos[[k]]] &], pos[[k]]]]]]]];
      If[o <= k || If[delta, EvenQ[o - k], OddQ[o - k] || m =!= 2] || cnt[m] + If[delta, 1, 2] > 4, ok = False; Break[]];
      cnt[m]++; lab[[k]] = letters[m][[cnt[m]]];
      If[delta, lab[[o]] = lab[[k]],
        cnt[m]++; lab[[o]] = letters[m][[cnt[m]]]; AppendTo[eps, "[" <> lab[[k]] <> lab[[o]] <> "]"]]]], {k, n}];
  ok && StringJoin[lab] <> If[eps === {}, "", "|" <> StringJoin[eps]] === s];
flavorInvariantQ[x_] := MatchQ[x, (h_Symbol)[s_String] /; With[{n = Lookup[$flavorOperatorIndices, SymbolName[h], 0]},
    n > 0 && flavorPatternQ[n, s]]];

(* flavorNameClash[coords] -- the coefficients that are named by symbols of more than one context
   in coords (a list of groups of symbols; {} when there is none). Only recognised coefficients
   count: one of the 44 fermionic heads with indices or a pattern, and the 15 coefficients without
   a flavor index as bare symbols; a user's own head or symbol (one`tag[1], two`tag[1]) is never a
   clash. Under a flavor symmetry the coordinates are matched by NAME, so two symbols of one
   name would be one coefficient twice (ImposeFlavorSymmetry, MergeLikelihoods and AddPriors on a
   stamped likelihood make it an ERROR). *)
$flavorBosonicNames = {"CG", "CW", "CH", "CHbox", "CHD", "CHG", "CHW", "CHB", "CHWB",
  "CGtilde", "CWtilde", "CHGtilde", "CHWtilde", "CHBtilde", "CHWtildeB"};
(* (only what is written as a coefficient or a flavor parameter, coordLikeQ: My`CHq1[0] next to
   CHq1[3, 3] is a user's own symbol and no clash) *)
flavorNameClash[coords_List] := Select[GatherBy[DeleteDuplicates[Join[
     Cases[coords, (w : (h_Symbol)[__]) /; coordLikeQ[w] :> h],
     Cases[coords, s_Symbol /; MemberQ[$flavorBosonicNames, SymbolName[s]]]]], SymbolName], Length[#] > 1 &];
flavorClashText[clash_List] := ToString[Map[Context[#] <> SymbolName[#] &, clash, {2}]];

(* likelihoodVariables[expr] -- robust variable extraction for chi^2
   expressions. Variables[] is polynomial-oriented: on the
   transcendental structures introduced by the ParametricSM delta
   layer (Log / Sqrt / rational functions of the input offsets) it
   returns composite subexpressions like Log[...] as "variables",
   which would poison Thread[vars -> 0] idioms. This extractor
   returns exactly the atomic symbols (excluding numeric constants
   like Pi) plus integer-indexed WC heads, and coincides with
   Variables[] on the polynomial chi^2 of ParametricSM -> False
   builds. *)
likelihoodVariables[expr_] := Union[
  (* (no symbol of System` other than a formal one: True in a Which, Indeterminate, Null are not
     variables and must not be passed to the running) *)
  Select[Union[Cases[expr, s_Symbol /; !NumericQ[s], {-1}, Heads -> False]],
    Function[s, Context[s] =!= "System`" || formalSymbolQ[s], HoldFirst]],
  (* (not #1, ##2 or an infinity: Slot[1] in a pure function that an
     override passes on would otherwise become a coordinate) *)
  Cases[expr, w : (h_Symbol)[__Integer] /; !NumericQ[w] && !MatchQ[h, Slot | SlotSequence | DirectedInfinity],
    {0, Infinity}, Heads -> False],
  (* parametric-SM input shifts are wrapped in the SMP["..."] head
     (collision-safe; see code/SMPredictions/). *)
  Cases[expr, SMP[_String], {0, Infinity}, Heads -> False],
  (* flavor-symmetric parameters, CHq1["ii"] (only the forms of flavorInvariantQ) *)
  Cases[expr, w : (_Symbol)[_String] /; flavorInvariantQ[w], {0, Infinity}, Heads -> False]];

(* ============================================================
   NATIVE RUNNING.

   With "HiScale" and no "RGEFunc", BuildLikelihood runs the coefficients
   itself with the evolution matrix of evolution/MaeliEvolve.wl (context
   MaeliEvolve`, loaded by Maeli.m when present; always called by its full
   name here). The coefficients at the high scale are C = M . x, with x
   the coordinates of the likelihood and M a real matrix over the 2499
   real variables of the data (the source map):
     general set          x = the 1356 real parts, M = their unit columns;
     "Coefficients"       a selection of those columns;
     "FlavorSymmetry"     the general set, and the map of FlavorRules is
                          applied to the ARRAYS (flavorProjectArrays, the
                          code of ImposeFlavorSymmetry), then a selection of
                          its parameters: see nativeSourceMap.
   Imaginary parts are zero at the high scale (the coordinates of a
   likelihood are real). ONE call of MaeliEvolveMatrix gives the rows
   U(lo, hi) . M of all (coefficient, low scale) pairs; they enter the
   arrays where the rows of a running function do (runRow of
   buildArrays). This is the only place that calls the package for a
   build (nativeRows): a cache of the low-scale factors would go behind it.
   ============================================================ *)
nativeLoadedQ[] := MemberQ[$Packages, "MaeliEvolve`"];
$nativeVerbose = True;   (* the two progress lines of the running; False under "Verbose" -> False *)
nativeNeed[fn_String] := If[!nativeLoadedQ[],
  Print["ERROR: ", fn, " -- running with \"HiScale\" and no \"RGEFunc\" is Maeli's own running, which needs ",
        "evolution/MaeliEvolve.wl and its data files; they are not loaded in this copy of Maeli. ",
        "Give a running function (\"RGEFunc\"), or build without \"HiScale\"."];
  Abort[]];
(* the identifier of the evolution data of a loop order, or an ERROR *)
nativeDataID[fn_String, loop_] := With[{ids = MaeliEvolve`MaeliEvolveInfo[]["DataIDs"]},
  If[AssociationQ[ids] && KeyExistsQ[ids, loop], ids[loop],
    Print["ERROR: ", fn, " -- no evolution data for \"RGLoopOrder\" -> ", loop,
          " (MaeliEvolve`MaeliEvolveInfo[] shows the files found)."];
    Abort[]]];
(* the key of a coordinate, whatever the context of its symbols: {name, indices} *)
coordKey[c_] := {SymbolName[If[AtomQ[c], c, Head[c]]], If[AtomQ[c], {}, List @@ c]};
(* coefficientNameQ[c] -- c is written like a dimension-six coefficient, by
   NAME (any context): one of the 15 coefficients without a flavor index
   as a bare symbol, or one of the 44 fermionic heads with as many integer
   indices, 1 to 3, as the operator has flavor indices. coordLikeQ: such
   a coefficient or a flavor parameter (CHq1["ii"]). Anything else (a
   user's own symbol in an override, an SM input shift) is neither: the
   selection of "Coefficients" leaves it alone, and it can carry a prior
   (isWCQ, the test of what is passed to a running function, takes every
   bare symbol: with it a user's symbol would be set to zero). *)
coefficientNameQ[c_Symbol] := MemberQ[$flavorBosonicNames, SymbolName[c]];
coefficientNameQ[(h_Symbol)[idx__Integer]] := With[{n = Lookup[$flavorOperatorIndices, SymbolName[h], 0]},
  n > 0 && Length[{idx}] === n && AllTrue[{idx}, 1 <= # <= 3 &]];
coefficientNameQ[_] := False;
(* absentHint[v, known] -- the hint after a name that is not a variable of a likelihood: a valid Wilson
   coefficient is named as one that the likelihood does not depend on (a "did you mean" would point to
   another coefficient: for CuG[3, 3] on LEP data to CuB[3, 3]), a component that is not
   independent gets its independent form, anything else the nearest variable *)
absentHint[v_, known_List] := Module[{cat = coefficientCatalogue[],
    same = If[coordLikeQ[v], Select[known, # =!= v && coordLikeQ[#] && coordKey[#] === coordKey[v] &], {}]},
  Which[
    same =!= {},
      " (this likelihood has it as " <> ToString[FullForm[First[same]]] <> ", a symbol of another context: write the " <>
        "name as the likelihood's variables are written; load DsixTools before Maeli in every session, or not at all)",
    coefficientNameQ[v] && (!AssociationQ[cat] || KeyExistsQ[cat, coordKey[v]]),
      " (a Wilson coefficient that this likelihood does not depend on)",
    coefficientNameQ[v] && AssociationQ[cat],
      With[{h = indepHint[cat, v]}, If[h === "", " (not an independent component)", h]],
    known === {}, "",
    True, " (did you mean " <> ToString[First[Nearest[(ToString[#, InputForm] & /@ known) -> known,
      ToString[v, InputForm], DistanceFunction -> (EditDistance[ToLowerCase[#1], ToLowerCase[#2]] &)]],
      InputForm] <> "?)"]];
coordLikeQ[c_] := coefficientNameQ[c] || flavorInvariantQ[c];
(* the keys of the 1356 independent components (DsixTools' symmetric
   basis), from the evolution data, else from the flavor module; None in
   a copy of Maeli with neither (coefficientCheck is then an ERROR: a
   dependent component, CHq1[2, 1], would pass unseen) *)
coefficientCatalogue[] := Which[
  nativeLoadedQ[],
    coefficientCatalogue[] = With[{v = MaeliEvolve`MaeliEvolveInfo[]["Variables"]},
      Association[Map[Function[nm, With[{pos = StringPosition[nm, "[", 1]},
          If[pos === {}, {nm, {}},
            {StringTake[nm, pos[[1, 1]] - 1],
             ToExpression /@ StringCases[StringDrop[nm, pos[[1, 1]]], DigitCharacter ..]}]] -> True],
        Pick[v[[All, 1]], v[[All, 2]], "re"]]]],
  DownValues[flavorProjectArrays] =!= {},
    coefficientCatalogue[] = Association[Map[coordKey[#] -> True &,
      Join[FlavorInvariants["None"]["Parameters"], $FlavorBosonicEven, $FlavorBosonicOdd]]],
  True, None];
(* coefficientCheck[fn, list, fac] -- every entry of "Coefficients" is a
   coordinate that exists at the high scale, whether or not the data reach
   it and whether or not the build runs: without a symmetry an independent
   component, with one a parameter of the symmetry (or a CP-even
   coefficient without a flavor index). ERROR otherwise, before the build
   (checked against the rows of a running only, an invalid entry would pass
   when no row is needed). *)
coefficientCheck[fn_String, list_List, fac_, what_String : "\"Coefficients\""] := Module[{cat, bad},
  If[fac === None,
    cat = coefficientCatalogue[];
    If[cat === None,
      Print["ERROR: ", fn, " -- ", what, " cannot be validated in this copy of Maeli: the list of the ",
            "independent components comes from evolution/ or from code/FlavorSymmetry.m, and neither is loaded."];
      Abort[]];
    bad = Select[list, flavorInvariantQ[#] || !coefficientNameQ[#] ||
             !KeyExistsQ[cat, coordKey[#]] &];
    If[bad =!= {},
      Print["ERROR: ", fn, " -- ", what, ": ", ToString[bad, InputForm],
            If[Length[bad] === 1, " is not an independent component", " are not independent components"],
            " of the dimension-six coefficients (DsixTools' symmetric basis: CHq1[1, 2] is one, CHq1[2, 1] is ",
            "not; MaeliEvolve`MaeliEvolveInfo[][\"Variables\"]). The name of a flavor parameter ",
            "(CHq1[\"ii\"]) needs \"FlavorSymmetry\"."];
      Abort[]],
    cat = Association[Map[coordKey[#] -> True &, FlavorInvariants[fac]["Parameters"]]];
    bad = Select[list, !(KeyExistsQ[cat, coordKey[#]] ||
             (AtomQ[#] && MemberQ[Take[$flavorBosonicNames, 9], SymbolName[#]])) &];
    If[bad =!= {},
      Print["ERROR: ", fn, " -- ", what, ": ", ToString[bad, InputForm],
            If[Length[bad] === 1, " is not a coordinate", " are not coordinates"],
            " under this flavor symmetry: its parameters (FlavorInvariants[sym][\"Parameters\"]) and the ",
            "CP-even coefficients without a flavor index."];
      Abort[]]]];
(* a variable name of the data, "CuW[3, 3]", as a symbol of the context ctx *)
nativeComponent[ctx_String, name_String] := With[{pos = StringPosition[name, "[", 1]},
  If[pos === {}, Symbol[ctx <> name],
    Symbol[ctx <> StringTake[name, pos[[1, 1]] - 1]] @@
      (ToExpression /@ StringCases[StringDrop[name, pos[[1, 1]]], DigitCharacter ..])]];
(* the one context of the symbols of a list of coefficients, or an ERROR *)
nativeContext[fn_String, atoms_List] := Module[
  {ctx = DeleteDuplicates[Function[s, Context[s]] /@ (If[AtomQ[#], #, Head[#]] & /@ atoms)]},
  If[Length[ctx] =!= 1,
    Print["ERROR: ", fn, " -- the coefficients of this likelihood are symbols of ", Length[ctx],
          " contexts (", ctx, "); the coordinates at the high scale are named in the context of ",
          "the coefficients, which must be one. Load DsixTools before Maeli, or not at all."];
    Abort[]];
  First[ctx]];
(* nativeSourceMap[fn, ctx, coeffs] -> <|"Coordinates", "Map"|>: the
   coordinates x at the high scale (symbols of the context ctx) and the
   real matrix M, {2499, n}, in the order of the variables of the data:
   the unit columns of the 1356 real parts, or of those in coeffs (All,
   or a list matched by name; the likelihood's own symbols are used).
   A flavor symmetry is NOT part of the map: the likelihood is built in
   the general coefficients and the symmetry is imposed on its arrays by
   the code of ImposeFlavorSymmetry (BuildLikelihood, replayPulls). With
   the rows contracted with the map of the symmetry inside the package,
   sums that cancel would be decided on other terms than
   ImposeFlavorSymmetry decides them on: the two routes could keep
   different parameters. *)
nativeSourceMap[fn_String, ctx_String, coeffs_] := Module[
  {vars = MaeliEvolve`MaeliEvolveInfo[]["Variables"], reIdx, coords, mat, keys, want, bad, pos},
  reIdx = Flatten[Position[vars[[All, 2]], "re"]];
  coords = nativeComponent[ctx, #] & /@ vars[[reIdx, 1]];
  mat = SparseArray[Thread[Transpose[{reIdx, Range[Length[reIdx]]}] -> 1.], {Length[vars], Length[reIdx]}, 0.];
  If[coeffs =!= All,
    keys = coordKey /@ coords; want = coordKey /@ coeffs;
    bad = Pick[coeffs, MemberQ[keys, #] & /@ want, False];
    If[bad =!= {},
      Print["ERROR: ", fn, " -- \"Coefficients\": ", ToString[bad, InputForm],
            " are not independent components of the dimension-six coefficients (DsixTools' symmetric basis; MaeliEvolve`MaeliEvolveInfo[][\"Variables\"])."];
      Abort[]];
    pos = Flatten[FirstPosition[keys, #] & /@ want];
    coords = coords[[pos]]; mat = mat[[All, pos]]];
  <|"Coordinates" -> coords, "Map" -> SparseArray[mat]|>];
(* nativeRows[fn, pairs, hiScale, loop, map] -- the real matrix
   U(lo, hi) . M, one row per (coefficient, low scale) pair, one column
   per coordinate. The ONE call of the package in a build. *)
nativeRows[fn_String, pairs_List, hiScale_, loop_, map_] := Module[{r},
  r = MaeliEvolve`MaeliEvolveMatrix[{#[[1]], N[#[[2]]]} & /@ pairs, N[hiScale],
        "SourceMap" -> map, "RGLoopOrder" -> loop];
  If[!MatrixQ[r, NumberQ] || Dimensions[r] =!= {Length[pairs], Last[Dimensions[map]]},
    Print["ERROR: ", fn, " -- the running failed (see the message of MaeliEvolve above): a coefficient ",
          "of a prediction that is not a dimension-six coefficient of the Warsaw basis in DsixTools' names, ",
          "or a scale outside the range of the evolution data (an observable's \"Scale\", or \"HiScale\")."];
    Abort[]];
  r];
(* the part of buildShiftInputs that runs natively: the rows as
   Associations coordinate -> number (exact zeros left out) *)
nativeShiftRows[fn_String, uniquePairs_List, hiScale_, native_Association] := Module[
  {sm, r, t0 = AbsoluteTime[], coords},
  If[uniquePairs === {}, Return[<|"RGECache" -> <||>, "PairsByScale" -> <||>|>]];
  (* a symbolic high scale: nothing is run here. Each pair is a slot (a
     coordinate of the slot arrays, unit row); the scale function is made
     by scaleAssemble *)
  If[scaleSymbolQ[hiScale],
    With[{sl = scaleSlot /@ uniquePairs},
      Return[<|"RGECache" -> AssociationThread[uniquePairs -> Map[<|# -> 1.|> &, sl]],
               "PairsByScale" -> GroupBy[uniquePairs, Last -> First],
               "SlotPairs" -> AssociationThread[sl -> uniquePairs]|>]]];
  sm = nativeSourceMap[fn, nativeContext[fn, DeleteDuplicates[uniquePairs[[All, 1]]]],
         native["Coefficients"]];
  coords = sm["Coordinates"];
  maeliStep["running the coefficients (" <> If[native["RGLoopOrder"] === 1, "one loop", "two loops"] <> ") \[Ellipsis]"];
  r = nativeRows[fn, uniquePairs, hiScale, native["RGLoopOrder"], sm["Map"]];
  (* (the value of coords put into the function: a Map over the rows kept the local symbol itself) *)
  <|"RGECache" -> AssociationThread[uniquePairs -> With[{cs = coords},
      Map[Function[row, With[{nz = Flatten[Position[Unitize[row], 1]]},
        AssociationThread[cs[[nz]] -> row[[nz]]]]], r]]],
    "PairsByScale" -> GroupBy[uniquePairs, Last -> First]|>];
(* shiftRules[inputs, lo] -- the substitution of the running at the low
   scale lo, as rules coefficient -> expression in the coordinates. With a
   running function they are stored; natively they are written from the
   rows only where asked for (a remainder, the reference method). *)
shiftRules[inputs_Association, lo_] := If[TrueQ[inputs["Native"]],
  Map[# -> With[{row = inputs["RGECache"][{#, lo}]}, Values[row] . Keys[row]] &,
    Lookup[inputs["PairsByScale"], lo, {}]],
  Lookup[inputs["RuleByScale"], lo, {}]];
(* is a set of stamped options one of native running? *)
nativeStampQ[o_] := Lookup[o, "Running", None] === "MaeliEvolve" &&
  Lookup[o, "HiScale", None] =!= None && !TrueQ[Lookup[o, "BypassRGE", False]];
(* the native specification of a replay, from the stamps (None when the
   likelihood was not run natively); the evolution data must be those of
   the build *)
replayNative[getOpt_] := If[
  getOpt["Running", None] =!= "MaeliEvolve" || getOpt["HiScale", None] === None || TrueQ[getOpt["BypassRGE", False]], None,
  nativeNeed["BuildPullTable"];
  With[{loop = getOpt["RGLoopOrder", 2], id = getOpt["EvolutionData", None]},
    If[nativeDataID["BuildPullTable", loop] =!= id,
      Print["ERROR: BuildPullTable -- this likelihood was run with other evolution data (identifier ",
            If[StringQ[id], StringTake[id, UpTo[12]] <> "...", id], ") than the data loaded now (",
            StringTake[nativeDataID["BuildPullTable", loop], 12], "...). Build it again."];
      Abort[]];
    (* with a stamped symmetry the rows are those of all coefficients: the
       symmetry and the selection of its parameters act on the arrays *)
    <|"RGLoopOrder" -> loop,
      "Coefficients" -> If[Replace[getOpt["FlavorSymmetry", None], _Missing -> None] =!= None, All,
                           getOpt["Coefficients", All]]|>]];
(* the ERROR when a flavor symmetry is asked for without code/FlavorSymmetry.m *)
flavorNeedOption[fn_String] := If[DownValues[flavorProjectArrays] === {},
  Print["ERROR: ", fn, " -- \"FlavorSymmetry\" needs code/FlavorSymmetry.m, which is not loaded in this copy of Maeli."];
  Abort[]];
(* restrictRules[vars, list] -- the coordinates of vars that are
   coefficients or flavor parameters and are not in list (by name), sent
   to zero; SM input shifts and other symbols stay *)
restrictRules[vars_List, list_List] := With[{keys = coordKey /@ list},
  Cases[vars, v_ /; coordLikeQ[v] && !MemberQ[keys, coordKey[v]] :> (v -> 0)]];
coefficientStamp[o_] := Replace[Lookup[o, "Coefficients", All], _Missing -> All];
(* runningKey[o] -- what two likelihoods must share to have the same
   coefficients at the high scale: {Maeli's own running, loop order,
   evolution data, high scale, "Coefficients"}. The scale as the number
   the evolution gets (3000 and 3000. are one scale). *)
runningKey[o_] := With[{nat = nativeStampQ[o]},
  {If[nat, "MaeliEvolve", None], If[nat, Lookup[o, "RGLoopOrder", 2], None],
   If[nat, Lookup[o, "EvolutionData", None], None],
   If[nat, With[{h = Lookup[o, "HiScale", None]}, If[NumericQ[h], N[h], h]], None],
   Replace[coefficientStamp[o], cl_List :> Sort[coordKey /@ cl]]}];
runningKeyText[k_List] := ToString[{k[[1]], k[[2]],
    Replace[k[[3]], id_String /; StringLength[id] > 20 :> StringTake[id, 12] <> "..."], k[[4]],
    Replace[k[[5]], cl_List /; Length[cl] > 4 :> ToString[Length[cl]] <> " coefficients"]}, InputForm];
(* a merged likelihood is replayed input by input; its own stamps of the
   running must be those of its inputs (MergeLikelihoods writes them so:
   an object whose outer stamp was changed is inconsistent) *)
mergeStampCheck[fn_String, o_, mi_List] := With[{k = runningKey[o]},
  If[AnyTrue[mi, modelKey[#["Options"]] =!= modelKey[o] &],
    Print["ERROR: ", fn, " -- the model (\"Model\") stamped on this merged likelihood is not that of its inputs. ",
          "Merge the inputs again."];
    Abort[]];
  If[AnyTrue[mi, flavorStamp[#["Options"]] =!= flavorStamp[o] &],
    Print["ERROR: ", fn, " -- the flavor symmetry stamped on this merged likelihood is not that of its inputs. ",
          "Merge the inputs again (and impose the symmetry with ImposeFlavorSymmetry)."];
    Abort[]];
  If[AnyTrue[mi, runningKey[#["Options"]] =!= k &],
    Print["ERROR: ", fn, " -- the stamps of this merged likelihood ({Maeli's own running, \"RGLoopOrder\", ",
          "evolution data, \"HiScale\", \"Coefficients\"} = ", runningKeyText[k],
          ") are not those of its inputs (", StringRiffle[DeleteDuplicates[runningKeyText[runningKey[#["Options"]]] & /@ mi], ", "],
          "). Merge the inputs again."];
    Abort[]]];

(* $runningRules -- the number of the rules by which a likelihood with
   Maeli's own running or "Coefficients" is built, stamped as
   "RunningRules". 2: the symmetry and the selection act on every
   coordinate, an override's included; only recognized coefficient names
   are selected; a symmetry is imposed on the general arrays. A replay
   gives the stored chi2 only when both follow the same rules, so
   runningRulesCheck makes the replay and the merge of a likelihood whose
   stamps name Maeli's own running or "Coefficients" without this number an
   ERROR. Stamps without the key "Running" are replayed without Maeli's
   own running (a stamped "RGEFunc" is used). *)
$runningRules = 2;
runningRulesCheck[fn_String, o_] := (
  If[KeyExistsQ[o, "Running"] && Replace[Lookup[o, "RunningRules", 1], Except[_Integer] -> 1] < $runningRules &&
     (nativeStampQ[o] || coefficientStamp[o] =!= All),
    Print["ERROR: ", fn, " -- the stamps of this likelihood are incomplete (\"RunningRules\", which goes with Maeli's own ",
          "running and \"Coefficients\", is missing or not valid): a replay need not give its chi2. Build it again."];
    Abort[]];
  Scan[runningRulesCheck[fn, #["Options"]] &, Replace[Lookup[o, "MergeInputs", {}], Except[_List] -> {}]]);
(* hiddenCoefficients[expr] -- the coefficients and flavor parameters that
   occur only inside the HEAD of a subexpression (the data of an
   interpolating function, f[CHD][x]): no collector of variables looks
   there, so such a coefficient would be neither run nor a coordinate.
   The first test is structural and fast. *)
hiddenCoefficients[expr_] := If[FreeQ[expr, (_[___])[___]], {},
  Complement[
    Union[Cases[Cases[expr, (h : _[___])[___] :> h, {0, Infinity}], c_ /; coordLikeQ[c], {0, Infinity}, Heads -> True]],
    likelihoodVariables[expr]]];
(* the leaves of a likelihood for the comparison of running functions:
   {depends on a coefficient, options} for the likelihood itself, or for
   each input of a merge (recursively; an input without the key
   "CoefficientsQ" counts as depending on one) *)
runningLeaves[dep_, o_] := With[{mi = Replace[Lookup[o, "MergeInputs", {}], Except[_List] -> {}]},
  If[mi === {}, {{dep, o}},
    Join @@ (runningLeaves[Lookup[#, "CoefficientsQ", True], #["Options"]] & /@ mi)]];

(* ============================================================
   A SYMBOLIC HIGH SCALE.

   "HiScale" -> symbol with Maeli's own running. The evolution from a low
   scale mu_b to the high scale L factorizes at M_Z,
       C(mu_b) = W(mu_b)^-1 . W(L) . M . x ,
   and the package returns the product, per pair (coefficient, mu_b), as
   piecewise Chebyshev series in ln L (MaeliEvolveScaleFunction). The
   likelihood then holds two things apart:

     the SLOT ARRAYS  ordinary arrays (as buildArrays makes them) whose
                      coordinates y are the low-scale coefficients, one
                      "slot" per pair, and the symbols that are not run
                      (an override's, SM input shifts); they do not depend
                      on L;
     the RECIPE       the pairs, the source map M and the identifiers of
                      the data, from which the scale function R(L), slots x
                      columns, is made by one call of the package. It is
                      kept in a cache of the session ($scaleCache, up to
                      $ScaleArrayMaxBytes), never in the likelihood or in
                      a file; above the limit the rows are computed by the
                      package at each new scale.

   y = T(L) . x, with T = R(L) on the slots and the identity on the other
   symbols. Two routes on the same numbers:
     at a fixed scale   A_x = A_y . T, U_x = U_y . T: ordinary arrays in x
                        (scaleArraysAt; the last four scales are kept), on
                        which every accessor works unchanged;
     at one point       y = T(L) . x, and the slot arrays are evaluated at
                        y (scaleFunction: Chi2Function with the scale among
                        its variables).

   The coordinates x are decided once, at the build: the columns of R(L)
   that are not identically zero, and the symbols that are not run. The
   list does not depend on the value of the scale (at a given scale a
   coordinate may have no effect), and the cancellation rule of
   arraysProject plays no part. A flavor symmetry is contracted into M
   (scaleSourceMap); the symbols that are not run get its map, and the
   selection of "Coefficients", by arraysProject on the slot arrays.

   lik["Arrays"] of such a likelihood is
     <|"Variables" (x, prior symbols, the scale symbol), "XVars",
       "ScaleSymbol", "Slots" (the slot arrays), "SlotIdx" / "FinalIdx"
       (positions in the y coordinates), "ColIdx" / "FinalX" (positions in
       XVars), "Recipe", "Blocks", "Priors", "ID", "Version"|>,
   and accessorArrays refuses it: every function that takes a likelihood
   first fixes the scale (scalePrep) or takes the direct route.
   ============================================================ *)
$ScaleArrayMaxBytes = 1.*^9;
$scaleCache = <||>;      (* recipe key -> <|"F" -> MaeliEvolveScaleFunction[...] or None, "Bytes"|> *)
$scaleAtCache = {};      (* {arrays "ID", scale, ordinary arrays}: the last four *)

scaleSymbolQ[h_] := MatchQ[h, _Symbol] && !NumericQ[h] && (Context[h] =!= "System`" || formalSymbolQ[h]);
scaleArraysQ[a_] := AssociationQ[a] && KeyExistsQ[a, "ScaleSymbol"];
scaleLikQ[lik_] := AssociationQ[lik] && scaleArraysQ[Lookup[lik, "Arrays", None]];

(* the slot of a pair: a symbol whose name is made of the coefficient and
   the low scale, so that the same pair is the same slot in every
   likelihood (merges) *)
scaleSlot[{c_, lo_}] := With[{k = coordKey[c], j = Round[10^10 Log[N[lo]]]},
  Symbol["MaeliSlot`" <> k[[1]] <> StringJoin[("i" <> ToString[#]) & /@ k[[2]]] <> "s" <>
         If[j < 0, "m", ""] <> ToString[Abs[j]]]];

(* the source map of a symbolic-scale build: unit columns (nativeSourceMap),
   or with a symmetry its map contracted in, one column per parameter *)
scaleSourceMap[fn_String, ctx_String, fac_, coeffs_] := Module[
  {sm, comps, img, th, ca, mat, keys, pos},
  If[fac === None, Return[nativeSourceMap[fn, ctx, coeffs]]];
  flavorNeedOption[fn];
  sm = nativeSourceMap[fn, ctx, All]; comps = sm["Coordinates"];
  img = comps /. Dispatch[FlavorRules[fac, comps]];
  th = Union[Flatten[Variables /@ img]];
  ca = CoefficientArrays[img, th];
  If[Length[ca] =!= 2 || Max[Abs[Normal[ca[[1]]]]] != 0,
    Print["ERROR: ", fn, " -- the map of the flavor symmetry is not linear and homogeneous in its parameters."];
    Abort[]];
  mat = sm["Map"] . SparseArray[N[ca[[2]]]];
  If[coeffs =!= All,
    keys = coordKey /@ th;
    pos = Flatten[Map[FirstPosition[keys, coordKey[#], {}] &, coeffs]];
    th = th[[pos]]; mat = mat[[All, pos]]];
  <|"Coordinates" -> th, "Map" -> SparseArray[mat]|>];

scaleKey[pairs_, map_, loop_, id_] := Hash[{pairs, map, loop, id}, "SHA256", "HexString"];
(* the evolution data must be those of the build *)
(* (once per recipe and session: MaeliEvolveInfo[] takes 18 ms, more than
   everything else at a new scale) *)
$scaleChecked = <||>;
scaleRange[] := scaleRange[] = MaeliEvolve`MaeliEvolveInfo[]["Range"];
scaleDataCheck[fn_String, rec_Association] := If[!TrueQ[Lookup[$scaleChecked, rec["Key"], False]],
  nativeNeed[fn];
  If[nativeDataID[fn, rec["RGLoopOrder"]] =!= rec["DataID"],
    Print["ERROR: ", fn, " -- this likelihood was built with other evolution data (identifier ",
          If[StringQ[rec["DataID"]], StringTake[rec["DataID"], UpTo[12]] <> "...", rec["DataID"]],
          ") than the data loaded now. Build it again."];
    Abort[]];
  $scaleChecked[rec["Key"]] = True];
(* a value of the scale: a real number in the range of the data *)
scaleValue[fn_String, sym_, v_] := With[{range = (nativeNeed[fn]; scaleRange[])},
  If[!(accessorRealQ[v] && range[[1]] <= N[v] <= range[[2]]),
    Print["ERROR: ", fn, " -- the high scale ", sym, " must be a number of GeV between ", range[[1]], " and ",
          range[[2]], " (the range of the evolution data); got ", ToString[v, InputForm], "."];
    Abort[]];
  Re[N[v]]];
(* the scale function with only some columns (its data are
   {pieces + 1, orders, rows, columns}: the package's documented layout) *)
scaleSliced[f_, cols_List] := With[{d = First[f]},
  MaeliEvolve`MaeliEvolveScaleFunction[<|d, "Coefficients" -> Map[#[[All, All, cols]] &, d["Coefficients"]]|>]];
(* the columns of a scale function that are not identically zero *)
scaleSupport[f_] := With[{c = First[f]["Coefficients"]},
  Flatten[Position[Unitize[Total[Map[Total[Abs[#], 2] &, c]]], 1]]];
(* scaleFn[fn, rec] -- the scale function of a recipe, from the cache or
   from one call of the package; None when its array would be larger than
   $ScaleArrayMaxBytes (the rows are then computed at each scale) *)
scaleCall[fn_String, pairs_List, map_, loop_] := With[
  {res = MaeliEvolve`MaeliEvolveMatrix[{#[[1]], N[#[[2]]]} & /@ pairs, scaleProbe, "SourceMap" -> map, "RGLoopOrder" -> loop]},
  If[!MatchQ[res, MaeliEvolve`MaeliEvolveScaleFunction[_Association][scaleProbe]],
    Print["ERROR: ", fn, " -- the running failed (see the message of MaeliEvolve above): a coefficient of a ",
          "prediction that is not a dimension-six coefficient of the Warsaw basis in DsixTools' names, or a ",
          "low scale (an observable's \"Scale\") outside the range of the evolution data."];
    Abort[]];
  Head[res]];
scaleFn[fn_String, rec_Association] := Module[
  {key = rec["Key"], pairs = rec["Pairs"], nc = Last[Dimensions[rec["Map"]]], est, f, bytes, hit},
  If[pairs === {} || nc === 0, Return[None]];
  est = 1144. Length[pairs] nc;      (* 11 pieces of 13 orders, 8 bytes each *)
  (* a cache entry is used only if it fits the limit in force: a function
     kept under a larger limit is not used under a smaller one, and "too
     large" is tried again when the limit allows it *)
  hit = Lookup[$scaleCache, key, None];
  If[hit =!= None && hit["F"] =!= None && hit["Bytes"] <= $ScaleArrayMaxBytes, Return[hit["F"]]];
  If[est > $ScaleArrayMaxBytes,
    If[hit === None,
      Print["NOTE: ", fn, " -- the scale function of this likelihood (", Length[pairs], " pairs of a coefficient ",
            "and a low scale, ", nc, " columns) would take ", Round[est/1.*^6], " MB, more than ",
            "$ScaleArrayMaxBytes = ", Round[$ScaleArrayMaxBytes/1.*^6], " MB: it is not kept, and the running is ",
            "computed again at each new scale (seconds). \"Coefficients\" or \"FlavorSymmetry\" make it smaller."];
      $scaleCache[key] = <|"F" -> None, "Bytes" -> 0.|>];
    Return[None]];
  f = scaleCall[fn, pairs, rec["Map"], rec["RGLoopOrder"]]; bytes = N[ByteCount[f]];
  (* the oldest entries go when the total would pass the limit *)
  $scaleCache = KeyDrop[$scaleCache, key];
  While[Length[$scaleCache] > 0 && Total[#["Bytes"] & /@ Values[$scaleCache]] + bytes > $ScaleArrayMaxBytes,
    $scaleCache = Rest[$scaleCache]];
  $scaleCache[key] = <|"F" -> f, "Bytes" -> bytes|>;
  f];
(* the rows of the package at a number, for some pairs: exact at a scale
   equal to the low scale of a pair (the identity there) *)
scaleExactRows[fn_String, pairs_List, map_, loop_, value_] := With[
  {r = MaeliEvolve`MaeliEvolveMatrix[{#[[1]], N[#[[2]]]} & /@ pairs, value, "SourceMap" -> map, "RGLoopOrder" -> loop]},
  If[!MatrixQ[r, NumberQ],
    Print["ERROR: ", fn, " -- the running to the scale ", value, " GeV failed (see the message of MaeliEvolve above)."];
    Abort[]];
  r];
(* the pairs whose low scale IS the scale asked for. There the evolution
   is the identity, and a build at that number has exact zeros where the
   Chebyshev series leaves residues of rounding size: with them
   SingleOperatorBounds would give a "bound" of 1e-8 TeV instead of "no
   dependence". Their rows are taken from the package at that number. *)
$scaleEqualTol = 4.*^-15;     (* in ln(scale), the tolerance of the package *)
scaleEqualPairs[lo_List, value_] := Flatten[Position[UnitStep[$scaleEqualTol - Abs[Log[lo] - Log[value]]], 1]];
(* the rows R(L) at a number, all columns or some: slots x columns *)
scaleRows[fn_String, rec_Association, cols_, value_] := Module[{f, r, map, eq},
  If[rec["Pairs"] === {} || Last[Dimensions[rec["Map"]]] === 0 || cols === {},
    Return[ConstantArray[0., {Length[rec["Pairs"]], If[cols === All, Last[Dimensions[rec["Map"]]], Length[cols]]}]]];
  map = If[cols === All, rec["Map"], rec["Map"][[All, cols]]];
  f = scaleFn[fn, rec];
  If[f === None, Return[scaleExactRows[fn, rec["Pairs"], map, rec["RGLoopOrder"], value]]];
  r = With[{m = f[value]}, If[cols === All, m, m[[All, cols]]]];
  If[!MatrixQ[r, NumberQ],
    Print["ERROR: ", fn, " -- the running to the scale ", value, " GeV failed (see the message of MaeliEvolve above)."];
    Abort[]];
  eq = scaleEqualPairs[N[rec["Pairs"][[All, 2]]], value];
  If[eq =!= {}, r[[eq]] = scaleExactRows[fn, rec["Pairs"][[eq]], map, rec["RGLoopOrder"], value]];
  r];

(* scaleAssemble[fn, ya, slotPairs, spec] -- lik["Arrays"] of a build with
   a symbolic scale, from the slot arrays ya as buildArrays returns them
   (running rows = unit rows on the slots; slotPairs: slot -> pair) and
   spec = <|"Scale", "RGLoopOrder", "DataID", "FlavorSymmetry",
   "Coefficients"|>. *)
scaleAssemble[fn_String, ya_Association, slotPairs_Association, spec_Association] := Module[
  {yb = ya, fac = spec["FlavorSymmetry"], coeffs = spec["Coefficients"], sym = spec["Scale"], yv, slots,
   finals, pairs, sm, rec, f, support, cols = {}, map, xvars, xpos, ypos, key, r},
  (* the symbols that are not run (an override's): the map of the symmetry and the selection *)
  If[fac =!= None, yb = flavorProjectArrays[fn, yb, fac]];
  If[coeffs =!= All, yb = arraysProject[fn, yb, restrictRules[yb["Variables"], coeffs]]];
  yv = yb["Variables"];
  slots = Select[yv, KeyExistsQ[slotPairs, #] &]; finals = Complement[yv, slots];
  If[slots =!= {} && !FreeQ[yb["Remainder"], Alternatives @@ slots],
    With[{i = First[Flatten[Position[yb["Remainder"], _?(!FreeQ[#, Alternatives @@ slots] &), {1}, Heads -> False]]]},
      Print["ERROR: ", fn, " -- ", arraysBinName[yb["Blocks"], i], ": its prediction is not a polynomial of ",
            "degree two in a coefficient that is run. Such a bin cannot be built with a symbolic \"HiScale\" ",
            "(give a number)."];
      Abort[]]];
  pairs = Lookup[slotPairs, slots];
  map = SparseArray[{}, {Length[MaeliEvolve`MaeliEvolveInfo[]["Variables"]], 0}, 0.];
  If[pairs =!= {},
    sm = scaleSourceMap[fn, nativeContext[fn, DeleteDuplicates[pairs[[All, 1]]]], fac, coeffs];
    rec = <|"Pairs" -> pairs, "Map" -> sm["Map"], "RGLoopOrder" -> spec["RGLoopOrder"], "DataID" -> spec["DataID"]|>;
    rec["Key"] = scaleKey[pairs, sm["Map"], spec["RGLoopOrder"], spec["DataID"]];
    maeliStep["running the coefficients: the scale function (" <> If[spec["RGLoopOrder"] === 1, "one loop", "two loops"] <> ") \[Ellipsis]"];
    f = scaleFn[fn, rec];
    (* the columns that are not identically zero; without the function
       (too large), those that are not zero at three scales of the range *)
    (* (too large: the same definition, from the scale function of a few
       columns at a time; the rows at a few sample scales would miss columns
       that are not zero only near an end of the range) *)
    support = If[f =!= None, scaleSupport[f],
      With[{nc = Last[Dimensions[sm["Map"]]],
            step = Max[1, Floor[($ScaleArrayMaxBytes/4.)/(1144. Length[pairs])]]},
        Join @@ Map[Function[b, b[[scaleSupport[scaleCall[fn, pairs, sm["Map"][[All, b]], spec["RGLoopOrder"]]]]]],
          Partition[Range[nc], UpTo[step]]]]];
    cols = sm["Coordinates"][[support]]; map = sm["Map"][[All, support]];
    key = scaleKey[pairs, map, spec["RGLoopOrder"], spec["DataID"]];
    If[key =!= rec["Key"],
      If[f =!= None,
        With[{fs = scaleSliced[f, support]}, $scaleCache[key] = <|"F" -> fs, "Bytes" -> N[ByteCount[fs]]|>],
        $scaleCache[key] = <|"F" -> None, "Bytes" -> 0.|>];
      $scaleCache = KeyDrop[$scaleCache, rec["Key"]]];
    rec = <|rec, "Map" -> map, "Key" -> key|>,
    rec = <|"Pairs" -> {}, "Map" -> map, "RGLoopOrder" -> spec["RGLoopOrder"], "DataID" -> spec["DataID"],
            "Key" -> scaleKey[{}, map, spec["RGLoopOrder"], spec["DataID"]]|>];
  scaleFinish[fn, sym, yb, slotPairs, cols, rec, {}]];
(* the scale arrays from their parts (scaleAssemble, scaleMerge): cols =
   the coordinates of the columns of the recipe's map *)
scaleFinish[fn_String, sym_, yb_Association, slotPairs_Association, cols_List, rec_Association, priors_List] := Module[
  {yv = yb["Variables"], slots, finals, xvars, xpos, ypos},
  slots = Select[yv, KeyExistsQ[slotPairs, #] &]; finals = Complement[yv, slots];
  xvars = Union[cols, finals];
  If[MemberQ[xvars, sym],
    Print["ERROR: ", fn, " -- the symbol of the high scale, ", sym, ", is also a coefficient or a symbol of a ",
          "prediction. Give another symbol as \"HiScale\"."];
    Abort[]];
  xpos = AssociationThread[xvars -> Range[Length[xvars]]]; ypos = AssociationThread[yv -> Range[Length[yv]]];
  <|"Variables" -> Union[xvars, {sym}, First /@ priors], "XVars" -> xvars, "ScaleSymbol" -> sym, "Slots" -> yb,
    "SlotVars" -> slots, "Columns" -> cols,
    "SlotIdx" -> Lookup[ypos, slots], "ColIdx" -> Lookup[xpos, cols],
    "FinalIdx" -> Lookup[ypos, finals], "FinalX" -> Lookup[xpos, finals],
    "Recipe" -> rec, "Blocks" -> yb["Blocks"], "Priors" -> priors, "ID" -> CreateUUID["scale-"], "Version" -> 1|>];
(* scaleSymbolic[fn, sa, rows, opt] -- {lik["Chi2"], lik["PullTable"]} of a
   likelihood with a symbolic scale, or Missing["NotBuilt"] for both: the
   symbolic forms of the slot arrays with each slot replaced by its row
   Sum_j g_kj[L] x_j, where g_kj is the scale function of one entry (a
   MaeliEvolveScaleFunction; a number once L is one). In the part linear in
   the coefficients the functions that multiply one coefficient in one
   squared term are added up first (scaleLinearPart), so a square holds one
   function per coefficient: (r + Sum_j x_j F_j[L])^2 (with every g_kj
   written wherever it occurs, the expression for the pole data and one
   coefficient is 100 times larger). Products of two slots (quadratic
   predictions) keep the entries g_kj. A function carries 143 Chebyshev
   coefficients (6 kB), so the expression is written only when it is small: at
   most $ScaleSymbolicMaxBytes, the usual limit of terms and, checked before
   it is formed, $ScaleSymbolicMaxFunctions functions (bins x columns; with
   products of slots also slots x columns); or when opt is True and the
   scale function fits in memory ($ScaleArrayMaxBytes); never when opt is
   False. The accessors do not need it. rows: the pull rows, or None. *)
$ScaleSymbolicMaxFunctions = 1000;
$ScaleSymbolicMaxBytes = 2.*^6;
(* a function that writes the linear part of one squared term from the numbers in front of the slots and of the
   variables that are not run; d = the data of the scale function. The label of a function names its coefficient and
   counts the terms. *)
scaleLinearPart[sa_Association, d_] := Module[
  {n = 0, pieces = If[d === None, {}, Normal /@ d["Coefficients"]], cols = sa["Columns"], si = sa["SlotIdx"], fi = sa["FinalIdx"],
   fv = sa["Slots"]["Variables"], sym = sa["ScaleSymbol"]},
  Function[row, Module[{c, s = row[[si]], nz, j},
    n++;
    row[[fi]] . fv[[fi]] + If[d === None || cols === {}, 0,
      c = Map[Function[piece, (s . #) & /@ piece], pieces];      (* pieces x orders x columns *)
      nz = Unitize[Total[Map[Total[Abs[#]] &, c]]];
      Total[Table[If[nz[[j]] === 0, 0, cols[[j]] MaeliEvolve`MaeliEvolveScaleFunction[<|d,
          "Coefficients" -> Map[#[[All, j]] &, c],
          "Label" -> ToString[cols[[j]], InputForm] <> ", term " <> ToString[n]|>][sym]], {j, Length[cols]}]]]]]];
scaleSymbolic[fn_String, sa_Association, rows_, opt_] := Module[
  {yb = sa["Slots"], rec = sa["Recipe"], sym = sa["ScaleSymbol"], n, f, d, sub, chi2, pulls, nz, prodQ},
  n = Length[sa["SlotVars"]] Length[sa["Columns"]];
  (* products of slots, not only of variables that are not run (SM-input shifts under "ParametricSM" -> "Quadratic") *)
  prodQ = n > 0 && (AnyTrue[yb["Quad"], # =!= None && Max[Abs[Normal[#["U"]][[All, sa["SlotIdx"]]]]] > 0 &] ||
                    !FreeQ[yb["Remainder"], Alternatives @@ sa["SlotVars"]]);
  If[opt === False || (opt =!= True && (Length[yb["R0"]] Length[sa["Columns"]] > $ScaleSymbolicMaxFunctions ||
       (prodQ && n > $ScaleSymbolicMaxFunctions) || arraysSymbolicBound[yb] > $SymbolicChi2MaxTerms)),
    Return[{Missing["NotBuilt"], Missing["NotBuilt"]}]];
  f = If[n === 0, None, scaleFn[fn, rec]];
  If[n > 0 && f === None, Return[{Missing["NotBuilt"], Missing["NotBuilt"]}]];
  d = If[f === None, None, First[f]];
  sub = Which[
    n === 0, Dispatch[Thread[sa["SlotVars"] -> 0]],     (* no column left: the low-scale coefficients are zero *)
    !prodQ, {},
    True,
    nz = Unitize[Total[Map[Total[Abs[#]] &, d["Coefficients"]]]];      (* slots x columns: an entry that is not identically zero *)
    Dispatch[MapIndexed[Function[{slot, k},
      slot -> Total[MapIndexed[Function[{x, j},
        If[nz[[First[k], First[j]]] === 0, 0,
          MaeliEvolve`MaeliEvolveScaleFunction[<|d, "Coefficients" -> Map[#[[All, First[k], First[j]]] &, d["Coefficients"]],
            "Label" -> With[{pr = rec["Pairs"][[First[k]]]}, ToString[pr[[1]], InputForm] <> " at " <> progressNumber[pr[[2]]] <>
              " GeV from " <> ToString[x, InputForm]]|>][sym] x]],
        sa["Columns"]]]], sa["SlotVars"]]]];
  chi2 = (arraysSymbolicChi2[yb, scaleLinearPart[sa, d]] /. sub) + Total[((#[[1]] - #[[2, 1]])/#[[2, 2]])^2 & /@ sa["Priors"]];
  If[opt =!= True && ByteCount[chi2] > $ScaleSymbolicMaxBytes, Return[{Missing["NotBuilt"], Missing["NotBuilt"]}]];
  pulls = If[ListQ[rows], Map[{#[[1]], #[[2]], #[[3]] /. sub, #[[4]]} &, arraysPullSymbolic[yb, rows, scaleLinearPart[sa, d]]],
    Missing["NotBuilt"]];
  {chi2, pulls}];
(* the number of bins of a set of arrays, ordinary or with a symbolic scale *)
arraysNBins[a_] := Length[If[scaleArraysQ[a], a["Slots"]["R0"], a["R0"]]];
(* scaleMerge[fn, {scale arrays}] -- MergeLikelihoods: the slot arrays
   merged (the same pair is the same slot), the union of the pairs and of
   the columns; the scale function of the union is made when first needed *)
scaleMerge[fn_String, list_List] := Module[
  {sym = list[[1]]["ScaleSymbol"], loop = list[[1]]["Recipe"]["RGLoopOrder"], id = list[[1]]["Recipe"]["DataID"],
   yb, slotPairs, colMap = <||>, cols, map, pairs, slots},
  If[!AllTrue[list, #["ScaleSymbol"] === sym && #["Recipe"]["RGLoopOrder"] === loop && #["Recipe"]["DataID"] === id &],
    Print["ERROR: ", fn, " -- the inputs do not have the same high-scale symbol, loop order and evolution data."];
    Abort[]];
  yb = arraysMerge[#["Slots"] & /@ list];
  slotPairs = Association[AssociationThread[#["SlotVars"] -> #["Recipe"]["Pairs"]] & /@ list];
  Scan[Function[a, MapIndexed[Function[{c, j}, With[{v = a["Recipe"]["Map"][[All, First[j]]]},
      If[!KeyExistsQ[colMap, c], colMap[c] = v,
        If[colMap[c] =!= v,
          Print["ERROR: ", fn, " -- the inputs do not give the coordinate ", c, " the same meaning at the high ",
                "scale (another flavor symmetry or selection)."];
          Abort[]]]]], a["Columns"]]], list];
  cols = Sort[Keys[colMap]];
  map = If[cols === {}, list[[1]]["Recipe"]["Map"][[All, {}]], SparseArray[Transpose[Normal /@ Lookup[colMap, cols]]]];
  slots = Select[yb["Variables"], KeyExistsQ[slotPairs, #] &]; pairs = Lookup[slotPairs, slots];
  scaleFinish[fn, sym, yb, slotPairs, cols,
    <|"Pairs" -> pairs, "Map" -> map, "RGLoopOrder" -> loop, "DataID" -> id, "Key" -> scaleKey[pairs, map, loop, id]|>,
    Join @@ (#["Priors"] & /@ list)]];
(* arraysMerge for either kind; a mixture is an ERROR *)
arraysMergeAny[fn_String, list_List] := Which[
  (* model likelihoods (block "MODELS"): only with one another *)
  AnyTrue[list, modelArraysQ],
    If[AllTrue[list, modelArraysQ], modelMerge[fn, list],
      Print["ERROR: ", fn, " -- a likelihood that is a function of the parameters of a model (\"Model\") can only ",
            "be merged with likelihoods of the same model."];
      Abort[]],
  NoneTrue[list, scaleArraysQ], arraysMerge[list],
  AllTrue[list, scaleArraysQ], scaleMerge[fn, list],
  True,
    Print["ERROR: ", fn, " -- likelihoods with a symbolic high scale can only be merged with one another."];
    Abort[]];

(* T(L): y coordinates x XVars *)
scaleT[fn_String, sa_Association, value_] := Module[
  {ny = Length[sa["Slots"]["Variables"]], nx = Length[sa["XVars"]], t},
  t = ConstantArray[0., {ny, nx}];
  If[sa["SlotIdx"] =!= {} && sa["ColIdx"] =!= {},
    t[[sa["SlotIdx"], sa["ColIdx"]]] = scaleRows[fn, sa["Recipe"], All, value]];
  MapThread[(t[[#1, #2]] = 1.) &, {sa["FinalIdx"], sa["FinalX"]}];
  SparseArray[t]];
(* the ordinary arrays at a scale (the last four are kept) *)
scaleArraysAt[fn_String, sa_Association, value_] := Module[
  {hit, yb = sa["Slots"], nb, nx = Length[sa["XVars"]], ny, t, ax},
  hit = SelectFirst[$scaleAtCache, #[[1]] === sa["ID"] && #[[2]] === value &, None];
  If[hit =!= None, Return[hit[[3]]]];
  nb = Length[yb["R0"]]; ny = Length[yb["Variables"]];
  t = If[ny > 0 && nx > 0, scaleT[fn, sa, value], None];
  ax = <|"Variables" -> sa["XVars"], "R0" -> yb["R0"],
    "A" -> Which[nb === 0, SparseArray[{}, {0, nx}, 0.],
                 t === None, SparseArray[{}, {nb, nx}, 0.],
                 True, SparseArray[SparseArray[yb["A"]] . t, {nb, nx}, 0.]],
    "Quad" -> Map[If[# === None, None,
       <|"U" -> If[t === None, SparseArray[{}, {Length[#["q"]], nx}, 0.],
                   SparseArray[SparseArray[#["U"]] . t, {Length[#["q"]], nx}, 0.]], "q" -> #["q"]|>] &, yb["Quad"]],
    "Remainder" -> yb["Remainder"], "Blocks" -> yb["Blocks"], "Priors" -> sa["Priors"], "Version" -> 1,
    If[KeyExistsQ[yb, "SMInputs"], "SMInputs" -> yb["SMInputs"], {}]|>;
  ax = arraysWiden[ax, Union[sa["XVars"], priorAllVars[First /@ sa["Priors"]]]];
  $scaleAtCache = Take[Prepend[$scaleAtCache, {sa["ID"], value, ax}], UpTo[4]];
  ax];
(* scaleAt[fn, lik, value] -- the likelihood at a number for its scale: an
   ordinary likelihood (arrays in x; pull rows on them). lik["Variables"]
   keeps the scale symbol, so that "Fixed" -> {L -> value} is accepted by
   what follows; it is a coordinate of the arrays only when it carries a
   prior. *)
scaleAt[fn_String, lik_Association, v0_] := Module[{sa = lik["Arrays"], v, pa},
  v = scaleValue[fn, sa["ScaleSymbol"], v0];
  scaleDataCheck[fn, sa["Recipe"]];
  pa = Lookup[lik, "PullArrays", Missing["NotBuilt"]];
  If[AssociationQ[pa] && scaleArraysQ[pa["Source"]],
    scaleDataCheck[fn, pa["Source"]["Recipe"]];
    pa = <|pa, "Source" -> scaleArraysAt[fn, pa["Source"], v]|>];
  <|lik, "Arrays" -> scaleArraysAt[fn, sa, v], If[KeyExistsQ[lik, "PullArrays"], "PullArrays" -> pa, {}],
    "Options" -> <|Lookup[lik, "Options", <||>], "ScaleValue" -> v|>|>];
(* scalePrep[fn, lik, rules] -- a likelihood with a symbolic scale at the
   value that rules (a "Fixed", a point, the rules of a slice) give it;
   any other likelihood as it is. No value: ERROR. *)
scalePrep[fn_String, lik_, rules_] := (If[AssociationQ[lik], assignedVariablesCheck[fn, lik]]; If[!scaleLikQ[lik], lik,
  With[{sym = lik["Arrays"]["ScaleSymbol"],
        rl = Which[AssociationQ[rules], Normal[rules], ListQ[rules], Cases[Flatten[rules], _Rule | _RuleDelayed], True, {}]},
    With[{hit = Cases[rl, (Rule | RuleDelayed)[s_, v_] /; s === sym :> v]},
      If[hit === {},
        Print["ERROR: ", fn, " -- the high scale of this likelihood is the symbol ", sym, " (\"HiScale\" -> ", sym,
              "): give its value in GeV, ", sym, " -> number (in \"Fixed\" where the function has it, or in the ",
              "point). Chi2Function also takes it as one of its variables."];
        Abort[]];
      scaleAt[fn, lik, First[hit]]]]]);

(* a coefficient as data without symbols, and back: the function object of
   the direct route must hold no coordinate symbol (a replacement applied
   to a call of it would act inside it: Chi2Slice[...] /. CHD -> 0.04
   would turn a target of the running into 0.04) *)
scaleSeal[c_] := With[{h = If[AtomQ[c], c, Head[c]]}, {Context[h], SymbolName[h], If[AtomQ[c], None, List @@ c]}];
scaleUnseal[{ctx_, name_, idx_}] := With[{h = Symbol[ctx <> name]}, If[idx === None, h, h @@ idx]];
(* scaleFunction[fn, lik, vars, fixed, allowAbsent] -- Chi2Function with
   the scale among its variables: the direct route. The function object
   holds the restricted slot arrays and the scale function of the columns
   it needs (those of the listed coordinates and of the fixed ones that
   are not zero). *)
scaleFunction[fn_String, lik_Association, vars_List, fixedRaw_, allowAbsent_, order_Integer : 0] := Module[
  {sa = lik["Arrays"], sym, rec, yb, ny, cols, cfix, others, vpos, xArg, xConst, jsel, f, ry, nx},
  assignedVariablesCheck[fn, lik];
  sym = sa["ScaleSymbol"]; rec = sa["Recipe"]; yb = sa["Slots"]; ny = Length[yb["Variables"]];
  scaleDataCheck[fn, rec];
  {cols, cfix, others} = accessorResolve[fn, lik, <|"Variables" -> sa["Variables"]|>, vars, fixedRaw, allowAbsent];
  (* per variable of the likelihood: the position of its argument, or 0 and its fixed value *)
  vpos = AssociationThread[sa["Variables"] -> Range[Length[sa["Variables"]]]];
  With[{argOf = Association[MapIndexed[If[#1 > 0, #1 -> First[#2], Nothing] &, cols]]},
    xArg = Lookup[argOf, Lookup[vpos, #], 0] & /@ sa["XVars"];
    xConst = cfix[[Lookup[vpos, #]]] & /@ sa["XVars"];
    jsel = Select[Range[Length[sa["ColIdx"]]], xArg[[sa["ColIdx"][[#]]]] > 0 || xConst[[sa["ColIdx"][[#]]]] != 0 &];
    f = If[jsel === {} || sa["SlotIdx"] === {}, None, scaleFn[fn, rec]];
    (* the derivatives with respect to the scale need the scale function
       (its differentiated series); above the limit it is not kept *)
    If[order > 0 && f === None && jsel =!= {} && sa["SlotIdx"] =!= {}, scaleNoSeriesError[fn, sym, rec]];
    ry = arraysRestrict[yb, Range[ny], ConstantArray[0., ny], {}, order, fn];
    MaeliFunction[<|"Fn" -> fn, "K" -> Length[vars], "Order" -> order,
      "Scale" -> <|"R" -> arraysSeal[ry], "NY" -> ny, "Lam" -> First[FirstPosition[vars, sym]],
        "Name" -> ToString[sym, InputForm], "Range" -> scaleRange[],
        "F" -> If[f === None, None, scaleSliced[f, jsel]],
        (* for the rows of the package at a number (no scale function, or a
           scale equal to a low scale): the pairs without symbols *)
        "Targets" -> (scaleSeal /@ rec["Pairs"][[All, 1]]), "Lo" -> N[rec["Pairs"][[All, 2]]],
        "MapJ" -> rec["Map"][[All, jsel]], "Loop" -> rec["RGLoopOrder"],
        "SlotIdx" -> sa["SlotIdx"], "JArg" -> xArg[[sa["ColIdx"][[jsel]]]], "JConst" -> xConst[[sa["ColIdx"][[jsel]]]],
        "FinalIdx" -> sa["FinalIdx"], "FinalArg" -> xArg[[sa["FinalX"]]], "FinalConst" -> xConst[[sa["FinalX"]]],
        "Priors" -> Map[{Lookup[argOf, Lookup[vpos, #[[1]], 0], 0],
                         With[{p = Lookup[vpos, #[[1]], 0]}, If[p > 0, cfix[[p]], 0.]], N[#[[2, 1]]], N[#[[2, 2]]]} &,
                        sa["Priors"]],
        (* for a gradient or Hessian: the first and second derivatives of
           the scale function in t = ln(scale) *)
        If[order > 0 && f =!= None, "F1" -> scaleSliced[f, jsel]["D", 1], {}],
        If[order > 1 && f =!= None, "F2" -> scaleSliced[f, jsel]["D", 2], {}]|>|>]]];
(* the ERROR of a derivative with respect to the scale when the scale
   function is not kept ($ScaleArrayMaxBytes) *)
scaleNoSeriesError[fn_String, what_, rec_Association] := (
  Print["ERROR: ", fn, " -- the derivative with respect to ", what, " needs the scale function of this likelihood ",
        "(its differentiated Chebyshev series), and that function (", Length[rec["Pairs"]], " pairs of a coefficient ",
        "and a low scale, ", Last[Dimensions[rec["Map"]]], " columns, about ",
        Round[1144. Length[rec["Pairs"]] Last[Dimensions[rec["Map"]]]/1.*^6], " MB) is larger than $ScaleArrayMaxBytes = ",
        Round[$ScaleArrayMaxBytes/1.*^6], " MB, so it is not kept. Chi2Function works; a larger $ScaleArrayMaxBytes, ",
        "or fewer coefficients (\"Coefficients\", \"FlavorSymmetry\", a model with fewer left-hand sides), makes the ",
        "derivative available."];
  Abort[]);
scaleRun[d_Association, l_List] := Module[{s = d["Scale"], fn = d["Fn"], x = N[l], lam, y, rj = None, xj, chi, pt},
  If[!VectorQ[x, accessorRealQ],
    Print["ERROR: ", fn, " -- the values must be real, finite numbers; got ", ToString[Short[InputForm[l], 3]], "."];
    Abort[]];
  x = Re[x]; lam = x[[s["Lam"]]];
  If[!(s["Range"][[1]] <= lam <= s["Range"][[2]]),
    Print["ERROR: ", fn, " -- the high scale ", s["Name"], " = ", lam, " GeV is outside the range of the evolution ",
          "data, ", s["Range"][[1]], " to ", s["Range"][[2]], " GeV."];
    Abort[]];
  y = ConstantArray[0., s["NY"]];
  If[s["SlotIdx"] =!= {} && s["JArg"] =!= {},
    xj = MapThread[If[#1 > 0, x[[#1]], #2] &, {s["JArg"], s["JConst"]}];
    rj = If[s["F"] === None,
      scaleExactRows[fn, Transpose[{scaleUnseal /@ s["Targets"], s["Lo"]}], s["MapJ"], s["Loop"], lam],
      With[{m = s["F"][lam], eq = scaleEqualPairs[s["Lo"], lam]},
        If[!MatrixQ[m, NumberQ],
          Print["ERROR: ", fn, " -- the running to the scale ", lam, " GeV failed."]; Abort[]];
        If[eq === {}, m,
          ReplacePart[m, Thread[eq -> scaleExactRows[fn, Transpose[{scaleUnseal /@ s["Targets"][[eq]], s["Lo"][[eq]]}],
                                                      s["MapJ"], s["Loop"], lam]]]]]];
    y[[s["SlotIdx"]]] = rj . xj];
  If[s["FinalIdx"] =!= {},
    y[[s["FinalIdx"]]] = MapThread[If[#1 > 0, x[[#1]], #2] &, {s["FinalArg"], s["FinalConst"]}]];
  If[d["Order"] > 0, Return[scaleRunDerivative[d, x, lam, y, rj, xj], Module]];
  chi = arraysPoint[s["R"], Developer`ToPackedArray[N[y]], 0, fn]["Chi2"] +
    Total[(((If[#[[1]] > 0, x[[#[[1]]]], #[[2]]]) - #[[3]])/#[[4]])^2 & /@ s["Priors"]];
  accessorRealResult[fn, s["R"], "chi2", None, chi]];
(* scaleRunDerivative -- the gradient or Hessian of the direct route. With
   y = T(t) x on the slots (t = ln L, L the scale) and y = x on the
   symbols that are not run, J = dy/dv over the listed variables v:
     the column of a coefficient x_j   T[:, j] (slots), 1 (a final),
     the column of the scale L        T'(t) x / L,
   gradient = J^T g_y, Hessian = J^T H_y J + Sum_i (g_y)_i d2y_i, where the
   second derivatives of the slots are
     d2y/dL2 = (T'' - T') x / L^2,   d2y/dx_j dL = T'[:, j] / L,
   and the priors as for Chi2Function. T', T'' from the differentiated
   Chebyshev series of the scale function. *)
scaleRunDerivative[d_Association, x_List, lam_, y_List, rj_, xj_] := Module[
  {s = d["Scale"], fn = d["Fn"], k = d["K"], order = d["Order"], ny, pt, gy, j, t1, t1x, gs, res, hy, t2x, lp, pr, prv},
  ny = s["NY"]; lp = s["Lam"];
  pt = arraysPoint[s["R"], Developer`ToPackedArray[N[y]], order, fn];
  j = ConstantArray[0., {ny, k}];
  If[rj =!= None,
    MapIndexed[If[#1 > 0, j[[s["SlotIdx"], #1]] += rj[[All, First[#2]]]] &, s["JArg"]];
    t1 = s["F1"][lam];
    If[!MatrixQ[t1, NumberQ], Print["ERROR: ", fn, " -- the derivative of the running at the scale ", lam, " GeV failed."]; Abort[]];
    t1x = t1 . xj;
    j[[s["SlotIdx"], lp]] += t1x/lam];
  MapThread[If[#1 > 0, j[[#2, #1]] += 1.] &, {s["FinalArg"], s["FinalIdx"]}];
  (* data without coordinates (a block with no SMEFT dependence and priors only): zero data parts (Total of an
     empty list is the scalar 0) *)
  gy = If[ny === 0, {}, Total[Values[pt["Gradient"]]]];
  pr = s["Priors"]; prv = (If[#[[1]] > 0, x[[#[[1]]]], #[[2]]]) & /@ pr;
  res = If[order === 1,
    res = If[ny === 0, ConstantArray[0., k], Transpose[j] . gy];
    MapThread[If[#2[[1]] > 0, res[[#2[[1]]]] += 2 (#1 - #2[[3]])/#2[[4]]^2] &, {prv, pr}];
    res,
    hy = If[ny === 0, {}, With[{hm = Total[Values[pt["Hessian"]]]}, (hm + Transpose[hm])/2]];
    res = If[ny === 0, ConstantArray[0., {k, k}], Transpose[j] . hy . j];
    If[rj =!= None && ny > 0,
      gs = gy[[s["SlotIdx"]]];
      t2x = s["F2"][lam] . xj;
      res[[lp, lp]] += gs . (t2x - t1x)/lam^2;
      MapIndexed[If[#1 > 0, With[{v = gs . t1[[All, First[#2]]]/lam}, res[[#1, lp]] += v; res[[lp, #1]] += v]] &, s["JArg"]]];
    Scan[If[#[[1]] > 0, res[[#[[1]], #[[1]]]] += 2/#[[4]]^2] &, pr];
    (res + Transpose[res])/2];
  accessorRealResult[fn, s["R"], {"chi2", "gradient", "Hessian"}[[order + 1]], None, res]];

(* ============================================================
   MODELS.

   "Model" -> {coefficient -> expression, ...} in BuildLikelihood: the
   likelihood as a function of the parameters of a model, whose matching
   rules give the coefficients at the high scale ("HiScale" a number, or no
   running; a scale that depends on the parameters: "A HIGH SCALE THAT
   DEPENDS ON THE PARAMETERS" below). Underneath is the likelihood that
   "Coefficients" = the left-hand sides builds (ordinary arrays in those
   coefficients and in the symbols that are not run); on top, the rules.
   Every number comes from that likelihood: at a point the rules give its
   coefficients, and it is evaluated there.

   The parameters are the symbols of the right-hand sides (not heads, no
   System` symbol; one named like a coefficient, a flavor parameter or an
   SM input shift is an ERROR). They are the parameters at the matching
   scale and are not run. A parameter has no default
   value when the rules cannot be evaluated with it at 0 (a mass in
   (1000/M)^2): every function needs its value. Any other is 0 when it is
   not given (a coupling), like a coefficient.

   lik["Arrays"] of such a likelihood is
     <|"ModelRules" (the rules, as Rule), "Parameters", "NoDefault",
       "TestPoint" (values of the parameters at which every rule is a real
       number: the first of fixed candidates, the same in every session),
       "Under" (the arrays underneath), "XCols" (the positions in Under of
       its coefficients), "XRule" (the rule of each), "PCols" (the
       positions of the symbols that are not run: SM input shifts, an
       override's), "Variables" (the parameters, those symbols, the prior
       symbols), "Priors" (AddPriors: on parameters and those symbols;
       Under has none), "Blocks", "ID", "Version"|>,
   and accessorArrays refuses it. Every function that takes a likelihood
   first goes through modelPrep (its arguments checked; the value of each
   parameter: given, "Fixed", 0, or an ERROR; the likelihood underneath),
   then:
     Chi2Function, Chi2Gradient, Chi2Hessian   modelFunction: the arrays
       underneath restricted once (arraysRestrict) to the coefficients whose
       rules depend on a listed parameter and to the listed symbols that are
       not run, everything else folded in; at each call the rules (a
       Function over placeholders: the object holds no symbol of the
       user's), arraysPoint, and the chain rule with the derivatives of the
       rules (taken with D once, when the function is made; one that is not
       a number at the test point is an ERROR of the gradient and the
       Hessian, never of the chi2);
     Chi2Slice          modelSlice: the rules at the slice, then the slice
                        of the likelihood underneath;
     Chi2QuadraticForm  modelQuadraticForm: rules affine in the listed
                        parameters and a chi2 quadratic on their image,
                        then the value, gradient and Hessian at 0;
     EvalPullTable, ConstrainingObs   modelAtPoint: the point in the
                        coordinates underneath;
     SingleOperatorBounds, BoundTable   each line through Chi2Slice (exact
                        when it is a polynomial) or Chi2Function (the
                        numerical route); no scale in TeV;
     AddPriors, MergeLikelihoods, the replay   modelAddPriors, modelMerge,
                        modelReplayCheck;
     DeltaChi2, DeltaChi2Plot   a plane of two variables
                        (dcSetupModel, dcPlaneModel, dcSampledMinimum in the
                        part "planes of a model likelihood" of the plane
                        functions).
   ============================================================ *)
modelArraysQ[a_] := AssociationQ[a] && KeyExistsQ[a, "ModelRules"];
modelLikQ[lik_] := AssociationQ[lik] && modelArraysQ[Lookup[lik, "Arrays", None]];
(* the stamped rules of a set of options, or None *)
modelStamp[o_] := Replace[Lookup[o, "Model", None], _Missing -> None];
(* what two likelihoods must share to be of one model: the rules, by coefficient name *)
modelKey[o_] := With[{r = modelStamp[o]}, If[r === None, None, Sort[{coordKey[#[[1]]], #[[2]]} & /@ r]]];

(* the candidates of a test point: every parameter of order 0.4, times a scale *)
$modelTestScales = {1., 1000., 0.001, -1., -1000., -0.001, 1.*^6, -1.*^6};
modelCandidates[n_Integer] := Map[# (0.37 + 0.11 Range[n]/(1 + n)) &, $modelTestScales];
(* the values of expressions at numbers for the parameters (Quiet: the
   message of an expression that is not a number there is not shown) *)
modelValues[exprs_List, params_List, vals_List] :=
  Quiet[N[If[params === {}, exprs, exprs /. Dispatch[Thread[params -> vals]]]]];
modelRealQ[v_] := VectorQ[v, accessorRealQ];
(* the parameters of rules: the symbols of their right-hand sides, or an ERROR *)
modelParameters[fn_String, rules_List] := Module[{params = likelihoodVariables[Last /@ rules], bad},
  bad = Select[params, coordLikeQ[#] || MatchQ[#, SMP[_String]] &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- the right-hand sides of \"Model\" contain ", ToString[bad, InputForm],
          ", named like a coefficient, a flavor parameter or an SM input shift: a parameter of a model is a ",
          "symbol of its own. Give ", If[Length[bad] === 1, "it", "them"], " another name."];
    Abort[]];
  params];
(* modelTestPoint[fn, rules, params, what] -- values of the parameters at
   which every right-hand side is a real, finite number: the first of the
   candidates (the same in every session), or an ERROR naming the rules
   that are one at none of them *)
modelTestPoint[fn_String, rules_List, params_List, what_String] := Module[
  {rhs = Last /@ rules, cands = modelCandidates[Length[params]], hit, never, i},
  hit = SelectFirst[cands, modelRealQ[modelValues[rhs, params, #]] &, None];
  If[hit =!= None, Return[hit, Module]];
  never = Pick[First /@ rules,
    Table[NoneTrue[cands, accessorRealQ[First[modelValues[{rhs[[i]]}, params, #]]] &], {i, Length[rhs]}]];
  Print["ERROR: ", fn, " -- ", what, ": ",
        If[never =!= {},
          "the rule" <> If[Length[never] === 1, " for ", "s for "] <> StringRiffle[ToString[#, InputForm] & /@ never, ", "] <>
            If[Length[never] === 1, " gives", " give"] <> " no real number",
          "the rules give no real numbers together"],
        " at any of the test points of the parameters ", ToString[params, InputForm],
        " (each of order 0.4, times 1, 1000, 0.001, -1, -1000, -0.001, 1e6 or -1e6). A right-hand side must be a ",
        "real number once the parameters are (real coefficients only), and a function of yours must be defined ",
        "in this session."];
  Abort[]];
(* the parameters without a default value: those at which, set to 0 alone
   at the test point, a rule is not a real number *)
modelNoDefault[rules_List, params_List, tp_List] := With[{rhs = Last /@ rules},
  Pick[params, Module[{k}, Table[modelRealQ[modelValues[rhs, params, ReplacePart[tp, k -> 0.]]], {k, Length[params]}]], False]];
(* modelSpec[fn, raw, fac] -- the "Model" of a build, checked: <|"Rules",
   "LHS", "Parameters", "TestPoint", "NoDefault"|> *)
modelSpec[fn_String, raw_, fac_] := Module[{rules, lhs, params, tp},
  rules = Which[AssociationQ[raw], Normal[raw], ListQ[raw], raw, True, $Failed];
  If[!(ListQ[rules] && rules =!= {} && AllTrue[rules, MatchQ[#, _Rule | _RuleDelayed] &]),
    Print["ERROR: ", fn, " -- \"Model\" must be a list, not empty, of rules coefficient -> expression in the ",
          "parameters of the model; got ", ToString[Short[InputForm[raw], 3]], "."];
    Abort[]];
  rules = Rule @@@ rules;           (* a RuleDelayed: its right-hand side evaluated now *)
  lhs = First /@ rules;
  If[!(AllTrue[lhs, coordLikeQ] && DuplicateFreeQ[coordKey /@ lhs]),
    Print["ERROR: ", fn, " -- the left-hand sides of \"Model\" must be coefficients (CHD, Cuu[3, 3, 3, 3]) or, with ",
          "\"FlavorSymmetry\", parameters of the symmetry (CHq1[\"ii\"]), each once; got ",
          ToString[Short[InputForm[lhs], 3]], "."];
    Abort[]];
  coefficientCheck[fn, lhs, fac, "\"Model\" (a left-hand side)"];
  params = modelParameters[fn, rules];
  tp = modelTestPoint[fn, rules, params, "\"Model\""];
  <|"Rules" -> rules, "LHS" -> lhs, "Parameters" -> params, "TestPoint" -> tp,
    "NoDefault" -> modelNoDefault[rules, params, tp]|>];
(* the replay: the stamped rules must give real numbers in this session (a
   function of the user's that is not defined there: as for "RGEFunc") *)
modelReplayCheck[fn_String, rules_List] :=
  modelTestPoint[fn, rules, modelParameters[fn, rules], "a rule of the model (\"Model\") in this session"];
(* and the scale expression, which must be a number of GeV in the range of
   the data at the same test point *)
modelReplayCheck[fn_String, rules_List, scale_] := If[scale === None, modelReplayCheck[fn, rules],
  modelScaleTestPoint[fn, rules, scale, modelScaleParameters[fn, rules, scale],
    "a rule or the high scale of the model (\"Model\", \"HiScale\") in this session"]];

(* the positions of the coordinates underneath: <|"XCols" (its coefficients),
   "XRule" (the rule of each), "PCols" (the symbols that are not run)|>. Built
   with "Coefficients" = the left-hand sides, every coefficient underneath
   has a rule. *)
(* the coordinates of the arrays underneath: their variables, or (a symbolic
   scale underneath) the coordinates x of the slot arrays *)
modelUnderVars[under_Association] := If[scaleArraysQ[under], under["XVars"], under["Variables"]];
modelColumns[fn_String, under_Association, lhs_List] := Module[
  {uv = modelUnderVars[under], keys = coordKey /@ lhs, pos},
  pos = Map[If[coordLikeQ[#], First[FirstPosition[keys, coordKey[#], {0}, {1}]], -1] &, uv];
  If[MemberQ[pos, 0],
    Print["ERROR: ", fn, " -- the coefficient ", ToString[First[Pick[uv, pos, 0]], InputForm], " of the likelihood ",
          "underneath has no rule of the model (an internal inconsistency)."];
    Abort[]];
  <|"XCols" -> Flatten[Position[pos, p_ /; p > 0, {1}, Heads -> False]],
    "XRule" -> Select[pos, # > 0 &],
    "PCols" -> Flatten[Position[pos, -1, {1}, Heads -> False]]|>];
(* a parameter must not also be a symbol of a prediction (an override's) *)
modelClash[fn_String, params_List, pass_List] := With[{c = Intersection[params, pass]},
  If[c =!= {},
    Print["ERROR: ", fn, " -- ", ToString[c, InputForm], If[Length[c] === 1, " is", " are"], " a parameter of the ",
          "model and also a symbol of a prediction (an override): give the parameter another name."];
    Abort[]]];
(* modelSymbolic[fn, under, rules, scale, rows, opt] -- {lik["Chi2"], lik["PullTable"]} of a model likelihood:
   the symbolic forms of the arrays underneath with every coefficient replaced by its rule and
   the private scale symbol by the scale of the model. Written by the rules of the other likelihoods (at most
   $SymbolicChi2MaxTerms terms; a symbolic scale: scaleSymbolic) and, since a rule can be long, when the result has at
   most $ScaleSymbolicMaxBytes (an estimate above ten times that: not formed at all); with opt True whatever its size,
   never with False. Otherwise Missing["NotBuilt"] for both. *)
modelSymbolic[fn_String, under_Association, rules_List, scale_, rows_, opt_] := Module[
  {none = {Missing["NotBuilt"], Missing["NotBuilt"]}, uv = modelUnderVars[under], keys, map, scaleQ = scaleArraysQ[under], n, size, res},
  If[opt === False, Return[none]];
  keys = AssociationThread[(coordKey[First[#]] & /@ rules) -> (Last /@ rules)];
  map = (# -> keys[coordKey[#]]) & /@ Select[uv, coordLikeQ[#] && KeyExistsQ[keys, coordKey[#]] &];
  If[opt =!= True,
    n = arraysSymbolicBound[If[scaleQ, under["Slots"], under]];
    size = If[map === {}, 0, Mean[N[ByteCount[Last[#]]] & /@ map]];
    If[n > $SymbolicChi2MaxTerms ||
       (* the rules written out: one per term linear in the coefficients, two per product *)
       size If[scaleQ, arraysNBins[under] Length[map], n] If[scaleQ || AllTrue[under["Quad"], # === None &], 1, 2] > 10 $ScaleSymbolicMaxBytes,
      Return[none]]];
  res = If[scaleQ, scaleSymbolic[fn, under, rows, opt],
    {arraysSymbolicChi2[under], If[ListQ[rows], arraysPullSymbolic[under, rows], Missing["NotBuilt"]]}];
  If[scaleQ && scale =!= None, AppendTo[map, under["ScaleSymbol"] -> scale]];
  res = res /. Dispatch[map];
  If[opt =!= True && ByteCount[First[res]] > $ScaleSymbolicMaxBytes, none, res]];
(* modelWrap[fn, lik, info, hiScale, symbolicOpt] -- the model likelihood on
   top of the likelihood lik that "Coefficients" = the left-hand sides built *)
modelWrap[fn_String, lik_LikelihoodObject, info_Association, hiScale_, symbolicOpt_] := Module[
  {a = lik[[1]], under, cols, pass, ma, chi2, pulls},
  under = a["Arrays"];
  cols = modelColumns[fn, under, info["LHS"]];
  pass = modelUnderVars[under][[cols["PCols"]]];
  modelClash[fn, info["Parameters"], pass];
  ma = <|"ModelRules" -> info["Rules"], "Parameters" -> info["Parameters"], "NoDefault" -> info["NoDefault"],
    "TestPoint" -> info["TestPoint"], "Under" -> under, cols,
    "Variables" -> Union[info["Parameters"], pass], "Priors" -> {}, "Blocks" -> under["Blocks"],
    "ID" -> CreateUUID["model-"], "Version" -> 1,
    (* the high scale as an expression in the parameters *)
    If[KeyExistsQ[info, "Scale"], "Scale" -> info["Scale"], {}]|>;
  {chi2, pulls} = modelSymbolic[fn, under, info["Rules"], Lookup[info, "Scale", None],
    With[{pa = Lookup[a, "PullArrays", None]}, If[AssociationQ[pa], pa["Rows"], None]], symbolicOpt];
  LikelihoodObject @ <|a, "Chi2" -> chi2, "PullTable" -> pulls,
    "Variables" -> ma["Variables"], "Arrays" -> ma, "Model" -> info["Rules"], "HiScale" -> hiScale,
    "Options" -> <|a["Options"], "Model" -> info["Rules"], "SymbolicChi2" -> symbolicOpt|>|>];
(* MergeLikelihoods: the arrays underneath merged; the rules are those of
   every input (CHECK 1f of MergeLikelihoods) *)
modelMerge[fn_String, list_List] := Module[{first = list[[1]], key, under, cols, pass, pri},
  (* the rules, and the scale expression of a model whose scale depends on its parameters *)
  key[a_] := {Sort[{coordKey[#[[1]]], #[[2]]} & /@ a["ModelRules"]], Lookup[a, "Scale", None]};
  If[!AllTrue[list, key[#] === key[first] &],
    Print["ERROR: ", fn, " -- the inputs are not likelihoods of the same model (\"Model\" rules",
          If[KeyExistsQ[first, "Scale"], " and \"HiScale\" expression", ""], ")."];
    Abort[]];
  (* (a symbolic scale underneath: scaleMerge, by arraysMergeAny) *)
  under = arraysMergeAny[fn, #["Under"] & /@ list];
  cols = modelColumns[fn, under, First /@ first["ModelRules"]];
  pass = modelUnderVars[under][[cols["PCols"]]];
  modelClash[fn, first["Parameters"], pass];
  pri = Join @@ (#["Priors"] & /@ list);
  <|first, "Under" -> under, cols, "Priors" -> pri,
    "Variables" -> Union[first["Parameters"], pass, priorAllVars[First /@ pri]], "Blocks" -> under["Blocks"],
    "ID" -> CreateUUID["model-"]|>];

(* modelPrep[fn, lik, listed, fixed, allowAbsent] -- THE preparation step
   of a model likelihood, for every function: the arguments checked as
   accessorResolve checks them (a listed or "Fixed" variable must be a
   parameter atom, listed once, and a variable of the likelihood unless
   "AllowAbsent" -> True; "Fixed" values real numbers), and the value of
   each parameter that is not listed: its "Fixed" value, else 0, else (no
   default value) an ERROR naming it. Returns <|"Model" -> the model
   arrays, "P" -> the parameters, "PArg" -> per parameter its position in
   listed or 0, "PVal" -> per parameter its value when it is not listed
   (0. when it is), "Fixed" -> variable -> value (variables of the
   likelihood only), "Under" -> the likelihood underneath (its arrays and
   pull rows)|>. *)
modelPrep[fn_String, lik_Association, listed_List, fixedRaw_, allowAbsent_] := Module[
  {ma = lik["Arrays"], fixed, known, all, bad, dup, unknown, hint, fx, miss, P, pos},
  assignedVariablesCheck[fn, lik];
  If[!BooleanQ[allowAbsent],
    Print["ERROR: ", fn, " -- \"AllowAbsent\" must be True or False; got ", ToString[allowAbsent, InputForm], "."];
    Abort[]];
  fixed = Which[
    AssociationQ[fixedRaw], Normal[fixedRaw],
    ListQ[fixedRaw] && AllTrue[fixedRaw, MatchQ[#, _Rule | _RuleDelayed] &], fixedRaw,
    True,
      Print["ERROR: ", fn, " -- \"Fixed\" must be a list of rules variable -> real number; got ",
            ToString[Short[InputForm[fixedRaw], 3]], "."];
      Abort[]];
  known = AssociationThread[ma["Variables"] -> True];
  all = Join[listed, First /@ fixed];
  bad = Select[all, !(KeyExistsQ[known, #] || accessorAtomQ[#]) &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- not parameter atoms (a symbol, a symbol with integer indices, ",
          "or SMP[\"...\"]): ", ToString[bad, InputForm], "."];
    Abort[]];
  dup = Select[Tally[all], #[[2]] > 1 &][[All, 1]];
  If[dup =!= {},
    Print["ERROR: ", fn, " -- listed more than once (in the variables, or both there and in ",
          "\"Fixed\"): ", ToString[dup, InputForm], "."];
    Abort[]];
  unknown = Select[all, !KeyExistsQ[known, #] &];
  If[unknown =!= {} && !allowAbsent,
    hint[v_] := absentHint[v, Keys[known]];
    smInputsGoneCheck[fn, lik, unknown];
    Print["ERROR: ", fn, " -- not variables of this likelihood (a function of the parameters of a model; its ",
          "variables are lik[\"Variables\"]): ", StringRiffle[(ToString[#, InputForm] <> hint[#]) & /@ unknown, ", "],
          ". \"AllowAbsent\" -> True ignores them (the chi2 does not depend on them)."];
    Abort[]];
  bad = Select[fixed, !accessorRealQ[#[[2]]] &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- the values of \"Fixed\" must be real numbers; got ",
          ToString[bad, InputForm], "."];
    Abort[]];
  fx = Association[(#[[1]] -> Re[N[#[[2]]]]) & /@ Select[fixed, KeyExistsQ[known, #[[1]]] &]];
  P = ma["Parameters"];
  miss = Select[ma["NoDefault"], !MemberQ[listed, #] && !KeyExistsQ[fx, #] &];
  If[miss =!= {},
    Print["ERROR: ", fn, " -- the parameter", If[Length[miss] === 1, " ", "s "],
          StringRiffle[ToString[#, InputForm] & /@ miss, ", "], " of the model ",
          If[Length[miss] === 1, "has", "have"], " no default value (the rules cannot be evaluated with ",
          If[Length[miss] === 1, "it", "them"], " at 0): give ", If[Length[miss] === 1, "its value", "their values"],
          ", in \"Fixed\" or among the variables."];
    Abort[]];
  pos = AssociationThread[listed -> Range[Length[listed]]];
  <|"Model" -> ma, "P" -> P, "PArg" -> Lookup[pos, P, 0], "PVal" -> N[Lookup[fx, P, 0.]], "Fixed" -> fx,
    "Under" -> <|lik, "Arrays" -> ma["Under"], "Variables" -> ma["Under"]["Variables"]|>|>];
(* the values of the rules ks at the values pv of all parameters: real
   numbers, or an ERROR naming the rule and the point *)
modelRuleValues[fn_String, ma_Association, ks_List, pv_List] := Module[{v, b},
  If[ks === {}, Return[{}, Module]];
  v = modelValues[(Last /@ ma["ModelRules"])[[ks]], ma["Parameters"], pv];
  If[modelRealQ[v], Return[Re[v], Module]];
  b = First[Flatten[Position[v, x_ /; !accessorRealQ[x], {1}, Heads -> False]]];
  Print["ERROR: ", fn, " -- the rule for ", ToString[ma["ModelRules"][[ks[[b]], 1]], InputForm], " of the model is ",
        "not a real, finite number at ", arraysPointString[ma["Parameters"], pv], ": ",
        ToString[Short[InputForm[v[[b]]], 3]], "."];
  Abort[]];
(* placeholders for the parameters inside a function object *)
modelPlaceholders[n_Integer] := Module[{k}, Table[Symbol["MaeliModelArg`p" <> ToString[k]], {k, n}]];
(* the priors on a combination of a model likelihood's function data: per prior {w, c, mu, sigma},
   w the coefficients over the k listed variables and c the value of its other variables (their "Fixed" values or 0;
   a combination on a model never holds a parameter): the prior's value at x is w.x + c *)
modelComboPriors[priors_List, vpos_Association, fx_Association, k_Integer] := Map[Function[p,
    Module[{w = ConstantArray[0., k], c = 0., j},
      Scan[Function[t, j = Lookup[vpos, Key[t[[1]]], 0];
          If[j > 0, w[[j]] += N[t[[2]]], c += N[t[[2]]] N[Lookup[fx, Key[t[[1]]], 0.]]]], priorTerms[p[[1]]]];
      {w, c, N[p[[2, 1]]], N[p[[2, 2]]]}]],
  Select[priors, priorComboQ[First[#]] &]];
(* their value, gradient and Hessian at x *)
modelComboValue[pc_List, x_List] := Total[((#[[1]] . x + #[[2]] - #[[3]])/#[[4]])^2 & /@ pc];
modelComboGradient[pc_List, x_List] := Total[(2 (#[[1]] . x + #[[2]] - #[[3]])/#[[4]]^2 #[[1]]) & /@ pc];
modelComboHessian[pc_List] := Total[(2 Outer[Times, #[[1]], #[[1]]]/#[[4]]^2) & /@ pc];

(* modelCouplingFunction[ph, e] -- the function of the placeholders ph that gives e, with each distinct call of
   MaeliSMCoupling (and of its derivatives) in e evaluated once per call (the one-loop rules of a model with about 200
   coefficients can hold hundreds of such calls but only a few distinct ones, and Function @@ {ph, e} evaluates all of
   them at every point). The calls are replaced by placeholders in the stored tree of e without evaluating it, so the
   arithmetic is that of Function @@ {ph, e} *)
modelCouplingFunction[ph_List, e_] := Module[{cs, loc, rf, cf, i},
  cs = DeleteDuplicates[Cases[e, (MaeliEvolve`MaeliSMCoupling | Derivative[__][MaeliEvolve`MaeliSMCoupling])[__],
                              {0, Infinity}, Heads -> True]];
  If[cs === {}, Return[Function @@ {ph, e}, Module]];
  loc = Table[Symbol["MaeliModelArg`c" <> ToString[i]], {i, Length[cs]}];
  rf = Function @@ Prepend[(Hold @@ {e}) /. Dispatch[Thread[cs -> loc]], Join[ph, loc]];
  cf = Function @@ Prepend[Hold @@ {cs}, ph];
  With[{rf = rf, cf = cf}, Function[Null, rf @@ Join[{##}, cf[##]]]]];
(* modelFunctionData[fn, lik, vars, fixed, allowAbsent, order] -- the data of
   the function that Chi2Function (order 0), Chi2Gradient (1) or Chi2Hessian
   (2) returns for a model likelihood (see the head of this block) *)
modelFunctionData[fn_String, lik_Association, vars_List, fixedRaw_, allowAbsent_, order_Integer] := Module[
  {mp, ma, under, uv, P, nP, xcols, xrule, pcols, rhs, lp, varyK, constK, xConst, fx, sArg, lsK, cols,
   oval, cfix, others, R, ph, rhsPh, tpPh, chk, jac = None, hes = None, hesZero = False, vpos, priors, tm, a, b, i},
  (* (the locals cleared on every exit: a Table of derivatives of the rules kept lp, ph, rhsPh; localsCleared) *)
  localsCleared[{mp, ma, under, uv, P, nP, xcols, xrule, pcols, rhs, lp, varyK, constK, xConst, fx, sArg, lsK, cols, oval, cfix,
                 others, R, ph, rhsPh, tpPh, chk, jac, hes, hesZero, vpos, priors, tm},
  mp = modelPrep[fn, lik, vars, fixedRaw, allowAbsent];
  ma = mp["Model"]; under = ma["Under"]; uv = under["Variables"]; P = mp["P"]; nP = Length[P];
  xcols = ma["XCols"]; xrule = ma["XRule"]; pcols = ma["PCols"]; rhs = Last /@ ma["ModelRules"];
  (* the listed parameters (in the order of P), the rules that depend on them *)
  lp = Flatten[Position[mp["PArg"], p_ /; p > 0, {1}, Heads -> False]];
  varyK = If[lp === {}, {}, Select[Range[Length[xcols]], !FreeQ[rhs[[xrule[[#]]]], Alternatives @@ P[[lp]]] &]];
  constK = Complement[Range[Length[xcols]], varyK];
  (* the other coefficients, once: real numbers, or an ERROR naming the rule *)
  xConst = modelRuleValues[fn, ma, xrule[[constK]], mp["PVal"]];
  fx = mp["Fixed"];
  (* the symbols that are not run: listed, fixed, or 0 *)
  sArg = Lookup[AssociationThread[vars -> Range[Length[vars]]], uv[[pcols]], 0];
  lsK = Flatten[Position[sArg, p_ /; p > 0, {1}, Heads -> False]];
  cols = Join[xcols[[varyK]], pcols[[lsK]]];
  oval = Association[Join[Thread[uv[[xcols[[constK]]]] -> xConst],
    Map[uv[[#]] -> fx[uv[[#]]] &, Select[pcols[[Complement[Range[Length[pcols]], lsK]]], KeyExistsQ[fx, uv[[#]]] &]]]];
  cfix = Developer`ToPackedArray[N[Lookup[oval, uv, 0.]]];
  others = (# -> Lookup[oval, #, 0]) & /@ uv[[Complement[Range[Length[uv]], cols]]];
  R = arraysRestrict[under, cols, cfix, others, order, fn];
  (* the rules that vary, as functions of the values of all parameters *)
  ph = modelPlaceholders[nP];
  rhsPh = rhs[[xrule[[varyK]]]] /. Dispatch[Thread[P -> ph]];
  (* their derivatives, taken once; each must be a number at the test point *)
  tpPh = Dispatch[Thread[ph -> ma["TestPoint"]]];
  chk[d_, what_] := Do[With[{v = Flatten[{Quiet[N[d[[i]] /. tpPh]]}]},
      If[!AllTrue[v, accessorRealQ],
        Print["ERROR: ", fn, " -- the ", what, " of the rule for ",
              ToString[ma["ModelRules"][[xrule[[varyK[[i]]]], 1]], InputForm], " with respect to ",
              ToString[P[[lp]], InputForm], " cannot be formed: it is not a number at the test point ",
              arraysPointString[P, ma["TestPoint"]], " (",
              ToString[Short[InputForm[First[Select[v, !accessorRealQ[#] &]]], 3]], "). Chi2Function needs no ",
              "derivative."];
        Abort[]]], {i, Length[varyK]}];
  If[order >= 1 && varyK =!= {},
    With[{d = Table[D[rhsPh[[i]], ph[[a]]], {i, Length[varyK]}, {a, lp}]},
      chk[d, "derivative"]; jac = modelCouplingFunction[ph, d]]];
  If[order >= 2 && varyK =!= {},
    With[{d = Table[D[rhsPh[[i]], ph[[a]], ph[[b]]], {i, Length[varyK]}, {a, lp}, {b, lp}]},
      chk[d, "second derivative"]; hes = modelCouplingFunction[ph, d];
      (* rules affine in the listed parameters, the others at their values (the test of Chi2QuadraticForm): a second
         derivative that is zero on both sides of a kink (Sqrt[(g + 1/100)^2]) or before the others are set (g^2 k
         with k = 0) does not decide it *)
      (* never when the rules are not numbers at the default point, where the constant matrix is formed: a listed
         parameter without a default value (a mass), or a default point singular only jointly
         (-2 g^2 1000^2/(M^2 + (246 g)^2): each parameter at 0 alone passes), and the first and second derivatives
         too, which the matrix uses (a finite rule with a singular derivative,
         g^2/(3000 + Sqrt[dm^2 + (246 g)^2])^2) *)
      hesZero = !IntersectingQ[P[[lp]], ma["NoDefault"]] && With[{ul = Complement[Range[nP], lp]},
        AllTrue[rhsPh /. Dispatch[Thread[ph[[ul]] -> mp["PVal"][[ul]]]],
          PolynomialQ[#, ph[[lp]]] && Max[0, Total /@ CoefficientRules[#, ph[[lp]]][[All, 1]]] <= 1 &]] &&
        Quiet[With[{pv = mp["PVal"]},
          modelRealQ[modelValues[rhsPh, ph, pv]] && MatrixQ[N[jac @@ pv], accessorRealQ] &&
          ArrayQ[N[hes @@ pv], 3, accessorRealQ]]]]];
  (* priors: {position of the symbol in vars or 0, its value when not listed, mu, sigma} *)
  vpos = AssociationThread[vars -> Range[Length[vars]]];
  priors = Map[{Lookup[vpos, Key[#[[1]]], 0],
      With[{k = First[FirstPosition[P, #[[1]], {0}, {1}]]}, If[k > 0, mp["PVal"][[k]], Lookup[fx, Key[#[[1]]], 0.]]],
      N[#[[2, 1]]], N[#[[2, 2]]]} &, Select[ma["Priors"], !priorComboQ[First[#]] &]];
  <|"Fn" -> fn, "K" -> Length[vars], "Order" -> order,
    "Model" -> <|"R" -> arraysSeal[R], "RuleF" -> modelCouplingFunction[ph, rhsPh], "Jac" -> jac, "Hes" -> hes,
      "HesZero" -> hesZero,
      "PVal" -> Developer`ToPackedArray[N[mp["PVal"]]], "PPos" -> lp, "PArg" -> mp["PArg"][[lp]],
      "NV" -> Length[varyK], "SArg" -> sArg[[lsK]],
      "RuleNames" -> (ToString[#, InputForm] & /@ ma["ModelRules"][[xrule[[varyK]], 1]]),
      "ParNames" -> (ToString[#, InputForm] & /@ P), "VarNames" -> (ToString[#, InputForm] & /@ vars),
      "Priors" -> priors, "PriorsCombo" -> modelComboPriors[ma["Priors"], vpos, Association[fx], Length[vars]]|>|>]];
modelFunction[fn_String, lik_Association, vars_List, fixed_, allowAbsent_, order_Integer] :=
  If[!modelScaleQ[lik["Arrays"]],
    MaeliFunction[modelFunctionData[fn, lik, vars, fixed, allowAbsent, order]],
    (* the model at the value of its scale when no listed variable enters
       the scale; otherwise the direct route with the scale term *)
    With[{r = modelScaleRoute[fn, lik, vars, fixed, allowAbsent]},
      If[KeyExistsQ[r, "Lik"], MaeliFunction[modelFunctionData[fn, r["Lik"], vars, fixed, allowAbsent, order]],
        MaeliFunction[modelScaleFunctionData[fn, lik, vars, r["Prep"], order]]]]];
(* modelRun[d, l] -- a call of such a function with the values l of its
   variables: the rules, the arrays underneath, the chain rule. With v the
   coordinates of the restricted arrays (the varying coefficients, then the
   listed symbols that are not run) and T = dv/dl:
     gradient = T^T g_v,  Hessian = T^T H_v T + Sum_i (g_v)_i d^2 v_i/dl dl,
   plus the priors. *)
modelRun[d_Association, l_List] := Module[
  {m = d["Model"], fn = d["Fn"], k = d["K"], order = d["Order"], x, pv, nv, xv, v, pt, pr, prv, b,
   nr, t, j, gv, hv, h2, res, pc},
  x = N[l];
  If[!VectorQ[x, accessorRealQ],
    Print["ERROR: ", fn, " -- the values must be real, finite numbers; got ", ToString[Short[InputForm[l], 3]], "."];
    Abort[]];
  x = Re[x];
  pv = m["PVal"]; If[m["PPos"] =!= {}, pv[[m["PPos"]]] = x[[m["PArg"]]]];
  nv = m["NV"];
  xv = If[nv === 0, {}, Quiet[N[m["RuleF"] @@ pv]]];
  If[!modelRealQ[xv],
    b = First[Flatten[Position[xv, y_ /; !accessorRealQ[y], {1}, Heads -> False]]];
    Print["ERROR: ", fn, " -- the rule for ", m["RuleNames"][[b]], " of the model is not a real, finite number at ",
          arraysPointString[m["ParNames"], pv], ": ", ToString[Short[InputForm[xv[[b]]], 3]], "."];
    Abort[]];
  v = Join[Re[xv], x[[m["SArg"]]]];
  (* order -1 ("Profile"): the residual of the arrays underneath and their point *)
  If[order === -1, Return[<|"R" -> If[Length[m["R"]["R0"]] === 0, {}, arraysPoint[m["R"], Developer`ToPackedArray[N[v]], -1, fn]],
                            "V" -> N[v]|>, Module]];
  pt = arraysPoint[m["R"], Developer`ToPackedArray[N[v]], order, fn];
  accessorRealCheck[fn, m["R"], order, pt, m["VarNames"], x];
  pr = m["Priors"];
  prv = (If[#[[1]] > 0, x[[#[[1]]]], #[[2]]]) & /@ pr;
  pc = Lookup[m, "PriorsCombo", {}];
  If[order >= 1,
    nr = Length[v]; t = ConstantArray[0., {nr, k}];
    If[nv > 0 && m["PPos"] =!= {},
      j = Quiet[N[m["Jac"] @@ pv]];
      If[!MatrixQ[j, accessorRealQ],
        b = First[Select[Range[nv], !VectorQ[j[[#]], accessorRealQ] &]];
        Print["ERROR: ", fn, " -- the derivative of the rule for ", m["RuleNames"][[b]], " of the model is not a ",
              "real, finite number at ", arraysPointString[m["ParNames"], pv], ": ", ToString[Short[InputForm[j[[b]]], 3]], "."];
        Abort[]];
      t[[1 ;; nv, m["PArg"]]] = Re[j]];
    MapIndexed[(t[[nv + First[#2], #1]] = 1.) &, m["SArg"]];
    gv = Total[Values[pt["Gradient"]]]];
  res = Switch[order,
    0, pt["Chi2"] + Total[MapThread[((#1 - #2[[3]])/#2[[4]])^2 &, {prv, pr}]] + If[pc === {}, 0, modelComboValue[pc, x]],
    1, res = If[nr === 0 || k === 0, ConstantArray[0., k], Transpose[t] . gv];
       MapThread[If[#2[[1]] > 0, res[[#2[[1]]]] += 2 (#1 - #2[[3]])/#2[[4]]^2] &, {prv, pr}];
       If[pc =!= {}, res += modelComboGradient[pc, x]];
       res,
    2, hv = With[{hm = Total[Values[pt["Hessian"]]]}, (hm + Transpose[hm])/2];
       res = If[nr === 0 || k === 0, ConstantArray[0., {k, k}], Transpose[t] . hv . t];
       If[nv > 0 && m["PPos"] =!= {},
         h2 = Quiet[N[m["Hes"] @@ pv]];
         If[!ArrayQ[h2, 3, accessorRealQ],
           b = First[Select[Range[nv], !MatrixQ[h2[[#]], accessorRealQ] &]];
           Print["ERROR: ", fn, " -- the second derivative of the rule for ", m["RuleNames"][[b]], " of the model is ",
                 "not a real, finite number at ", arraysPointString[m["ParNames"], pv], "."];
           Abort[]];
         res[[m["PArg"], m["PArg"]]] += gv[[1 ;; nv]] . Re[h2]];
       Scan[If[#[[1]] > 0, res[[#[[1]], #[[1]]]] += 2/#[[4]]^2] &, pr];
       If[pc =!= {}, res += modelComboHessian[pc]];
       (res + Transpose[res])/2];
  If[accessorRealQ1[res], Re[res],
    accessorRealResult[fn, m["R"], {"chi2", "gradient", "Hessian"}[[order + 1]],
      arraysPointString[m["VarNames"], x], res]]];
(* modelSlice[fn, lik, spec, allowAbsent] -- Chi2Slice on a model
   likelihood: the parameters on the slice (listed -> their right-hand
   sides, the others 0; one without a default value must be listed), the
   rules there, then the slice of the likelihood underneath, with the priors.
   Expanded as an ordinary slice is: when every element is a bare variable,
   the rules are polynomials in them and no remainder depends on what
   varies; otherwise as it is. *)
modelSlice[fn_String, lik_Association, spec_List, allowAbsent_] := Module[
  {ruleQ = MatchQ[#, _Rule | _RuleDelayed] &, lhs, rhs, mp, ma, under, uv, P, pv, xcols, xrule, pcols, xv, bad,
   sArg, uSpec, chi, val, varying, sub},
  lhs = If[ruleQ[#], First[#], #] & /@ spec;
  rhs = If[ruleQ[#], Last[#], #] & /@ spec;
  mp = modelPrep[fn, lik, lhs, {}, allowAbsent];
  ma = mp["Model"]; under = ma["Under"]; uv = under["Variables"]; P = mp["P"];
  xcols = ma["XCols"]; xrule = ma["XRule"]; pcols = ma["PCols"];
  pv = MapThread[If[#1 > 0, rhs[[#1]], 0] &, {mp["PArg"], P}];
  (* (Quiet: a rule that is not a number here is the ERROR below, not a message). Each distinct call of MaeliSMCoupling
     once (modelCouplingFunction): the 187 rules of a model can hold 238 calls of 3 distinct ones, which would be
     evaluated at every slice of a plane *)
  xv = Quiet[With[{ph = modelPlaceholders[Length[P]]},
    modelCouplingFunction[ph, (Last /@ ma["ModelRules"])[[xrule]] /. Thread[P -> ph]] @@ pv]];
  (* a rule that is a constant on the slice must be a real number *)
  bad = Select[Range[Length[xv]], likelihoodVariables[xv[[#]]] === {} && !accessorRealQ[Quiet[N[xv[[#]]]]] &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- the rule for ", ToString[ma["ModelRules"][[xrule[[First[bad]]], 1]], InputForm],
          " of the model is not a real, finite number on this slice: ", ToString[Short[InputForm[xv[[First[bad]]]], 3]], "."];
    Abort[]];
  sArg = Lookup[AssociationThread[lhs -> Range[Length[lhs]]], uv[[pcols]], 0];
  uSpec = Join[Thread[uv[[xcols]] -> xv], Flatten[MapThread[If[#2 > 0, {#1 -> rhs[[#2]]}, {}] &, {uv[[pcols]], sArg}], 1]];
  chi = Chi2Slice[mp["Under"], uSpec];
  val[s_] := Which[MemberQ[P, s], pv[[First[FirstPosition[P, s, {0}, {1}]]]],
                   MemberQ[lhs, s], rhs[[First[FirstPosition[lhs, s, {0}, {1}]]]], True, 0];
  chi = chi + With[{pt = Total[((priorKeyValue[#[[1]], val] - #[[2, 1]])/#[[2, 2]])^2 & /@ ma["Priors"]]},
    (* the bound on the rounding of the expanded polynomial (boundsLine) includes these priors too *)
    If[TrueQ[$arraysPolyAbs] && $arraysPolyVar =!= None,
      Sow[modelPriorAbs[ma["Priors"], val, $arraysPolyVar], "arraysPolyAbs"]];
    (* the polynomial formed with more digits (boundsCertify) keeps them: its numbers taken as exact *)
    If[$arraysPolyVar =!= None && NumericQ[$arraysPolyPrec] && $arraysPolyPrec > MachinePrecision,
      SetPrecision[pt, $arraysPolyPrec], pt]];
  varying = Join[Pick[uv[[xcols]], !FreeQ[#, Alternatives @@ lhs] & /@ xv], Pick[uv[[pcols]], # > 0 & /@ sArg]];
  sub = Dispatch[Join[Select[Thread[uv[[xcols]] -> xv], !MemberQ[varying, First[#]] &],
                      Map[# -> 0 &, Pick[uv[[pcols]], # === 0 & /@ sArg]]]];
  If[NoneTrue[spec, ruleQ] && AllTrue[xv, PolynomialQ[#, lhs] &] &&
     AllTrue[under["Remainder"], FreeQ[# /. sub, Alternatives @@ varying] &],
    Expand[chi], chi]];
(* modelImage[m, k] -- T = dv/dl of rules that are affine in the k listed
   variables (m = the "Model" data of a function of order >= 1): constant.
   modelSlotLinearQ[R, sl, t] -- has the bin of the slot sl no quadratic term
   on that image? (Both shared by Chi2QuadraticForm and Chi2Hessian.) *)
modelImage[m_Association, k_Integer] := Module[{t = ConstantArray[0., {m["NV"] + Length[m["SArg"]], k}]},
  If[m["NV"] > 0 && m["PPos"] =!= {}, t[[1 ;; m["NV"], m["PArg"]]] = Re[N[m["Jac"] @@ m["PVal"]]]];
  MapIndexed[(t[[m["NV"] + First[#2], #1]] = 1.) &, m["SArg"]];
  t];
modelSlotLinearQ[R_Association, sl_List, t_List] := With[
  {ud = Normal[R["U"][[sl[[2]] ;; sl[[3]]]]] . t, qs = Normal[R["Q"][[sl[[2]] ;; sl[[3]], sl[[2]] ;; sl[[3]]]]]},
  NoneTrue[Flatten[UnitStep[Abs[Transpose[ud] . qs . ud] - $arraysProjectZero Transpose[Abs[ud]] . Abs[qs] . Abs[ud] -
                            $MinMachineNumber]], # == 1 &]];
(* modelQuadraticForm[lik, vars, allowAbsent, fixed] -- Chi2QuadraticForm on
   a model likelihood: an ERROR unless every rule is affine in the listed
   parameters (the others at their values: "Fixed" or 0) and the chi2 is
   quadratic on their image (no quadratic term left: a product of the
   image that is below 2^-46 of its absolute-value form, the rule of
   arraysProject for a linear change of coordinates, counts as zero; no
   remainder that depends on what varies); then c0, b and F are the value,
   the gradient and half the Hessian at 0. *)
modelQuadraticForm[lik_Association, vars_, allowAbsent_, fixedRaw_] := Module[
  {fn = "Chi2QuadraticForm", ma = lik["Arrays"], fixed, vs, mp, P, lp, ul, sub, rhs, d, m, R, k, z, t},
  fixed = Replace[fixedRaw, a_Association :> Normal[a]];
  vs = If[vars === Automatic,
    DeleteCases[ma["Variables"], Alternatives @@ (First /@ Cases[Flatten[{fixed}], _Rule | _RuleDelayed])], vars];
  mp = modelPrep[fn, lik, vs, fixed, allowAbsent];
  P = mp["P"]; rhs = Last /@ ma["ModelRules"];
  lp = Flatten[Position[mp["PArg"], p_ /; p > 0, {1}, Heads -> False]];
  If[lp =!= {},
    ul = Complement[Range[Length[P]], lp];
    sub = Dispatch[Thread[P[[ul]] -> mp["PVal"][[ul]]]];
    Scan[Function[i, With[{e = rhs[[i]] /. sub},
      If[!(PolynomialQ[e, P[[lp]]] && Max[0, Total /@ CoefficientRules[e, P[[lp]]][[All, 1]]] <= 1),
        Print["ERROR: Chi2QuadraticForm -- the chi2 is not a quadratic form in ", ToString[vs, InputForm],
              ": the rule for ", ToString[ma["ModelRules"][[i, 1]], InputForm], " of the model is not linear in ",
              ToString[P[[lp]], InputForm], " (the other parameters at their values)."];
        Abort[]]]], DeleteDuplicates[ma["XRule"]]]];
  d = modelFunctionData[fn, lik, vs, fixed, allowAbsent, 2];
  m = d["Model"]; R = m["R"]; k = Length[vs];
  Scan[Function[e,
    Print["ERROR: Chi2QuadraticForm -- the remainder of ", arraysBinName[R["Blocks"], e["Bin"]],
          If[e["Vars"] =!= {},
            " depends on " <> StringRiffle[e["Names"], ", "] <> " (coefficients underneath, through the rules), so " <>
              "the chi2 is not a quadratic form in " <> ToString[vs, InputForm],
            " is not a real number at this point: " <> ToString[Short[InputForm[e["Value"]], 3]]], "."];
    Abort[]], R["Rem"]];
  z = ConstantArray[0., k]; t = modelImage[m, k];
  Scan[Function[sl, If[!modelSlotLinearQ[R, sl, t],
      Print["ERROR: Chi2QuadraticForm -- the chi2 is not quadratic in ", ToString[vs, InputForm],
            ": ", arraysBinName[R["Blocks"], sl[[1]]], " has a quadratic term in them (with the ",
            "other variables at their values)."];
      Abort[]]], R["Slots"]];
  <|"Constant" -> modelRun[<|d, "Order" -> 0|>, z], "Linear" -> modelRun[<|d, "Order" -> 1|>, z],
    "Matrix" -> modelRun[d, z]/2, "Variables" -> vs|>];
(* modelAtPoint[fn, lik, point] -- EvalPullTable on a model likelihood: the
   point in the coordinates underneath (the rules at the parameters of the
   point; a symbol named twice takes its FIRST rule; symbols that are not
   variables are ignored, as by EvalPullTable): <|"Lik" -> the likelihood
   underneath, "Point" -> its point, with the parameters for prior rows|> *)
modelAtPoint[fn_String, lik_Association, pointRaw_] := Module[{pt, mp, ma, uv, xv, pass},
  pt = DeleteDuplicatesBy[Cases[Flatten[{pointRaw}], _Rule | _RuleDelayed], First];
  mp = modelPrep[fn, lik, {}, pt, True];
  ma = mp["Model"]; uv = modelUnderVars[ma["Under"]];
  xv = modelRuleValues[fn, ma, ma["XRule"], mp["PVal"]];
  pass = Map[uv[[#]] -> Lookup[mp["Fixed"], uv[[#]], 0.] &, ma["PCols"]];
  <|"Lik" -> mp["Under"],
    "Point" -> Join[
      (* the private symbol of the scale underneath at the value of the scale (the
         likelihood underneath is one with a symbolic scale: EvalPullTable takes the point there) *)
      If[modelScaleQ[ma], {ma["Under"]["ScaleSymbol"] -> modelScaleValue[fn, ma, mp["PVal"]]}, {}],
      Thread[uv[[ma["XCols"]]] -> xv], pass, Thread[mp["P"] -> mp["PVal"]], Normal[mp["Fixed"]]]|>];
(* modelAddPriors[lik, norm] -- AddPriors on a model likelihood: on
   parameters, SM input shifts and other symbols that are not
   coefficients, kept beside the arrays underneath *)
modelAddPriors[lik_Association, norm_List] := Module[{ma = lik["Arrays"], coef, stamped, dup, missing, arrays, pa, cpar},
  coef = Select[priorAllVars[First /@ norm], coordLikeQ];
  If[coef =!= {},
    Print["ERROR: AddPriors -- a prior on ", ToString[coef, InputForm], ": this likelihood is a function of the ",
          "parameters of a model (\"Model\"), whose rules give the coefficients. Put the prior on a parameter of ",
          "the model or on an SM input shift."];
    Abort[]];
  (* a combination may not hold a parameter of the model *)
  cpar = Select[First /@ norm, priorComboQ[#] && IntersectingQ[priorVars[#], ma["Parameters"]] &];
  If[cpar =!= {},
    Print["ERROR: AddPriors -- a prior on a combination that holds a parameter of the model: ", ToString[First[cpar], InputForm],
          ". A combination on a model likelihood may hold SM input shifts and other symbols that are not parameters."];
    Abort[]];
  stamped = Lookup[lik["Options"], "Priors", {}];
  dup = Select[Tally[First /@ Join[stamped, norm]], #[[2]] > 1 &];
  If[dup =!= {},
    Print["WARNING: AddPriors -- multiple priors on: ", First /@ dup, ". All terms are kept (chi^2 sums them)."]];
  missing = Select[priorAllVars[First /@ norm], !MemberQ[ma["Variables"], #] &];
  If[missing =!= {},
    Print["NOTE: AddPriors -- ", ToString[missing, InputForm], " are not variables of this likelihood; the prior is ",
          "their only constraint here (it acts after a merge with a likelihood that has them)."]];
  arrays = <|ma, "Priors" -> Join[ma["Priors"], norm], "Variables" -> Union[ma["Variables"], priorAllVars[First /@ norm]],
    "ID" -> CreateUUID["model-"]|>;
  pa = Lookup[lik, "PullArrays", Missing["NotBuilt"]];
  If[AssociationQ[pa], pa = <|pa, "Rows" -> Join[pa["Rows"], pullPriorRows[norm]]|>];
  LikelihoodObject @ <|lik,
    (* the written-out forms, when the likelihood has them *)
    "Chi2" -> With[{x = likChi2[lik]}, If[MissingQ[x], x, x + Total[((#[[1]] - #[[2, 1]])/#[[2, 2]])^2 & /@ norm]]],
    "PullTable" -> With[{x = Lookup[lik, "PullTable", Missing["NotBuilt"]]}, If[MissingQ[x], x, Join[x, priorPullRows[norm]]]],
    "Variables" -> arrays["Variables"], "Arrays" -> arrays,
    If[KeyExistsQ[lik, "PullArrays"], "PullArrays" -> pa, {}],
    "Options" -> <|Normal[lik["Options"]], "Priors" -> Join[stamped, norm]|>|>];
(* ---------------------------------------------------------------
   A HIGH SCALE THAT DEPENDS ON THE PARAMETERS: "HiScale" -> M, 2 M, M/2,
   or a free symbol that occurs in no rule (a parameter as well).

   Underneath is the likelihood of a symbolic scale (the slot arrays and
   the recipe) with the private scale symbol $modelScaleSymbol;
   ma["Scale"] is the expression as given, stamped as "HiScale" (the replay
   builds the slot arrays again with the private symbol). The parameters
   are the symbols of the right-hand sides and of the scale; the test point
   is the first candidate at which every rule is a real number and the
   scale a number of GeV in the range of the evolution data, and a
   parameter has no default value when, set to 0 there, a rule is not real
   or the scale leaves that range.

   At a point: when no listed variable enters the scale, the scale is a
   number, and the model at that number (modelAtScale: the arrays at the
   scale, scaleArraysAt) is one with a number for its scale, on which every
   function works as described above. Otherwise Chi2Function, Chi2Gradient and
   Chi2Hessian take the direct route (modelScaleFunctionData): the rules
   and the scale at the point, y = T(t) x on the slots, the slot arrays at
   y, and the chain rule with the scale term T' x dt/dp (T', T'' from the
   differentiated Chebyshev series). Chi2Slice needs the scale to be a
   number on the slice, Chi2QuadraticForm a scale that does not depend on
   the listed parameters; EvalPullTable takes the point at its own scale.
   --------------------------------------------------------------- *)
$modelScaleSymbol = Symbol["MaeliModelScale`L"];
(* a "HiScale" that can be an expression in the parameters: not a list, a
   rule, a string, an association, a boolean *)
modelScaleFormQ[h_] := NumericQ[h] || !MatchQ[h, _List | _Rule | _RuleDelayed | _String | _Association | True | False];
modelScaleQ[ma_] := modelArraysQ[ma] && KeyExistsQ[ma, "Scale"];
modelScaleLikQ[lik_] := modelLikQ[lik] && KeyExistsQ[lik["Arrays"], "Scale"];
(* the scale expression stamped on a model whose scale depends on its parameters, or None *)
modelScaleStamp[o_] := With[{h = Lookup[o, "HiScale", None]},
  If[modelStamp[o] =!= None && nativeStampQ[o] && !NumericQ[h], h, None]];
(* the parameters of the rules and of the scale, or an ERROR *)
modelScaleParameters[fn_String, rules_List, scale_] := Module[{sv = likelihoodVariables[scale], bad},
  modelParameters[fn, rules];
  bad = Select[sv, coordLikeQ[#] || MatchQ[#, SMP[_String]] &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- \"HiScale\" -> ", ToString[scale, InputForm], " contains ", ToString[bad, InputForm],
          ", named like a coefficient, a flavor parameter or an SM input shift: the high scale of a model is a number, ",
          "or an expression in the parameters of the model."];
    Abort[]];
  If[sv === {},
    Print["ERROR: ", fn, " -- \"HiScale\" -> ", ToString[scale, InputForm], " together with \"Model\" is neither a ",
          "number nor an expression in parameters of the model."];
    Abort[]];
  likelihoodVariables[{Last /@ rules, scale}]];
(* is a value of the scale a number of GeV in the range of the data? *)
modelScaleInRangeQ[v_] := accessorRealQ[v] && With[{r = scaleRange[]}, r[[1]] <= Re[N[v]] <= r[[2]]];
(* the test point: the first candidate at which every rule is a real number
   and the scale a number of GeV in the range of the evolution data. First the
   candidates of every model (all parameters scaled together); when none
   passes, the parameters of the scale are scaled apart from the others (a
   mass in GeV next to a coupling bounded by 1, e.g. s Sqrt[1 - s^2]), in a
   fixed order *)
modelScaleTestPoint[fn_String, rules_List, scale_, params_List, what_String] := Module[
  {rhs = Last /@ rules, cands = modelCandidates[Length[params]], hit, range = scaleRange[], okQ, inScale, base, mixed, fs, fo},
  okQ = With[{r = modelValues[Append[rhs, scale], params, #]}, modelRealQ[r] && modelScaleInRangeQ[Last[r]]] &;
  hit = SelectFirst[cands, okQ, None];
  If[hit =!= None, Return[hit, Module]];
  inScale = MemberQ[likelihoodVariables[{scale}], #] & /@ params;
  base = 0.37 + 0.11 Range[Length[params]]/(1 + Length[params]);
  mixed = Flatten[Table[If[fs === fo, Nothing, MapThread[If[#2, fs, fo] #1 &, {base, inScale}]],
    {fs, $modelTestScales}, {fo, $modelTestScales}], 1];
  hit = SelectFirst[mixed, okQ, None];
  If[hit =!= None, Return[hit, Module]];
  (* the rules alone (their own ERROR if they are real at no candidate) *)
  modelTestPoint[fn, rules, params, what];
  Print["ERROR: ", fn, " -- ", what, ": the high scale ", ToString[scale, InputForm], " is not a number of GeV between ",
        range[[1]], " and ", range[[2]], " (the range of the evolution data) at any of the test points of the parameters ",
        ToString[params, InputForm], " at which the rules are real numbers (each of order 0.4, times 1, 1000, 0.001, -1, ",
        "-1000, -0.001, 1e6 or -1e6, the parameters of the scale also apart from the others). Write the scale in GeV, ",
        "as an expression in the parameters of the model."];
  Abort[]];
(* the parameters without a default value: set to 0 alone at the test
   point, a rule is not a real number or the scale is outside the range *)
modelScaleNoDefault[rules_List, scale_, params_List, tp_List] := With[{rhs = Last /@ rules},
  Pick[params, Module[{k}, Table[With[{r = modelValues[Append[rhs, scale], params, ReplacePart[tp, k -> 0.]]},
      modelRealQ[r] && modelScaleInRangeQ[Last[r]]], {k, Length[params]}]], False]];
(* modelScaleSpec[fn, info, scale] -- the information of modelSpec with the
   scale: its parameters joined, the test point and the parameters without
   a default value decided with it, "Scale" *)
modelScaleSpec[fn_String, info_Association, scale_] := Module[{params, tp},
  params = modelScaleParameters[fn, info["Rules"], scale];
  tp = modelScaleTestPoint[fn, info["Rules"], scale, params, "\"Model\" with \"HiScale\" -> " <> ToString[scale, InputForm]];
  <|info, "Parameters" -> params, "TestPoint" -> tp, "NoDefault" -> modelScaleNoDefault[info["Rules"], scale, params, tp],
    "Scale" -> scale|>];
(* the value of the scale: a real number in the range of the data, else an
   ERROR that names the expression and the value; where = "at {...}" *)
modelScaleCheck[fn_String, ma_Association, v_, where_String] := (
  nativeNeed[fn];
  If[modelScaleInRangeQ[v], Re[N[v]],
    Print["ERROR: ", fn, " -- the high scale of the model, ", ToString[ma["Scale"], InputForm], ", is ",
          ToString[Short[InputForm[v], 3]], " ", where, ": it must be a real number of GeV between ", scaleRange[][[1]],
          " and ", scaleRange[][[2]], " (the range of the evolution data)."];
    Abort[]]);
modelScaleValue[fn_String, ma_Association, pv_List] :=
  modelScaleCheck[fn, ma, Quiet[N[ma["Scale"] /. Dispatch[Thread[ma["Parameters"] -> pv]]]],
    "at " <> arraysPointString[ma["Parameters"], pv]];
(* modelAtScale[fn, lik, v] -- the model at the number v for its scale: the
   arrays underneath at v (the pull rows of a replay too); a model
   likelihood with a number for its scale *)
modelAtScale[fn_String, lik_Association, v_] := Module[{ma = lik["Arrays"], sa, pa},
  sa = ma["Under"]; scaleDataCheck[fn, sa["Recipe"]];
  pa = Lookup[lik, "PullArrays", Missing["NotBuilt"]];
  If[AssociationQ[pa] && scaleArraysQ[pa["Source"]],
    scaleDataCheck[fn, pa["Source"]["Recipe"]];
    pa = <|pa, "Source" -> scaleArraysAt[fn, pa["Source"], v]|>];
  <|lik, "Arrays" -> <|KeyDrop[ma, "Scale"], "Under" -> scaleArraysAt[fn, sa, v]|>,
    If[KeyExistsQ[lik, "PullArrays"], "PullArrays" -> pa, {}]|>];
(* modelScaleRoute[fn, lik, listed, fixed, allowAbsent] -- <|"Lik" -> the
   model at the value of its scale|> when no listed variable enters the
   scale, else <|"Prep" -> modelPrep's result|> (the direct route) *)
modelScaleRoute[fn_String, lik_Association, listed_List, fixed_, allowAbsent_] := Module[
  {mp = modelPrep[fn, lik, listed, fixed, allowAbsent], ma = lik["Arrays"]},
  If[Intersection[Pick[mp["P"], Positive /@ mp["PArg"]], likelihoodVariables[ma["Scale"]]] =!= {},
    <|"Prep" -> mp|>,
    <|"Lik" -> modelAtScale[fn, lik, modelScaleValue[fn, ma, mp["PVal"]]]|>]];
(* Chi2Slice: the scale must be a number on the slice *)
modelScaleSliceLik[fn_String, lik_Association, spec_List, allowAbsent_] := Module[
  {ruleQ = MatchQ[#, _Rule | _RuleDelayed] &, lhs, rhs, mp, ma = lik["Arrays"], pv, v},
  lhs = If[ruleQ[#], First[#], #] & /@ spec; rhs = If[ruleQ[#], Last[#], #] & /@ spec;
  mp = modelPrep[fn, lik, lhs, {}, allowAbsent];
  pv = MapThread[If[#1 > 0, rhs[[#1]], 0] &, {mp["PArg"], mp["P"]}];
  v = Quiet[N[ma["Scale"] /. Dispatch[Thread[mp["P"] -> pv]]]];
  If[!NumericQ[v],
    Print["ERROR: ", fn, " -- the high scale of the model, ", ToString[ma["Scale"], InputForm], ", is not a number on ",
          "this slice: it is ", ToString[Short[InputForm[v], 3]], ". Give the parameters it depends on numbers on the ",
          "slice (", ToString[likelihoodVariables[ma["Scale"]], InputForm], "), or use Chi2Function, which takes the ",
          "scale term at each point."];
    Abort[]];
  modelAtScale[fn, lik, modelScaleCheck[fn, ma, v, "on this slice"]]];
(* Chi2QuadraticForm: the scale must not depend on the listed parameters *)
modelScaleQFLik[lik_Association, vars_, allowAbsent_, fixedRaw_] := Module[
  {fn = "Chi2QuadraticForm", ma = lik["Arrays"], fixed, vs, mp, lp},
  fixed = Replace[fixedRaw, a_Association :> Normal[a]];
  vs = If[vars === Automatic,
    DeleteCases[ma["Variables"], Alternatives @@ (First /@ Cases[Flatten[{fixed}], _Rule | _RuleDelayed])], vars];
  mp = modelPrep[fn, lik, vs, fixed, allowAbsent];
  lp = Intersection[Pick[mp["P"], Positive /@ mp["PArg"]], likelihoodVariables[ma["Scale"]]];
  If[lp =!= {},
    Print["ERROR: Chi2QuadraticForm -- the chi2 is not a quadratic form in ", ToString[vs, InputForm], ": the high ",
          "scale of the model, ", ToString[ma["Scale"], InputForm], ", depends on ", ToString[lp, InputForm],
          " (the running changes with it). Give ", If[Length[lp] === 1, "it", "them"], " in \"Fixed\"."];
    Abort[]];
  modelAtScale[fn, lik, modelScaleValue[fn, ma, mp["PVal"]]]];

(* modelScaleFunctionData[fn, lik, vars, mp, order] -- the data of the
   function of the direct route (a listed variable enters the scale). With
   the coordinates x of the slot arrays (XVars: the coefficients of the
   rules, the symbols that are not run), t = ln of the scale and the slot
   coordinates y = T(t) x on the slots and y = x on the finals:
     dy/dp = T dx/dp + T' x dt/dp       (slots),   dx/dp   (finals),
     d2y/dp_a dp_b = T d2x + T' (dx_a dt_b + dx_b dt_a) + T'' x dt_a dt_b + T' x d2t_ab,
   gradient = (dy/dp)^T g_y, Hessian = (dy/dp)^T H_y (dy/dp) + g_y . d2y,
   plus the priors. The derivatives of the rules and of the scale are
   taken with D once, here; T', T'' from the differentiated series. *)
modelScaleFunctionData[fn_String, lik_Association, vars_List, mp_Association, order_Integer] := Module[
  {ma = mp["Model"], sa, rec, yb, ny, xv, nx, P = mp["P"], nP, rhs, xcols, xrule, pcols, lp, varyK, constK, X0,
   fx = mp["Fixed"], vpos, sArg, passIdx, colIdx, jsel, f, fs, R, ph, sub, rhsPh, scPh, tpPh, chk, jac = None,
   hes = None, sjac = None, shes = None, priors, tm, a, b, i},
  (* (the locals cleared on every exit: a Table of derivatives of the rules kept lp, ph, rhsPh; localsCleared) *)
  localsCleared[{ma, sa, rec, yb, ny, xv, nx, P, nP, rhs, xcols, xrule, pcols, lp, varyK, constK, X0, fx, vpos, sArg, passIdx,
                 colIdx, jsel, f, fs, R, ph, sub, rhsPh, scPh, tpPh, chk, jac, hes, sjac, shes, priors, tm},
  sa = ma["Under"]; rec = sa["Recipe"]; scaleDataCheck[fn, rec];
  yb = sa["Slots"]; ny = Length[yb["Variables"]];
  xv = sa["XVars"]; nx = Length[xv]; nP = Length[P];
  xcols = ma["XCols"]; xrule = ma["XRule"]; pcols = ma["PCols"]; rhs = Last /@ ma["ModelRules"];
  lp = Flatten[Position[mp["PArg"], p_ /; p > 0, {1}, Heads -> False]];
  (* the rules that depend on a listed parameter (by position in XCols); the others once *)
  varyK = If[lp === {}, {}, Select[Range[Length[xcols]], !FreeQ[rhs[[xrule[[#]]]], Alternatives @@ P[[lp]]] &]];
  constK = Complement[Range[Length[xcols]], varyK];
  X0 = ConstantArray[0., nx];
  If[constK =!= {}, X0[[xcols[[constK]]]] = modelRuleValues[fn, ma, xrule[[constK]], mp["PVal"]]];
  (* the symbols that are not run: listed (their argument), fixed, or 0 *)
  vpos = AssociationThread[vars -> Range[Length[vars]]];
  sArg = Lookup[vpos, xv[[pcols]], 0];
  passIdx = Flatten[Position[sArg, p_ /; p > 0, {1}, Heads -> False]];
  Scan[If[sArg[[#]] === 0 && KeyExistsQ[fx, xv[[pcols[[#]]]]], X0[[pcols[[#]]]] = fx[xv[[pcols[[#]]]]]] &, Range[Length[pcols]]];
  (* the columns of the scale function that can be non-zero *)
  colIdx = sa["ColIdx"];
  jsel = With[{vary = AssociationThread[xcols[[varyK]] -> True]},
    Select[Range[Length[colIdx]], KeyExistsQ[vary, colIdx[[#]]] || X0[[colIdx[[#]]]] != 0 &]];
  f = If[jsel === {} || sa["SlotIdx"] === {}, None, scaleFn[fn, rec]];
  If[order > 0 && f === None && jsel =!= {} && sa["SlotIdx"] =!= {},
    scaleNoSeriesError[fn, StringRiffle[ToString[#, InputForm] & /@ Intersection[P[[lp]], likelihoodVariables[ma["Scale"]]], ", "] <>
      ", which " <> If[Length[Intersection[P[[lp]], likelihoodVariables[ma["Scale"]]]] === 1, "enters", "enter"] <>
      " the high scale " <> ToString[ma["Scale"], InputForm] <> " of the model,", rec]];
  fs = If[f === None, None, scaleSliced[f, jsel]];
  R = arraysRestrict[yb, Range[ny], ConstantArray[0., ny], {}, order, fn];
  (* the rules that vary and the scale as functions of the values of all parameters *)
  ph = modelPlaceholders[nP]; sub = Dispatch[Thread[P -> ph]];
  rhsPh = rhs[[xrule[[varyK]]]] /. sub; scPh = ma["Scale"] /. sub;
  tpPh = Dispatch[Thread[ph -> ma["TestPoint"]]];
  chk[d_, what_, name_] := With[{v = Flatten[{Quiet[N[d /. tpPh]]}]},
    If[!AllTrue[v, accessorRealQ],
      Print["ERROR: ", fn, " -- the ", what, " of ", name, " with respect to ", ToString[P[[lp]], InputForm],
            " cannot be formed: it is not a number at the test point ", arraysPointString[P, ma["TestPoint"]], " (",
            ToString[Short[InputForm[First[Select[v, !accessorRealQ[#] &]]], 3]], "). Chi2Function needs no derivative."];
      Abort[]]];
  If[order >= 1,
    If[varyK =!= {}, jac = Table[D[rhsPh[[i]], ph[[a]]], {i, Length[varyK]}, {a, lp}];
      Do[chk[jac[[i]], "derivative", "the rule for " <> ToString[ma["ModelRules"][[xrule[[varyK[[i]]]], 1]], InputForm]],
         {i, Length[varyK]}];
      jac = modelCouplingFunction[ph, jac]];
    sjac = Table[D[scPh, ph[[a]]], {a, lp}];
    chk[sjac, "derivative", "the high scale " <> ToString[ma["Scale"], InputForm]];
    sjac = Function @@ {ph, sjac}];
  If[order >= 2,
    If[varyK =!= {}, hes = Table[D[rhsPh[[i]], ph[[a]], ph[[b]]], {i, Length[varyK]}, {a, lp}, {b, lp}];
      Do[chk[hes[[i]], "second derivative", "the rule for " <> ToString[ma["ModelRules"][[xrule[[varyK[[i]]]], 1]], InputForm]],
         {i, Length[varyK]}];
      hes = modelCouplingFunction[ph, hes]];
    shes = Table[D[scPh, ph[[a]], ph[[b]]], {a, lp}, {b, lp}];
    chk[shes, "second derivative", "the high scale " <> ToString[ma["Scale"], InputForm]];
    shes = Function @@ {ph, shes}];
  (* priors: {position of the symbol in vars or 0, its value when not listed, mu, sigma} *)
  priors = Map[{Lookup[vpos, Key[#[[1]]], 0],
      With[{k = First[FirstPosition[P, #[[1]], {0}, {1}]]}, If[k > 0, mp["PVal"][[k]], Lookup[fx, Key[#[[1]]], 0.]]],
      N[#[[2, 1]]], N[#[[2, 2]]]} &, Select[ma["Priors"], !priorComboQ[First[#]] &]];
  <|"Fn" -> fn, "K" -> Length[vars], "Order" -> order,
    "ModelScale" -> <|"R" -> arraysSeal[R], "NY" -> ny, "NX" -> nx, "X0" -> Developer`ToPackedArray[N[X0]],
      "VaryPos" -> xcols[[varyK]], "PassPos" -> pcols[[passIdx]], "PassArg" -> sArg[[passIdx]],
      "RuleF" -> modelCouplingFunction[ph, rhsPh], "Jac" -> jac, "Hes" -> hes,
      "ScaleF" -> (Function @@ {ph, scPh}), "SJac" -> sjac, "SHes" -> shes,
      "PVal" -> Developer`ToPackedArray[N[mp["PVal"]]], "PPos" -> lp, "PArg" -> mp["PArg"][[lp]],
      "F" -> fs, "F1" -> If[order >= 1 && fs =!= None, fs["D", 1], None], "F2" -> If[order >= 2 && fs =!= None, fs["D", 2], None],
      "ColX" -> colIdx[[jsel]], "SlotIdx" -> sa["SlotIdx"], "FinalIdx" -> sa["FinalIdx"], "FinalX" -> sa["FinalX"],
      "Targets" -> (scaleSeal /@ rec["Pairs"][[All, 1]]), "Lo" -> N[rec["Pairs"][[All, 2]]],
      "MapJ" -> rec["Map"][[All, jsel]], "Loop" -> rec["RGLoopOrder"], "Range" -> scaleRange[],
      "ScaleName" -> ToString[ma["Scale"], InputForm],
      (* (None without coordinates: data that depend on no coefficient) *)
      "Reuse" -> If[ny === 0, None, modelScaleReuse[Hash[{ma["ID"], vars, Normal[fx]}, "SHA256"], rhsPh, ph[[lp]], lp,
        Select[Range[Length[lp]], !FreeQ[scPh, ph[[lp[[#]]]]] &], Length[vars]]],
      "RuleNames" -> (ToString[#, InputForm] & /@ ma["ModelRules"][[xrule[[varyK]], 1]]),
      "ParNames" -> (ToString[#, InputForm] & /@ P), "VarNames" -> (ToString[#, InputForm] & /@ vars),
      "Priors" -> priors, "PriorsCombo" -> modelComboPriors[ma["Priors"], vpos, Association[fx], Length[vars]]|>|>]];
(* modelScaleRows[fn, m, mu] -- the running matrix T at the number mu: slots x columns *)
modelScaleRows[fn_String, m_Association, mu_] := If[m["F"] === None,
  scaleExactRows[fn, Transpose[{scaleUnseal /@ m["Targets"], m["Lo"]}], m["MapJ"], m["Loop"], mu],
  With[{t = m["F"][mu], eq = scaleEqualPairs[m["Lo"], mu]},
    If[!MatrixQ[t, NumberQ], Print["ERROR: ", fn, " -- the running to the scale ", mu, " GeV failed."]; Abort[]];
    If[eq === {}, t,
      ReplacePart[t, Thread[eq -> scaleExactRows[fn, Transpose[{scaleUnseal /@ m["Targets"][[eq]], m["Lo"][[eq]]}],
                                                  m["MapJ"], m["Loop"], mu]]]]]];

(* The reuse of the running in a figure. DeltaChi2Plot traces a region with thousands of values of the chi2 at a few
   hundred values of the scale. When every rule is a polynomial in the one other listed parameter q, the slot
   coordinates at a given scale are y = Y.{1, q, q^2, ...} with a matrix of numbers Y (slots x powers): the rules, with
   their SM couplings, and the running are evaluated once per value of the scale, and a point costs a product with a
   few columns and the chi2 of the data. Y is kept and not the running matrix, which is about 40 times larger for a
   model of 200 rules.
   $modelScaleMemo holds these matrices while DeltaChi2Plot traces its regions (a Block there); None: every value on its
   own (modelScaleRun). modelScaleReuse[id, rules, plist, lp, inScale, k]: the data of a function for it, <|"ID" (the
   likelihood, its variables and fixed values), "Scale", "Q" (the positions among all parameters of the listed ones in
   the scale and of q; {} when the rules have no other listed parameter)|>, or None when it does not apply: every listed
   variable enters the scale, the rules have two or more other listed parameters, or a rule is not a polynomial in q *)
$modelScaleMemo = None;
$modelScaleMemoMax = 3.*^8;                 (* bytes; above it the matrices are dropped, and made again when needed *)
$modelScaleQ = Symbol["MaeliModelArg`q"];   (* q in the rules evaluated at a scale *)
modelScaleReuse[id_, rules_List, plist_List, lp_List, inScale_List, k_Integer] := With[
  {q = Select[Complement[Range[Length[lp]], inScale], !FreeQ[rules, plist[[#]]] &]},
  If[k > Length[inScale] && (q === {} || Length[q] === 1 && AllTrue[rules, PolynomialQ[#, plist[[q]]] &]),
    <|"ID" -> id, "Scale" -> lp[[inScale]], "Q" -> lp[[q]]|>, None]];
(* modelScaleMatrix[fn, m, pv] -- Y at the values pv of all parameters, from the memo or made and kept there (called in a
   figure, for a function with the data of modelScaleReuse); None at a scale outside the range of the data or where a
   coefficient of a rule is not a real number (the single value then decides, with its ERRORs) *)
modelScaleMatrix[fn_String, m_Association, pv_List] := Module[{ru = m["Reuse"], key, hit, mu, cl, xq, y = None},
  key = {ru["ID"], pv[[ru["Scale"]]]};
  hit = Lookup[$modelScaleMemo, Key[key], $Failed];
  If[hit =!= $Failed, Return[hit, Module]];
  mu = Quiet[N[m["ScaleF"] @@ pv]];
  (* the coefficients of the powers of q in the rules at this scale *)
  cl = If[m["VaryPos"] === {}, {},
    Quiet[CoefficientList[#, $modelScaleQ] & /@ N[m["RuleF"] @@ ReplacePart[Normal[pv], Thread[ru["Q"] -> $modelScaleQ]]]]];
  If[accessorRealQ[mu] && m["Range"][[1]] <= Re[mu] <= m["Range"][[2]] &&
      accessorRealQ1[Developer`ToPackedArray[N[Flatten[cl]]]],
    (* the coordinates x of the slot arrays, one column per power of q; the listed symbols that are not run are added
       at each point *)
    xq = ConstantArray[0., {m["NX"], Max[1, Length /@ cl]}];
    xq[[All, 1]] = m["X0"];
    If[cl =!= {}, xq[[m["VaryPos"]]] =
      Developer`ToPackedArray[N[PadRight[Re[cl], {Length[cl], Last[Dimensions[xq]]}]]]];
    y = ConstantArray[0., {m["NY"], Last[Dimensions[xq]]}];
    If[m["SlotIdx"] =!= {} && m["ColX"] =!= {}, y[[m["SlotIdx"]]] = modelScaleRows[fn, m, Re[mu]] . xq[[m["ColX"]]]];
    If[m["FinalIdx"] =!= {}, y[[m["FinalIdx"]]] = xq[[m["FinalX"]]]]];
  If[Lookup[$modelScaleMemo, "Bytes", 0] > $modelScaleMemoMax, $modelScaleMemo = <||>];
  $modelScaleMemo["Bytes"] = Lookup[$modelScaleMemo, "Bytes", 0] + ByteCount[y];
  $modelScaleMemo[key] = y];
(* modelScaleRun[d, l] -- a call of such a function *)
modelScaleRun[d_Association, l_List] := Module[
  {m = d["ModelScale"], fn = d["Fn"], k = d["K"], order = d["Order"], x, pv, xr, mu, xx, xj = {}, rj = None, y, ym, pt,
   pr, prv, b, nx, dX, ds, dt, j, t1 = None, t1x = {}, gy, hy, res, d2X, d2s, d2t, gs, w, pc},
  x = N[l];
  If[!VectorQ[x, accessorRealQ],
    Print["ERROR: ", fn, " -- the values must be real, finite numbers; got ", ToString[Short[InputForm[l], 3]], "."];
    Abort[]];
  x = Re[x];
  pv = m["PVal"]; If[m["PPos"] =!= {}, pv[[m["PPos"]]] = x[[m["PArg"]]]];
  ym = If[$modelScaleMemo =!= None && order <= 0 && m["Reuse"] =!= None, modelScaleMatrix[fn, m, pv], None];
  If[ym =!= None,
    (* in a figure: the running and the rules of this scale from the memo; the symbols that are not run added *)
    y = ym . If[m["Reuse"]["Q"] === {}, {1.}, Join[{1.}, First[pv[[m["Reuse"]["Q"]]]]^Range[Last[Dimensions[ym]] - 1]]];
    If[m["PassPos"] =!= {},
      xx = ConstantArray[0., m["NX"]]; xx[[m["PassPos"]]] = x[[m["PassArg"]]];
      y[[m["FinalIdx"]]] += xx[[m["FinalX"]]]],
    xr = If[m["VaryPos"] === {}, {}, Quiet[N[m["RuleF"] @@ pv]]];
    If[!modelRealQ[xr],
      b = First[Flatten[Position[xr, z_ /; !accessorRealQ[z], {1}, Heads -> False]]];
      Print["ERROR: ", fn, " -- the rule for ", m["RuleNames"][[b]], " of the model is not a real, finite number at ",
            arraysPointString[m["ParNames"], pv], ": ", ToString[Short[InputForm[xr[[b]]], 3]], "."];
      Abort[]];
    mu = Quiet[N[m["ScaleF"] @@ pv]];
    If[!(accessorRealQ[mu] && m["Range"][[1]] <= Re[mu] <= m["Range"][[2]]),
      Print["ERROR: ", fn, " -- the high scale of the model, ", m["ScaleName"], ", is ", ToString[Short[InputForm[mu], 3]],
            " at ", arraysPointString[m["ParNames"], pv], ": it must be a real number of GeV between ", m["Range"][[1]],
            " and ", m["Range"][[2]], " (the range of the evolution data)."];
      Abort[]];
    mu = Re[mu];
    xx = m["X0"]; If[m["VaryPos"] =!= {}, xx[[m["VaryPos"]]] = Re[xr]];
    If[m["PassPos"] =!= {}, xx[[m["PassPos"]]] = x[[m["PassArg"]]]];
    y = ConstantArray[0., m["NY"]];
    If[m["SlotIdx"] =!= {} && m["ColX"] =!= {},
      xj = xx[[m["ColX"]]];
      rj = modelScaleRows[fn, m, mu];
      y[[m["SlotIdx"]]] = rj . xj];
    If[m["FinalIdx"] =!= {}, y[[m["FinalIdx"]]] = xx[[m["FinalX"]]]]];
  If[order === -1, Return[<|"R" -> If[Length[m["R"]["R0"]] === 0, {}, arraysPoint[m["R"], Developer`ToPackedArray[N[y]], -1, fn]],
                            "V" -> N[y]|>, Module]];
  pt = arraysPoint[m["R"], Developer`ToPackedArray[N[y]], order, fn];
  accessorRealCheck[fn, m["R"], order, pt, m["VarNames"], x];
  pr = m["Priors"]; prv = (If[#[[1]] > 0, x[[#[[1]]]], #[[2]]]) & /@ pr;
  pc = Lookup[m, "PriorsCombo", {}];
  If[order === 0,
    Return[With[{c2 = pt["Chi2"] + Total[MapThread[((#1 - #2[[3]])/#2[[4]])^2 &, {prv, pr}]] +
                      If[pc === {}, 0, modelComboValue[pc, x]]},
      If[accessorRealQ1[c2], Re[c2], accessorRealResult[fn, m["R"], "chi2", arraysPointString[m["VarNames"], x], c2]]], Module]];
  (* dx/dv (XVars x listed variables) and dt/dv *)
  nx = m["NX"]; dX = ConstantArray[0., {nx, k}];
  If[m["VaryPos"] =!= {},
    With[{jv = Quiet[N[m["Jac"] @@ pv]]},
      If[!MatrixQ[jv, accessorRealQ],
        Print["ERROR: ", fn, " -- the derivative of a rule of the model is not a real, finite number at ",
              arraysPointString[m["ParNames"], pv], "."]; Abort[]];
      dX[[m["VaryPos"], m["PArg"]]] = Re[jv]]];
  MapThread[(dX[[#1, #2]] = 1.) &, {m["PassPos"], m["PassArg"]}];
  ds = Quiet[N[m["SJac"] @@ pv]];
  If[!VectorQ[ds, accessorRealQ],
    Print["ERROR: ", fn, " -- the derivative of the high scale ", m["ScaleName"], " is not a real, finite number at ",
          arraysPointString[m["ParNames"], pv], "."]; Abort[]];
  ds = Re[ds]; dt = ConstantArray[0., k]; dt[[m["PArg"]]] = ds/mu;
  (* J = dy/dv *)
  j = ConstantArray[0., {m["NY"], k}];
  If[rj =!= None,
    t1 = m["F1"][mu];
    If[!MatrixQ[t1, NumberQ], Print["ERROR: ", fn, " -- the derivative of the running at the scale ", mu, " GeV failed."]; Abort[]];
    t1x = t1 . xj;
    j[[m["SlotIdx"]]] = rj . dX[[m["ColX"]]] + Outer[Times, t1x, dt]];
  If[m["FinalIdx"] =!= {}, j[[m["FinalIdx"]]] = dX[[m["FinalX"]]]];
  (* data without coordinates: zero data parts *)
  gy = If[m["NY"] === 0, {}, Total[Values[pt["Gradient"]]]];
  res = If[order === 1,
    res = If[m["NY"] === 0, ConstantArray[0., k], Transpose[j] . gy];
    MapThread[If[#2[[1]] > 0, res[[#2[[1]]]] += 2 (#1 - #2[[3]])/#2[[4]]^2] &, {prv, pr}];
    If[pc =!= {}, res += modelComboGradient[pc, x]];
    res,
    hy = If[m["NY"] === 0, {}, With[{hm = Total[Values[pt["Hessian"]]]}, (hm + Transpose[hm])/2]];
    res = If[m["NY"] === 0, ConstantArray[0., {k, k}], Transpose[j] . hy . j];
    (* g_y . d2y/dv dv *)
    d2X = ConstantArray[0., {nx, k, k}];
    If[m["VaryPos"] =!= {},
      With[{hv = Quiet[N[m["Hes"] @@ pv]]},
        If[!ArrayQ[hv, 3, accessorRealQ],
          Print["ERROR: ", fn, " -- the second derivative of a rule of the model is not a real, finite number at ",
                arraysPointString[m["ParNames"], pv], "."]; Abort[]];
        d2X[[m["VaryPos"], m["PArg"], m["PArg"]]] = Re[hv]]];
    d2s = Quiet[N[m["SHes"] @@ pv]];
    If[!MatrixQ[d2s, accessorRealQ],
      Print["ERROR: ", fn, " -- the second derivative of the high scale ", m["ScaleName"], " is not a real, finite number at ",
            arraysPointString[m["ParNames"], pv], "."]; Abort[]];
    d2t = ConstantArray[0., {k, k}];
    d2t[[m["PArg"], m["PArg"]]] = Re[d2s]/mu - Outer[Times, ds, ds]/mu^2;
    If[rj =!= None && m["NY"] > 0,
      gs = gy[[m["SlotIdx"]]];
      w = gs . rj;                                                 (* over the columns *)
      res += w . d2X[[m["ColX"]]];
      With[{a = (gs . t1) . dX[[m["ColX"]]]},                       (* T' (dx_a dt_b + dx_b dt_a) *)
        res += Outer[Times, a, dt] + Outer[Times, dt, a]];
      res += (gs . (m["F2"][mu] . xj)) Outer[Times, dt, dt] + (gs . t1x) d2t];
    If[m["FinalIdx"] =!= {}, res += gy[[m["FinalIdx"]]] . d2X[[m["FinalX"]]]];
    Scan[If[#[[1]] > 0, res[[#[[1]], #[[1]]]] += 2/#[[4]]^2] &, pr];
    If[pc =!= {}, res += modelComboHessian[pc]];
    (res + Transpose[res])/2];
  If[accessorRealQ1[res], Re[res],
    accessorRealResult[fn, m["R"], {"chi2", "gradient", "Hessian"}[[order + 1]], arraysPointString[m["VarNames"], x], res]]];

(* buildShiftInputs: everything about the shifts that does not depend on
   the coordinates of the likelihood. Returns
     <|"ObsNames"    -> the observable names of datasetDef (deduplicated),
       "RawShifts"   -> obs -> raw shift list (order and truncation
                        resolved), or the override value as given,
       "Overridden"  -> the overridden observables,
       "Running"     -> True when rgeFunc and hiScale are both given, or
                        hiScale and the native specification,
       "Native"      -> True when Maeli runs itself (then "RGECache" holds
                        rows coordinate -> number and "PairsByScale" the
                        coefficients of each low scale; shiftRules),
       "RGECache"    -> {wc, loScale} -> rgeFunc output (<||> when off),
       "RuleByScale" -> loScale -> substitution rules (<||> when off, and
                        natively: shiftRules writes them when needed),
       "KFactors"    -> obs -> K-factor vector (<||> when the lift is off;
                        None for an observable that takes its "Lifted"
                        table, liftedShiftEntry)|>
   The overrides are read here (overrideAssociation, one lookup per
   overridden observable) and rgeFunc is called once per distinct
   (wc, loScale) pair. HoldAll (it holds parallelInit). *)
SetAttributes[buildShiftInputs, HoldAll];

(* liftedShiftEntry[obs, entry] -- the "Lifted" shift table of an observable
   (buildShiftInputs, under the K-factor lift with "Best"), checked: it must
   hold the orders of the default table ("LO", and "NLO" where the default
   has it), each with "Linear" and "Quadratic" lists of NBins entries; else
   an ERROR naming the observable. *)
liftedShiftEntry[obs_String, entry_Association] := Module[
  {lf = entry["Lifted"], nb = ObsRegistry[obs]["NBins"], orders, why = None},
  orders = Sort[DeleteCases[Keys[entry], "Lifted"]];
  Which[
    !AssociationQ[lf], why = "it is not an association",
    Sort[Keys[lf]] =!= orders,
      why = "its orders are " <> ToString[Sort[Keys[lf]], InputForm] <> ", those of the default table " <>
            ToString[orders, InputForm],
    True, Scan[Function[o, If[why === None, Which[
      !AssociationQ[lf[o]] || !SubsetQ[Keys[lf[o]], {"Linear", "Quadratic"}],
        why = "its order " <> o <> " has no \"Linear\" and \"Quadratic\" parts",
      !(ListQ[lf[o]["Linear"]] && Length[lf[o]["Linear"]] === nb && ListQ[lf[o]["Quadratic"]] &&
        Length[lf[o]["Quadratic"]] === nb),
        why = "a part of its order " <> o <> " is not a list of " <> ToString[nb] <> " entries (the bins)"]]], orders]];
  If[why =!= None,
    Print["ERROR: BuildLikelihood -- the \"Lifted\" shift table of ", obs, " (used under \"BSMKFactorLift\" -> True ",
          "with \"SMPredictions\" -> \"Best\") is malformed: ", why, ". It must hold the orders of the default table, ",
          "each with \"Linear\" and \"Quadratic\" lists of ", nb, " entries."];
    Abort[]];
  lf];

(* numberOnceValuedQ[g] -- is g a number once its parameter atoms are given
   values? Tried at five points (fixed, distinct values of order 0.4, the
   same with the other sign, both times 0.001, and all atoms at 0): one
   finite number is enough, so that an expression with a pole or with a
   restricted domain (ConditionalExpression[a, Abs[a] < 1/3], or a < 0)
   passes. "A number" is what N turns into one: a function with the
   attribute NumericFunction and no definition is not. Of the symbols in
   System`, only the formal ones (\[FormalA], ...) count as atoms:
   Indeterminate, Infinity, Null, Undefined are not given values and stay
   what they are. *)
numberOnceValuedQ[g_] := With[
  {at = Select[likelihoodVariables[g], With[{h = If[AtomQ[#], #, Head[#]]},
     Context[h] =!= "System`" || formalSymbolQ[h]] &]},
  AnyTrue[{1., -1., 0.001, -0.001, 0.}, Function[sc,
    NumberQ[Quiet[N[g /. Thread[at -> sc (0.37 + 0.11 Range[Length[at]]/(1 + Length[at]))]]]]]]];
(* a formal symbol of the system (\[FormalA], \[FormalCapitalX], \[FormalAlpha], ...) *)
formalSymbolQ[h_Symbol] := With[{n = SymbolName[h]},
  StringLength[n] === 1 && 16^^F800 <= First[ToCharacterCode[n]] <= 16^^F8FF];
formalSymbolQ[_] := False;

(* rgeOutputQ[g] -- is g a usable output of the running function? It must
   be a number once its parameter atoms are given values
   (numberOnceValuedQ). That excludes Null, $Aborted, $Failed,
   Indeterminate, Infinity and a call that came back unevaluated -- a
   function that is not defined in this session (a likelihood imported
   into a new one, a typo in its name) or has no definition for this
   coefficient: accepted, the call itself would end up in the likelihood.
   Polynomials of any degree and other functions of the coefficients are
   usable. *)
rgeOutputQ[g_] := g =!= Null && FreeQ[g, $Aborted | $Failed] && numberOnceValuedQ[g];

buildShiftInputs[datasetDef_, rgeFunc_, hiScale_, overrides_, truncation_,
                 parallel_, parallelInit_, pertOrder_, smPredictions_,
                 bsmKFactorLift_, nativeArg_ : None] :=
 Module[{native = nativeArg, obsNames, perObsRaw, allPairs, uniquePairs, rgeCache,
         scalesAll, ruleByScale, kProgress = 0, nPairs,
         t0, evolved, uniqueWCs, uniqueHeads, droppedWCs,
         failedWC = None, evolvedOne, kFactorCache, liftedObs,
         ov, overridden, callRGE, k},

  obsNames = DeleteDuplicates[Flatten[#["Observables"] & /@ datasetDef]];

  (* Overrides are final: looked up by name and never RG-evolved,
     K-lifted or truncated, whatever their shape (scalar or per-bin
     list). `overridden` gates the RGE and K-lift steps below. *)
  ov = overrideAssociation[overrides];
  overridden = Select[obsNames, KeyExistsQ[ov, #] &];

  (* The K-factor lift of a normalized distribution: an
     observable whose shift table has the key "Lifted" (the shift of the
     absolute bins lifted bin by bin, then normalized: its builder) takes
     that table under "BSMKFactorLift" -> True with "SMPredictions" ->
     "Best", and is not lifted again (K = None). Under "OrderMatched" the
     lift is the identity and the default table is used. *)
  liftedObs = If[TrueQ[bsmKFactorLift] && smPredictions === "Best",
    Select[obsNames, !KeyExistsQ[ov, #] && With[{e = ObsRegistry[#]["BSMShift"]},
      AssociationQ[e] && KeyExistsQ[e, "Lifted"]] &], {}];
  kFactorCache = If[TrueQ[bsmKFactorLift],
    AssociationMap[If[MemberQ[liftedObs, #], None, getBSMKFactorVec[#, pertOrder, smPredictions]] &, obsNames],
    <||>];

  (* Per-observable raw shift lists (already truncated; overrides applied;
     NO RGE yet). Returns either the raw list or the user's override
     value, which later steps pass through unchanged. *)
  perObsRaw = AssociationMap[
    Module[{entry, orderEntry},
      If[KeyExistsQ[ov, #], Return[ov[#], Module]];
      entry = ObsRegistry[#]["BSMShift"];
      If[MemberQ[liftedObs, #], entry = liftedShiftEntry[#, entry]];
      (* Resolve LO/NLO sub-key with silent fallback to LO if NLO is
         missing. An entry without these sub-keys (its polynomials at the
         top level) is used as it is. *)
      orderEntry = Which[
        pertOrder === "NLO" && KeyExistsQ[entry, "NLO"], entry["NLO"],
        KeyExistsQ[entry, "LO"],                          entry["LO"],
        True,                                              entry];
      Switch[truncation,
        "Linear",    orderEntry["Linear"],
        "Quadratic", orderEntry["Linear"] + orderEntry["Quadratic"],
        _, orderEntry["Linear"]]] &,
    obsNames];

  With[{hid = hiddenCoefficients[Values[perObsRaw]]},
    If[hid =!= {},
      Print["ERROR: BuildLikelihood -- ", ToString[hid, InputForm], " occur", If[Length[hid] === 1, "s", ""],
            " only inside the head of an expression of a prediction (the data of an interpolating function, ",
            "f[c][x]): a coefficient there is neither run nor a coordinate. Write the prediction as a function ",
            "of the coefficient."];
      Abort[]]];

  (* No RGE requested -- nothing to run. *)
  If[(rgeFunc === None && !AssociationQ[native]) || hiScale === None,
    Return[<|"ObsNames" -> obsNames, "RawShifts" -> perObsRaw,
             "Overridden" -> overridden, "Running" -> False,
             "RGECache" -> <||>, "RuleByScale" -> <||>,
             "KFactors" -> kFactorCache|>]];

  (* Walk every bin of every observable and collect (wc, scale) pairs.
     Only WC-shaped atoms (Symbol or Symbol[Integer...]) are sent to
     rgeFunc; anything else stays untouched in the polynomial. The atoms
     are collected at every depth (likelihoodVariables): Variables takes
     Exp[CHWB] as a whole, so a coefficient that occurs only inside such a
     function would not be run. *)
  allPairs = Flatten[
    Map[
      Function[obs,
        Module[{shifts = perObsRaw[obs],
                scales = overrideOrDefault[{obs, "Scale"},
                           ObsRegistry[obs]["Scale"]],
                nBins  = ObsRegistry[obs]["NBins"], i},
          If[MemberQ[overridden, obs] || !ListQ[shifts] ||
             Length[shifts] =!= nBins, Return[{}, Module]];
          Flatten[
            Table[{#, scales[[i]]} & /@ Select[likelihoodVariables[shifts[[i]]], isWCQ],
                  {i, nBins}],
            1]]],
      obsNames],
    1];
  uniquePairs = DeleteDuplicates[allPairs];
  nPairs = Length[uniquePairs];

  (* Defensive: anything that survived Variables but isn't a WC --
     shouldn't happen with the predictions that ship. Warn if it does. *)
  droppedWCs = DeleteDuplicates @ Flatten @ Map[
    Function[obs,
      Module[{shifts = perObsRaw[obs], nBins = ObsRegistry[obs]["NBins"], i},
        If[MemberQ[overridden, obs] || !ListQ[shifts] ||
           Length[shifts] =!= nBins, {},
          Flatten[Table[
            Select[likelihoodVariables[shifts[[i]]], !isWCQ[#] &],
            {i, nBins}]]]]],
    obsNames];
  If[Length[droppedWCs] > 0,
    Print["  WARNING: ", Length[droppedWCs],
          " symbol(s) in the predictions are not Wilson coefficients; they are ",
          "not passed to \"RGEFunc\" and stay as they are: ", Take[droppedWCs, UpTo[10]]]];

  (* native running: one call for all pairs *)
  If[rgeFunc === None && AssociationQ[native],
    Return[<|"ObsNames" -> obsNames, "RawShifts" -> perObsRaw,
             "Overridden" -> overridden, "Running" -> True, "Native" -> True,
             nativeShiftRows["BuildLikelihood", uniquePairs, hiScale, native],
             "RuleByScale" -> <||>,
             "KFactors" -> kFactorCache|>]];

  maeliStep["running the coefficients (RGEFunc" <> If[parallel, ", parallel", ""] <> ") \[Ellipsis]"];

  rgeCache = <||>;
  t0 = AbsoluteTime[];

  (* Helper (serial path): call rgeFunc; a result that is not usable
     (rgeOutputQ: Null, $Aborted, $Failed, a call that came back
     unevaluated) is a hard failure, reported with the WC and its scale. *)
  callRGE[wc_, lo_] := Module[{result},
    result = Quiet[rgeFunc[wc, lo, hiScale], {FrontEndObject::notavail}];
    If[!rgeOutputQ[result],
      failedWC = {wc, lo, result};
      Throw["rgeFailure"]];
    result];

  Catch[
    If[parallel,
      (* --- Parallel path ---
         Launch kernels if none are running; run user-supplied
         ParallelInit on each worker (Needs[...] for packages, etc.);
         distribute rgeFunc and hiScale so worker kernels can call
         them. The user is responsible for parallel-safety of rgeFunc
         and for putting any required setup into ParallelInit. *)
      If[Length[Kernels[]] === 0,
        maeliStep["launching parallel kernels \[Ellipsis]"];
        LaunchKernels[]];
      Module[{initBody = parallelInit /. Hold[x_] :> Hold[x]},
        If[initBody =!= Hold[Null] && initBody =!= HoldComplete[Null],
          maeliStep["running ParallelInit \[Ellipsis]"];
          (* Always silence Print output on each kernel during init
             (package load banners etc.); Message[]s still come through
             so real load failures surface. *)
          ParallelEvaluate[Block[{$Output = {}}, ReleaseHold[initBody]]]]];
      DistributeDefinitions[rgeFunc, hiScale];
      (* The calls run on the worker kernels; whether one failed is decided
         HERE, on the main kernel, from what they returned (on the workers
         the setting of failedWC and the Throw would be lost, a failing
         rgeFunc would go unnoticed and $Aborted would end up in the chi^2
         as if it were a coefficient). *)
      evolved = With[{f = rgeFunc, hi = hiScale},
        ParallelMap[Quiet[f[#[[1]], #[[2]], hi], {FrontEndObject::notavail}] &, uniquePairs]];
      If[!ListQ[evolved] || Length[evolved] =!= nPairs,
        failedWC = {"(the parallel evaluation as a whole)", "?", evolved}; Throw["rgeFailure"]];
      With[{bad = FirstPosition[evolved, _?(!rgeOutputQ[#] &), None, {1}, Heads -> False]},
        If[bad =!= None,
          failedWC = Append[uniquePairs[[First[bad]]], evolved[[First[bad]]]]; Throw["rgeFailure"]]];
      rgeCache = AssociationThread[uniquePairs -> evolved];,

      (* --- Serial path with Monitor (live progress in notebook). --- *)
      Quiet[
        Monitor[
          Do[
            kProgress = k;
            rgeCache[uniquePairs[[k]]] =
              callRGE[uniquePairs[[k, 1]], uniquePairs[[k, 2]]],
            {k, nPairs}],
          Row[{"  RGE: ", kProgress, " / ", nPairs,
               " (", Round[100. kProgress / Max[1, nPairs]], "%)"}]],
        {FrontEndObject::notavail}]
    ]];

  If[failedWC =!= None,
    Print["ERROR: rgeFunc failed for WC ", failedWC[[1]],
          "  at scale ", failedWC[[2]], " GeV: it returned ",
          ToString[Short[InputForm[failedWC[[3]]], 2]],
          ", which is not a number when its coefficients are given values.",
          "  Make sure the function given as \"RGEFunc\" is defined in this session, accepts this",
          " Wilson coefficient and returns an expression in the coefficients",
          " (not Null/$Aborted/$Failed, and not the call itself, unevaluated)."];
    Abort[]];


  (* Per-scale substitution rule: for each unique low scale, the rule
     replaces all WCs that ever appear at that scale with their cached
     evolved expressions. *)
  scalesAll = DeleteDuplicates[uniquePairs[[All, 2]]];
  ruleByScale = AssociationMap[
    Function[lo,
      Module[{varsAtLo = DeleteDuplicates[
        Cases[uniquePairs, {v_, lo} :> v]]},
        Thread[varsAtLo -> (rgeCache[{#, lo}] & /@ varsAtLo)]]],
    scalesAll];

  (* The K-factor vectors (empty when the lift is off): kFactorCache, above. *)
  <|"ObsNames" -> obsNames, "RawShifts" -> perObsRaw,
    "Overridden" -> overridden, "Running" -> True,
    "RGECache" -> rgeCache, "RuleByScale" -> ruleByScale,
    "KFactors" -> kFactorCache|>
];

(* ============================================================
   withBuildEnvironment[fn, getOpt, body] -- evaluate body under the
   dynamic settings of a build, taken from its options through
   getOpt[name, default] (the stamped options of a likelihood, for a
   replay): data overrides, error scales, Asimov key, EWPO SM set,
   parametric SM. The replay must use the parametric mode the chi^2 was
   built with, or stop: an invalid stamped mode or missing
   tables are an ERROR.
   replayShiftInputs[getOpt, dataset] -- buildShiftInputs for a replay.
   ============================================================ *)
(* dropUnknownMeasurementRules[fn, rules] -- the replay of a saved likelihood leaves out, with one NOTE, the
   DataOverrides rules that name a measurement (observable and experiment) the registry does not have: they could act
   only on blocks of that measurement, which a replay could not rebuild anyway. A new build keeps refusing them
   (validateDataOverride: no such Measurements entry). *)
dropUnknownMeasurementRules[fn_String, rules_] := Module[{old, keep},
  If[!ListQ[rules], Return[rules, Module]];
  old = Select[rules, MatchQ[#, ({o_String, "Measurements", e_String, ___} -> _) /;
      MemberQ[AllObsNames, o] && !KeyExistsQ[ObsRegistry[o]["Measurements"], e]] &];
  If[old === {}, Return[rules, Module]];
  keep = DeleteCases[rules, Alternatives @@ old];
  Print["NOTE: ", fn, " -- ", Length[old], " saved DataOverrides rule(s) name measurements that are not in the registry ",
    "(e.g. ", ToString[First[old][[1]], InputForm], "); they are left out of the replay."];
  keep];
SetAttributes[withBuildEnvironment, HoldRest];
withBuildEnvironment[fn_String, getOpt_, body_] := Module[
  {parsedDataOverrides, errScalesAssoc, asimovCentrals, asimovKey, ewpoSMSet, parametricSM},
  parsedDataOverrides = Association[
    DeleteMissing[validateDataOverride /@ dropUnknownMeasurementRules[fn, getOpt["DataOverrides", {}]]]];
  bothFormsCheck[fn, parsedDataOverrides];
  errScalesAssoc = <|
    "Stat" -> N[getOpt["StatErrScale", 1.]],
    "Syst" -> N[getOpt["SystErrScale", 1.]],
    "Exp"  -> N[getOpt["ExpErrScale",  1.]],
    "Th"   -> N[getOpt["ThErrScale",   1.]]|>;
  (* AsimovCentrals: from the stamped user-facing value to the SMValue
     sub-key, as BuildLikelihood resolves it. *)
  asimovCentrals = getOpt["AsimovCentrals", False];
  Module[{smP = getOpt["SMPredictions", "Best"], pO = getOpt["PertOrder", "NLO"]},
    asimovKey = Which[
      asimovCentrals === False, None,
      asimovCentrals === True,
        Which[
          smP === "Best", "best",
          smP === "OrderMatched" && pO === "NLO", "NLO",
          smP === "OrderMatched" && pO === "LO",  "LO",
          True, "best"],
      asimovCentrals === "Best", "best",
      asimovCentrals === "OrderMatched", If[pO === "NLO", "NLO", "LO"],
      True, None]];
  ewpoSMSet    = getOpt["EWPOSMSet", "PDG2025"];
  (* the stamped values a replay uses must be valid ones (a file whose
     stamps were changed by hand; BuildLikelihood stamps valid values).
     Stamps that lack EFTtruncation are read as "Quadratic", which leaves
     no term out, here, in replayShiftInputs and in a merge: keep them the
     same. *)
  Scan[Function[o, With[{v = getOpt[o[[1]], o[[2]]]},
      If[!optionIsQ[v, o[[3]]],
        Print["ERROR: ", fn, " -- the likelihood is stamped with ", o[[1]], " = ", ToString[v, InputForm],
              ", which is not a valid value (", StringRiffle[ToString[#, InputForm] & /@ o[[3]], ", "], ")."];
        Abort[]]]],
    {{"EFTtruncation", "Quadratic", {"Linear", "Quadratic"}}, {"PertOrder", "NLO", {"LO", "NLO"}},
     {"SMPredictions", "Best", {"Best", "OrderMatched"}}, {"EWPOSMSet", "PDG2025", {"PDG2025", "Legacy"}},
     {"AsimovCentrals", False, {False, True, "Best", "OrderMatched"}}}];
  Scan[Function[k, With[{v = getOpt[k, 1.]},
      If[!(NumericQ[v] && TrueQ[Im[N[v]] == 0] && N[v] > 0),
        Print["ERROR: ", fn, " -- the likelihood is stamped with ", k, " = ", ToString[v, InputForm],
              ", which is not a positive real number."];
        Abort[]]]], {"StatErrScale", "SystErrScale", "ExpErrScale", "ThErrScale"}];
  With[{v = getOpt["BSMKFactorLift", False]},
    If[!BooleanQ[v],
      Print["ERROR: ", fn, " -- the likelihood is stamped with BSMKFactorLift = ", ToString[v, InputForm],
            ", which is not True or False."];
      Abort[]]];
  checkOverrides[fn, getOpt["Overrides", {}]];
  parametricSM = getOpt["ParametricSM", False];
  If[parametricSM === True, parametricSM = "Linear"];
  If[!optionIsQ[parametricSM, {False, "Linear", "Quadratic", "Exact"}],
    Print["ERROR: ", fn, " -- the likelihood is stamped with ",
          "ParametricSM = ", parametricSM, ", which is not a valid mode ",
          "(False, \"Linear\", \"Quadratic\", \"Exact\")."];
    Abort[]];
  If[parametricSM =!= False && !AssociationQ[SMShiftTable],
    Print["ERROR: ", fn, " -- the likelihood was built with ",
          "ParametricSM = ", parametricSM, ", but the parametric SM ",
          "tables (code/SMPredictions/) are not loaded in this ",
          "installation. Its chi^2 is intact; the pull table cannot be ",
          "rebuilt without the tables."];
    Abort[]];
  Block[{$DataOverrides = parsedDataOverrides,
         $ErrScales      = errScalesAssoc,
         $AsimovKey      = asimovKey,
         $EWPOSMSet      = ewpoSMSet,
         $ParametricSM   = parametricSM,
         $nativeVerbose  = TrueQ[getOpt["Verbose", True]]},
    body]];

(* tr: stamps that lack EFTtruncation are read as "Quadratic" *)
replayShiftInputs[getOpt_, dataset_] := With[
  {rf = getOpt["RGEFunc", None], hs = getOpt["HiScale", None],
   ov = getOpt["Overrides", {}], tr = getOpt["EFTtruncation", "Quadratic"],
   par = TrueQ[getOpt["Parallel", False]], pin = getOpt["ParallelInit", Hold[Null]],
   po = getOpt["PertOrder", "NLO"], smp = getOpt["SMPredictions", "Best"],
   kl = TrueQ[getOpt["BSMKFactorLift", False]]},
  With[{nat = replayNative[getOpt]},
    With[{rfe = If[nat === None, rf, None]},
      buildShiftInputs[dataset, rfe, hs, ov, tr, par, pin, po, smp, kl, nat]]]];


(* ============================================================
   referenceSymbolic, referenceLikelihood -- INTERNAL, FOR THE TESTS.

   The chi^2 and the pull rows built the direct way, without the arrays:
   the running outputs are substituted into each shift, the residual is
   data - (SM + shift), and chi^2 = res . Sigma^-1 . res per block (per
   observable, with its own covariance, for a pull row). It is a check of
   lik["Chi2"] and lik["PullTable"] that does not go through the arrays,
   their source. Nothing in the package calls it. It is slow and large for
   many coefficients: use it on small likelihoods.

   referenceLikelihood[lik] replays a likelihood from its stamped Dataset
   and Options (each input of a merge under its own options, as
   BuildPullTable does) and returns <|"Chi2", "PullTable", "Variables"|>,
   priors included; referenceLikelihood[lik, False] leaves the pull rows
   out (no own covariance is then computed).
   ============================================================ *)
referenceSymbolic[datasetDef_List, inputs_Association, smPred_, ord_, kLift_, pmode_, pullsQ_ : True] := Module[
  {shift, chi2, rows, b, obs},
  shift[obs_] := shift[obs] = Module[
    {raw = inputs["RawShifts"][obs], nb = ObsRegistry[obs]["NBins"], scales, sub, kv, i},
    (* an override (any shape) or a shape mismatch: as given *)
    If[MemberQ[inputs["Overridden"], obs] || !ListQ[raw] || Length[raw] =!= nb,
      Return[raw, Module]];
    sub = If[TrueQ[inputs["Running"]],
      scales = overrideOrDefault[{obs, "Scale"}, ObsRegistry[obs]["Scale"]];
      Table[raw[[i]] /. shiftRules[inputs, scales[[i]]], {i, nb}],
      raw];
    If[TrueQ[kLift],
      kv = inputs["KFactors"][obs];
      If[ListQ[kv] && Length[kv] === nb, kv sub, sub],
      sub]];
  chi2 = Total[Function[b, Module[{ol = b["Observables"], expt = b["Experiment"], res},
      res = Flatten[N[GetCentral[#, expt]] & /@ ol] -
            (Flatten[N[GetSMValue[#, smPred, ord, expt]] & /@ ol] + Flatten[shift /@ ol]);
      res . safeInverse[BuildBlockSigma[b], b["Name"]] . res]] /@ datasetDef];
  rows = If[!TrueQ[pullsQ], Missing["NotBuilt"], Join @@ Flatten[Table[Module[
      {expt = b["Experiment"], nk = ObsRegistry[obs]["NBins"], res, sig, names, i},
      res = N[GetCentral[obs, expt]] - N[GetSMValue[obs, smPred, ord, expt]] - shift[obs];
      sig = obsOwnSigma[obs, expt];
      If[pmode === "bins",
        names = pullBinNames[obs, nk];
        Table[With[{cb = res[[i]]^2/sig[[i, i]]},
          {names[[i]], expt, cb, cb /. Thread[likelihoodVariables[cb] -> 0]}], {i, nk}],
        With[{c = res . safeInverse[sig, ToString[obs] <> "@" <> ToString[expt]] . res},
          {{obs, expt, c, c /. Thread[likelihoodVariables[c] -> 0]}}]]],
    {b, datasetDef}, {obs, b["Observables"]}], 1]];
  <|"Chi2" -> chi2, "PullTable" -> rows|>];

referenceLikelihood[LikelihoodObject[asc_Association], pullsQ_ : True] := referenceLikelihood[asc, pullsQ];
referenceLikelihood[lik_Association, pullsQ_ : True] := Module[{rec, priorChi2, res, joinRows},
  joinRows[a_, b_] := If[MissingQ[a], a, Join[a, b]];
  priorChi2[pri_] := Total[((#[[1]] - #[[2, 1]])/#[[2, 2]])^2 & /@ pri];
  rec[dataset_, o_] := Module[
    {getOpt, mi = Lookup[o, "MergeInputs", {}], pri = Lookup[o, "Priors", {}], parts, own, r},
    getOpt[k_, d_] := Lookup[o, k, d];
    runningRulesCheck["referenceLikelihood", o];
    If[smInputStamp[o] =!= None,
      Print["ERROR: referenceLikelihood -- a likelihood with \"SMInputPriors\" has no reference method; compare it with ",
            "\"ParametricSM\" -> \"Linear\", AddPriors and \"Profile\" -> \"SMInputs\"."];
      Abort[]];
    If[nativeStampQ[o] && scaleSymbolQ[Lookup[o, "HiScale", None]],
      Print["ERROR: referenceLikelihood -- a likelihood with a symbolic high scale has no reference method; ",
            "compare it with a build at a number for the scale."];
      Abort[]];
    If[modelStamp[o] =!= None,
      Print["ERROR: referenceLikelihood -- a likelihood with \"Model\" has no reference method; compare it with ",
            "the likelihood of \"Coefficients\" = the left-hand sides at the point the rules give."];
      Abort[]];
    If[mi === {},
      If[flavorStamp[o] =!= None, flavorNeed["referenceLikelihood"]];
      r = withBuildEnvironment["referenceLikelihood", getOpt,
        referenceSymbolic[dataset, replayShiftInputs[getOpt, dataset],
          getOpt["SMPredictions", "Best"], getOpt["PertOrder", "NLO"],
          TrueQ[getOpt["BSMKFactorLift", False]], getOpt["Pulls", "blocks"], pullsQ]];
      (* a stamped flavor symmetry: the same map, by substitution (the
         shifts are in all coefficients, also with Maeli's own running);
         then a stamped restriction to some coefficients: the others to zero *)
      If[flavorStamp[o] =!= None,
        With[{sub = Dispatch[flavorCoordinateRules["referenceLikelihood", flavorStamp[o],
                likelihoodVariables[{r["Chi2"], r["PullTable"]}]]["Rules"]]},
          r = <|r, "Chi2" -> (r["Chi2"] /. sub),
                "PullTable" -> If[MissingQ[r["PullTable"]], r["PullTable"],
                   Map[{#[[1]], #[[2]], #[[3]] /. sub, #[[4]]} &, r["PullTable"]]]|>]];
      If[coefficientStamp[o] =!= All,
        With[{zero = Dispatch[restrictRules[
                likelihoodVariables[{r["Chi2"], r["PullTable"]}], coefficientStamp[o]]]},
          r = <|r, "Chi2" -> (r["Chi2"] /. zero),
                "PullTable" -> If[MissingQ[r["PullTable"]], r["PullTable"],
                   Map[{#[[1]], #[[2]], #[[3]] /. zero, #[[4]]} &, r["PullTable"]]]|>]];
      <|"Chi2" -> r["Chi2"] + priorChi2[pri],
        "PullTable" -> joinRows[r["PullTable"], priorPullRows[pri]]|>,
      (* a merge: its inputs, then the priors added after the merge *)
      mergeStampCheck["referenceLikelihood", o, mi];
      parts = rec[#["Dataset"], #["Options"]] & /@ mi;
      own = Drop[pri, Length[Flatten[Lookup[#["Options"], "Priors", {}] & /@ mi, 1]]];
      <|"Chi2" -> Total[#["Chi2"] & /@ parts] + priorChi2[own],
        "PullTable" -> If[pullsQ, Join[Join @@ (#["PullTable"] & /@ parts), priorPullRows[own]],
                         Missing["NotBuilt"]]|>]];
  res = rec[lik["Dataset"], lik["Options"]];
  <|res, "Variables" -> likelihoodVariables[res["Chi2"]]|>];

(* ============================================================
   The likelihood as numerical arrays. BuildLikelihood builds them first
   and stores them under lik["Arrays"]; they are the source of
   lik["Variables"] (their coordinates), lik["Chi2"] and the pull rows:

     <|"Variables" -> the coordinates C: sorted parameter atoms,
       "R0"        -> R0_i, one number per bin (blocks, observables and
                      bins in dataset order),
       "A"         -> SparseArray, bins x coordinates (row i = l_i . U_i),
       "Quad"      -> per bin None, or <|"U" -> U_i (SparseArray, slots x
                      coordinates), "q" -> q_i (dense, symmetric)|>,
       "Remainder" -> per bin 0, or the symbolic rho_i,
       "Blocks"    -> per block of the deduplicated dataset
                      <|"Name", "Experiment", "Observables" -> {obs ->
                      {first bin, last bin}, ...}, "W" ->
                      safeInverse[BuildBlockSigma[b]]|>,
       "Priors"    -> the normalized prior rules sym -> {mu, sigma} (as
                      stamped by AddPriors; duplicates kept, in order),
       "Version"   -> 1|>

   For bin i:  r_i = R0_i - A_i . C - (U_i C) . q_i . (U_i C) - rho_i(C),
   chi^2 = Sum_b r_b . W_b . r_b + Sum_priors ((C_p - mu_p)/sigma_p)^2.

   Each bin's residual is (final side F) - (running side S):
   F = data central - SM value (- the override, if the observable is
   overridden), S = K-factor x raw shift (not overridden). Both are
   decomposed by one rule (arraysTerms): Expand once; a term that is a
   number times a product of at most two parameter atoms goes to the
   arrays, every other term to the remainder, as it is. The atoms of F
   are FINAL slots (unit rows); those of S are RUNNING slots when the
   running is on and the atom passes isWCQ (row = the cached output of
   rgeFunc, if it is linear and homogeneous in parameter atoms with
   numerical coefficients), else final slots. If a running output of
   the bin is not of that form, the whole of S goes to the remainder,
   with the running outputs substituted.

   The coordinates are the atoms that keep a coefficient that is not
   exactly zero in some bin (in A_i, or in U_i^T q_i U_i), the atoms of
   the remainders and the prior symbols; they are lik["Variables"]. A
   symbol whose coefficients cancel exactly within a bin (running outputs
   x + y and x - y with equal weights) is not a coordinate: the chi^2
   does not depend on it.
   ============================================================ *)

(* Where the array pass is (named in the ERROR when it fails). *)
$arraysWhere = "";

(* A parameter atom: what likelihoodVariables extracts. *)
arraysAtomQ[x_] := MatchQ[x, (s_Symbol /; !NumericQ[s]) |
  (w : (h_Symbol)[__Integer] /; !NumericQ[w] && !MatchQ[h, Slot | SlotSequence | DirectedInfinity]) | SMP[_String]] ||
  flavorInvariantQ[x];

(* One term of an expanded expression: {"c", 0, number},
   {"l", atom, number}, {"q", {atom, atom} (sorted), number}, or
   {"r", 0, term} for the remainder. *)
arraysTerm[term_] := Module[{f = If[Head[term] === Times, List @@ term, {term}], num, rest},
  num  = Times @@ Select[f, NumericQ];
  rest = Select[f, !NumericQ[#] &];
  Which[
    rest === {},                                  {"c", 0, num},
    MatchQ[rest, {_?arraysAtomQ}],                 {"l", First[rest], num},
    MatchQ[rest, {Power[_?arraysAtomQ, 2]}],       {"q", {rest[[1, 1]], rest[[1, 1]]}, num},
    MatchQ[rest, {_?arraysAtomQ, _?arraysAtomQ}],  {"q", Sort[rest], num},
    True,                                         {"r", 0, term}]];

(* The decomposition rule on one expression. An expression that is, once
   expanded, a polynomial of degree at most two in parameter atoms with
   numerical coefficients (every registry shift) is decomposed in one step
   (arraysTermsPoly); any other one term by term (arraysTerm). The two give the same numbers: after Expand every
   monomial occurs once, so no coefficient is summed in either. *)
arraysTerms[expr_] := Module[{e = Expand[expr], fast, cls},
  fast = arraysTermsPoly[e];
  If[fast =!= $Failed, Return[fast, Module]];
  cls = arraysTerm /@ If[Head[e] === Plus, List @@ e, {e}];
  <|"Const" -> Total[Cases[cls, {"c", _, v_} :> v]],
    "Lin"   -> GroupBy[Cases[cls, {"l", k_, v_} :> {k, v}], First -> Last, Total],
    "Quad"  -> GroupBy[Cases[cls, {"q", k_, v_} :> {k, v}], First -> Last, Total],
    "Rem"   -> Total[Cases[cls, {"r", _, r_} :> r]]|>];

(* arraysTermsPoly[e] -- the decomposition of an EXPANDED expression e
   with CoefficientArrays, or $Failed when e is not a polynomial of
   degree at most two in parameter atoms with numerical coefficients
   (then arraysTerms goes term by term). The numbers are the terms' own
   coefficients, as they are (exact ones stay exact); the keys of "Quad"
   are {atom, atom} in canonical order, as arraysTerm gives them. Term
   by term the same decomposition took 8 microseconds per term, 2.8 s of
   the 5.1 s of the arrays of the Future LHC + FCC-ee bundle. *)
arraysTermsPoly[e_] := Module[{vars, ca, lp, lv, qp = {}, qv = {}, o, terms, place},
  If[NumericQ[e], Return[<|"Const" -> e, "Lin" -> <||>, "Quad" -> <||>, "Rem" -> 0|>, Module]];
  vars = Sort[Variables[e]];
  If[vars === {} || !AllTrue[vars, arraysAtomQ], Return[$Failed, Module]];
  (* CoefficientArrays itself rejects what is not a polynomial in vars (a
     negative or fractional power of an atom): it then returns no list,
     or coefficients that are not numbers. PolynomialQ is not asked: it
     takes longer than the whole decomposition. *)
  ca = Quiet[CoefficientArrays[e, vars]];
  If[!(ListQ[ca] && 2 <= Length[ca] <= 3 && NumericQ[ca[[1]]] &&
       Head[ca[[2]]] === SparseArray && Dimensions[ca[[2]]] === {Length[vars]} &&
       VectorQ[ca[[2]]["NonzeroValues"], NumericQ]), Return[$Failed, Module]];
  lp = Flatten[ca[[2]]["NonzeroPositions"]]; lv = ca[[2]]["NonzeroValues"];
  If[Length[ca] === 3,
    If[!(Head[ca[[3]]] === SparseArray && Dimensions[ca[[3]]] === {Length[vars], Length[vars]} &&
         VectorQ[ca[[3]]["NonzeroValues"], NumericQ]), Return[$Failed, Module]];
    qp = ca[[3]]["NonzeroPositions"]; qv = ca[[3]]["NonzeroValues"];
    (* the coefficient of x_i x_j must sit at {i, j} with i <= j, once *)
    If[qp =!= {} && !TrueQ[Min[qp[[All, 2]] - qp[[All, 1]]] >= 0], Return[$Failed, Module]]];
  (* The keys in the order in which the terms come in the expanded sum,
     as term by term: with a running the coefficients of one coordinate
     are added in that order, and another order can round differently
     (1 + 10^16 - 10^16). Each term is
     found again as coefficient x atoms; if one is not, or the terms are
     not exactly the constant, the linear and the quadratic ones, term by
     term decides. *)
  terms = If[Head[e] === Plus, List @@ e, {e}];
  (* the numbers come first (a constant, also a 0.; 2 + Pi are two terms) *)
  If[Length[terms] =!= LengthWhile[terms, NumericQ] + Length[lp] + Length[qp], Return[$Failed, Module]];
  place = AssociationThread[terms -> Range[Length[terms]]];
  If[lp =!= {},
    o = Lookup[place, lv vars[[lp]]];
    If[!VectorQ[o, IntegerQ], Return[$Failed, Module]];
    o = Ordering[o]; lp = lp[[o]]; lv = lv[[o]]];
  If[qp =!= {},
    o = Lookup[place, qv vars[[qp[[All, 1]]]] vars[[qp[[All, 2]]]]];
    If[!VectorQ[o, IntegerQ], Return[$Failed, Module]];
    o = Ordering[o]; qp = qp[[o]]; qv = qv[[o]]];
  <|"Const" -> ca[[1]],
    "Lin"   -> If[lp === {}, <||>, AssociationThread[vars[[lp]] -> lv]],
    "Quad"  -> If[Length[ca] < 3 || qp === {}, <||>,
                 AssociationThread[Transpose[{vars[[qp[[All, 1]]]], vars[[qp[[All, 2]]]]}] -> qv]],
    "Rem"   -> 0|>];

(* an Association without the entries whose value is zero (v == 0) *)
arraysDropZeros[a_Association] := If[Length[a] === 0, a,
  With[{v = Values[a]},
    If[arraysMachineQ[v] && Min[Abs[v]] > 0, a, DeleteCases[a, x_ /; x == 0]]]];

(* The row of a running slot: atom -> number, or $Failed when the running
   output is not linear and homogeneous in parameter atoms. The numbers
   are kept as the running function gave them: an exact number stays
   exact until the contractions of buildArrays are done. *)
arraysRunRow[row_Association] := row;   (* native running: the row itself *)
arraysRunRow[g_] := Module[{dec = arraysTerms[g]},
  If[dec["Quad"] === <||> && dec["Rem"] === 0 && TrueQ[dec["Const"] == 0],
    dec["Lin"], $Failed]];

(* arraysExactQ[nums, slots, rowOf] -- do the numbers of a bin need exact
   contractions? True when a slot is a running slot (only then can two
   slots share a coordinate) and a coefficient (nums) or a number of the
   running slots' rows (rowOf[slot]) is not a machine number (an exact
   or arbitrary-precision number). Machine numbers only: False, the
   contractions are done in machine numbers. *)
arraysExactQ[nums_List, slots_List, rowOf_] := With[
  {rs = Select[slots, First[#] === "R" &]},
  rs =!= {} && !(arraysMachineQ[nums] && AllTrue[rs, arraysMachineQ[Values[rowOf[#]]] &])];
(* a list of machine numbers (packed-array test first: fast for real ones) *)
arraysMachineQ[l_List] :=
  Developer`PackedArrayQ[Developer`ToPackedArray[l], Real] || AllTrue[l, MachineNumberQ];

(* arraysQuadCheck[quad, rowOf] -- the quadratic part of a bin (quad =
   {slot, slot} -> coefficient of the product in the residual) when
   arraysExactQ holds for it; None otherwise. It is stored factorized, in
   machine numbers (U_i, q_i), and evaluated as (U_i v).q_i.(U_i v): that
   keeps the value of the exact form only when the evaluation cannot
   cancel, i.e. when every entry of |U|^T |q| |U| is at most 2^10 times
   the same entry of |U^T q U| (both computed with the numbers as they
   are, exactly when they are exact). Then the result is the list of the
   atoms whose column of U^T q U is not zero (the support of the
   coordinates, decided exactly); else $Failed (the bin's shift then goes
   to the remainder, substituted as in the symbolic chi^2). *)
arraysQuadCheck[quad_Association, rowOf_] := Module[
  {slots = Union @@ Keys[quad], rows, atoms, ue, qe, k, at, mx, bx},
  If[quad === <||> || !arraysExactQ[Values[quad], slots, rowOf], Return[None, Module]];
  rows  = rowOf /@ slots;
  atoms = Union @@ (Keys /@ rows);
  ue = Lookup[#, atoms, 0] & /@ rows;                    (* slots x atoms *)
  k = Length[slots]; at = AssociationThread[slots -> Range[k]];
  qe = ConstantArray[0, {k, k}];                         (* as q_i in buildArrays *)
  KeyValueMap[Function[{pr, v}, With[{a = at[pr[[1]]], c = at[pr[[2]]]},
    If[a === c, qe[[a, a]] -= v, qe[[a, c]] -= v/2; qe[[c, a]] -= v/2]]], quad];
  mx = Transpose[ue] . qe . ue;
  bx = Transpose[Abs[ue]] . Abs[qe] . Abs[ue];
  If[!AllTrue[Transpose[{Flatten[bx], Flatten[mx]}], TrueQ[#[[1]] <= 2^10 Abs[#[[2]]]] &],
    Return[$Failed, Module]];
  atoms[[Flatten[Position[Total[Abs[N[mx]], {2}], x_ /; x != 0, {1}, Heads -> False]]]]];

(* One bin, in slots. f = the final side; raw = the raw shift entry
   (0 for an overridden observable), k = its K-factor or None; lo = the
   bin's low scale; runRow[{atom, lo}] = the row of a running slot;
   rules = the running substitution at lo (ruleByScale). Returns the
   residual f - S: "R0", "Lin" (slot -> coefficient), "Quad" ({slot,
   slot} -> coefficient of the product), "Rem" (its remainder), and
   "QuadSupport" when arraysQuadCheck decided the support of the
   quadratic part exactly. A slot is {"F", atom} (unit row) or
   {"R", atom, lo} (row from runRow). The coefficients are combined with
   the numbers as they are (exact ones stay exact). *)
arraysBin[f_, raw_, k_, running_, lo_, runRow_, rulesIn_] := Module[
  {ft = arraysTerms[f], st, sAtoms, slotOf, make, rowOf, res, qs, rules},
  (* the rules as a list, or a function that writes them when they are
     needed (native running: only a remainder needs them) *)
  rules := If[Head[rulesIn] === Function, rulesIn[], rulesIn];
  st = arraysTerms[If[k === None, raw, k raw]];
  sAtoms = Union[Keys[st["Lin"]], Flatten[Keys[st["Quad"]], 1]];
  slotOf = AssociationMap[If[running && isWCQ[#], {"R", #, lo}, {"F", #}] &, sAtoms];
  make[wholeS_] := Module[{sConst, sLin, sQuad, sRem},
    If[wholeS,
      (* all of S to the remainder, substituted and K-lifted *)
      sConst = 0; sLin = <||>; sQuad = <||>;
      sRem = If[k === None, raw /. rules, k (raw /. rules)],
      sConst = st["Const"];
      (* the atoms of the keys replaced by their slots, all keys at once *)
      sLin   = If[Length[st["Lin"]] === 0, <||>,
        AssociationThread[Lookup[slotOf, Keys[st["Lin"]]] -> Values[st["Lin"]]]];
      sQuad  = If[Length[st["Quad"]] === 0, <||>,
        With[{ks = Keys[st["Quad"]]},
          AssociationThread[
            If[running,
              Sort /@ Partition[Lookup[slotOf, Join @@ ks], 2],
              (* final slots only: {"F", a}, {"F", b} are ordered as a, b are *)
              Transpose[{Thread[{"F", ks[[All, 1]]}], Thread[{"F", ks[[All, 2]]}]}]] ->
            Values[st["Quad"]]]]];
      sRem   = If[running && st["Rem"] =!= 0, st["Rem"] /. rules, st["Rem"]]];
    <|"R0"   -> ft["Const"] - sConst,
      "Lin"  -> arraysDropZeros[If[Length[ft["Lin"]] === 0, -sLin,
                  Merge[{KeyMap[{"F", #} &, ft["Lin"]], Minus /@ sLin}, Total]]],
      "Quad" -> arraysDropZeros[If[Length[ft["Quad"]] === 0, -sQuad,
                  Merge[{KeyMap[Sort[{{"F", #[[1]]}, {"F", #[[2]]}}] &, ft["Quad"]],
                         Minus /@ sQuad}, Total]]],
      "Rem"  -> ft["Rem"] - sRem|>];
  (* a running output that is not linear and homogeneous: S to the remainder *)
  If[running && AnyTrue[sAtoms, isWCQ[#] && runRow[{#, lo}] === $Failed &],
    Return[make[True], Module]];
  res = make[False];
  If[!running, Return[res, Module]];
  rowOf[s_] := If[s[[1]] === "F", <|s[[2]] -> 1|>, runRow[{s[[2]], s[[3]]}]];
  qs = arraysQuadCheck[res["Quad"], rowOf];
  Which[qs === None, res,
        qs === $Failed, make[True],   (* the factorised form would cancel: S to the remainder *)
        True, <|res, "QuadSupport" -> qs|>]];

(* buildArrays[datasetDef, inputs, smPredictions, pertOrder, bsmKFactorLift]
   -- the arrays (described above) for the deduplicated datasetDef, from
   the result of buildShiftInputs (raw shifts, overrides, running cache,
   K-factor vectors). Must run inside BuildLikelihood's Block (data
   overrides, error scales, Asimov key, EWPO set, parametric SM). A shape
   it cannot represent is a Throw to "MaeliArrays" (see
   buildArraysOrAbort).

   Numbers: an exact (or arbitrary-precision) coefficient stays exact
   through the contractions that can cancel -- l_i . U_i, and
   U_i^T q_i U_i for the support of the coordinates (arraysQuadCheck) --
   and is converted to a machine number only afterwards. Machine numbers
   are contracted in machine arithmetic. *)
(* a shape the arrays cannot represent: thrown to buildArraysOrAbort (a
   function of its own, not a local one of buildArrays: a local function
   that another local definition uses is not removed when the Module ends) *)
arraysFail[why_] := Throw[why, "MaeliArrays"];

buildArrays[datasetDef_List, inputs_Association, smPredictions_, pertOrder_,
            bsmKFactorLift_] := Module[
  {running = TrueQ[inputs["Running"]], rgeCache = inputs["RGECache"],
   ruleByScale = inputs["RuleByScale"], raws = inputs["RawShifts"],
   overridden = inputs["Overridden"], kFactors,
   rowMemo = <||>, runRow, chk, nBin = 0, perBlock, bins, blocks, rho, remAtoms,
   slots, slotRow, cand, nCand, index, rowVec, aDense, quads, keep, coords,
   aSparse, nC, delayed},

  kFactors = If[TrueQ[bsmKFactorLift], inputs["KFactors"], <||>];
  (* chk marks where the pass is; messages are not trapped *)
  SetAttributes[chk, HoldFirst];
  chk[e_] := e;
  runRow[key_] := If[KeyExistsQ[rowMemo, key], rowMemo[key],
    If[!KeyExistsQ[rgeCache, key],
      arraysFail["no cached running output for " <> ToString[key, InputForm]]];
    rowMemo[key] = arraysRunRow[rgeCache[key]]];

  (* ---- the bins, block by block ---- *)
  perBlock = Map[Function[b, Module[{expt = b["Experiment"], perObs},
    perObs = Map[Function[obs, Module[
      {nb = ObsRegistry[obs]["NBins"], dat, sm, raw, isOv, kv, scales, where, binList, i},
      where = obs <> " at " <> ToString[expt] <> " (block " <> ToString[b["Name"]] <> ")";
      $arraysWhere = where;
      dat  = chk[Flatten[{N[GetCentral[obs, expt]]}]];
      sm   = chk[Flatten[{N[GetSMValue[obs, smPredictions, pertOrder, expt]]}]];
      isOv = MemberQ[overridden, obs];
      raw  = raws[obs];
      (* a scalar override is the shift of a one-bin observable *)
      If[isOv && !ListQ[raw] && nb === 1, raw = {raw}];
      If[Length[dat] =!= nb || Length[sm] =!= nb || !ListQ[raw] ||
         Length[raw] =!= nb || AnyTrue[raw, ListQ],
        arraysFail["the data, SM or shift vector of " <> obs <> " does not have " <>
             ToString[nb] <> " entries"]];
      kv = If[TrueQ[bsmKFactorLift] && !isOv, kFactors[obs], None];
      scales = If[running && !isOv,
        overrideOrDefault[{obs, "Scale"}, ObsRegistry[obs]["Scale"]], None];
      binList = Table[
        $arraysWhere = "bin " <> ToString[i] <> " of " <> where;
        chk[If[isOv,
          arraysBin[dat[[i]] - sm[[i]] - raw[[i]], 0, None, False, None, runRow, {}],
          arraysBin[dat[[i]] - sm[[i]], raw[[i]], If[kv === None, None, kv[[i]]],
                    running, If[running, scales[[i]], None], runRow,
                    If[running,
                      If[TrueQ[inputs["Native"]], With[{lo = scales[[i]]}, Function[shiftRules[inputs, lo]]],
                        Lookup[ruleByScale, scales[[i]], {}]], {}]]]],
        {i, nb}];
      nBin += nb;
      {obs -> {nBin - nb + 1, nBin}, binList}]], b["Observables"]];
    $arraysWhere = "the covariance of block " <> ToString[b["Name"]];
    {<|"Name" -> b["Name"], "Experiment" -> expt, "Observables" -> perObs[[All, 1]],
       "W" -> chk[safeInverse[BuildBlockSigma[b], b["Name"]]]|>,
     Join @@ perObs[[All, 2]]}]], datasetDef];
  blocks = perBlock[[All, 1]];
  bins   = Join @@ perBlock[[All, 2]];

  (* ---- slots -> rows over the candidate atoms ---- *)
  $arraysWhere = "the assembly of the arrays (after the last bin)";
  chk[
  rho = Minus /@ (#["Rem"] & /@ bins);
  (* per remainder: on a list, likelihoodVariables would also return the
     list itself when it holds only integers (it matches _Symbol[__Integer]) *)
  remAtoms = Union @@ (likelihoodVariables /@ rho);
  slots = Union @@ Map[Union[Keys[#["Lin"]], Join @@ Keys[#["Quad"]]] &, bins];
  slotRow[s_] := If[s[[1]] === "F", <|s[[2]] -> 1|>, rowMemo[{s[[2]], s[[3]]}]];
  cand  = Union[Flatten[Keys[slotRow[#]] & /@ slots], remAtoms];
  nCand = Length[cand];
  index = AssociationThread[cand -> Range[nCand]];
  (* the rows as dense vectors and only dense products; each SparseArray
     is made once, from a dense matrix, at the end (a dense vector times a
     SparseArray matrix crashed the kernel, Wolfram 15.0.1, after earlier
     builds and Hash calls in the same session) *)
  rowVec = AssociationMap[Function[s, With[{row = slotRow[s]},
    Developer`ToPackedArray[N[ReplacePart[ConstantArray[0., nCand],
      Thread[Lookup[index, Keys[row]] -> Values[row]]]]]]], slots];

  (* A_i = l_i . U_i, with l = -(the residual's coefficient of the slot);
     with numbers that are not machine numbers (arraysExactQ), contracted
     as they are and converted afterwards, so that an exact cancellation
     stays exact (running outputs (10^16 + 1) z and 10^16 z of x - y give
     z, not 0) *)
  aDense = Map[Function[bin, Which[
    bin["Lin"] === <||>, ConstantArray[0., nCand],
    arraysExactQ[Values[bin["Lin"]], Keys[bin["Lin"]], slotRow],
      With[{acc = Merge[KeyValueMap[Function[{s, c}, -c slotRow[s]], bin["Lin"]], Total]},
        Developer`ToPackedArray[N[ReplacePart[ConstantArray[0, nCand],
          Thread[Lookup[index, Keys[acc]] -> Values[acc]]]]]],
    True,
      (-N[Values[bin["Lin"]]]) . Developer`ToPackedArray[Lookup[rowVec, Keys[bin["Lin"]]]]]], bins];
  (* q_i over the slots of the bin's quadratic terms: the residual holds
     coef c_a c_b, i.e. -(q_ab + q_ba) c_a c_b; "U" dense until the end *)
  quads = Map[Function[bin, If[bin["Quad"] === <||>, None,
    Module[{qs = Union[Join @@ Keys[bin["Quad"]]], qi, qm, k, ij, w},
      k = Length[qs]; qi = AssociationThread[qs -> Range[k]];
      w = N[Values[bin["Quad"]]];
      ij = Partition[Lookup[qi, Join @@ Keys[bin["Quad"]]], 2];
      (* each pair of slots is one key: -w at {a, c}, then the symmetric
         part = -w on the diagonal, -w/2 at {a, c} and at {c, a} *)
      qm = If[arraysMachineQ[w],
        (* the diagonal as it is (twice a number near the largest machine
           number is not one), the rest symmetrised *)
        With[{m = Normal[SparseArray[ij -> -w, {k, k}, 0.]], offd = 1. - IdentityMatrix[k]},
          With[{mo = m offd}, (mo + Transpose[mo])/2 + DiagonalMatrix[Diagonal[m]]]],
        qm = ConstantArray[0., {k, k}];
        MapThread[Function[{pr, v}, With[{a = pr[[1]], c = pr[[2]]},
          If[a === c, qm[[a, a]] -= v, qm[[a, c]] -= v/2; qm[[c, a]] -= v/2]]], {ij, w}];
        qm];
      <|"U" -> Developer`ToPackedArray[Lookup[rowVec, qs]], "q" -> qm|>]]], bins];

  (* ---- the coordinates: atoms with a coefficient that is not exactly
     zero (in A_i or in U_i^T q_i U_i), the atoms of the remainders. For
     a bin whose quadratic part needed exact numbers the support was
     decided exactly by arraysQuadCheck ("QuadSupport"); for the others
     U_i^T q_i U_i is formed here, in machine numbers, over the columns
     U_i uses (used for the support only, not stored) ---- *)
  keep = Union[
    If[aDense === {}, {}, Flatten[Position[Unitize[Total[Abs[aDense]]], 1]]],
    Join @@ MapThread[Function[{qd, bin}, Which[qd === None, {},
      KeyExistsQ[bin, "QuadSupport"], Lookup[index, bin["QuadSupport"]],
      True, Module[{supp = Flatten[Position[Unitize[Total[Abs[qd["U"]]]], 1]], ud, m},
        If[supp === {}, {},
          ud = qd["U"][[All, supp]];
          m = Transpose[ud] . qd["q"] . ud;
          supp[[Flatten[Position[Unitize[Total[Abs[m], {2}]], 1]]]]]]]], {quads, bins}],
    Lookup[index, remAtoms]];
  coords = cand[[keep]];
  nC = Length[coords];
  aSparse = If[bins === {}, SparseArray[{}, {0, nC}, 0.],
    SparseArray[aDense[[All, keep]], {Length[bins], nC}, 0.]];
  quads = Map[If[# === None, None,
    <|#, "U" -> SparseArray[#["U"][[All, keep]], {Length[#["q"]], nC}, 0.]|>] &, quads]];

  (* ---- shape check ---- *)
  If[!(Length[bins] === nBin &&
       (bins === {} || Dimensions[aSparse] === {nBin, nC}) &&
       AllTrue[quads, # === None || (Dimensions[#["U"]] === {Length[#["q"]], nC} &&
                                     SquareMatrixQ[#["q"]]) &] &&
       AllTrue[blocks, With[{nb = Total[(#[[2]] - #[[1]] + 1) & /@ Values[#["Observables"]]]},
                         Dimensions[#["W"]] === {nb, nb}] &]),
    arraysFail["unexpected shape of the assembled arrays"]];

  <|"Variables" -> coords,
    "R0"        -> Developer`ToPackedArray[N[#["R0"] & /@ bins]],
    "A"         -> aSparse,
    "Quad"      -> quads,
    "Remainder" -> rho,
    "Blocks"    -> blocks,
    "Priors"    -> {},
    "Version"   -> 1|>
];

(* buildArraysOrAbort[fn, args] -- buildArrays, or an ERROR. The arrays are
   the source of the whole likelihood (chi^2, pull rows, variables), so a
   shape they cannot represent stops the build: an ERROR naming where,
   then Abort[]. *)
buildArraysOrAbort[fn_String, args___] := Block[{$arraysWhere = "the start of the array pass"},
  Module[{why = None, res},
    res = Catch[buildArrays[args], "MaeliArrays", (why = #1; $Failed) &];
    If[AssociationQ[res], res,
      Print["ERROR: ", fn, " -- the likelihood cannot be built (",
            If[why === None, "unexpected result", why], ") at ", $arraysWhere, "."];
      Abort[]]]];

(* arraysEmpty[] -- the arrays of a likelihood with no bins (MergeLikelihoods[{}]). *)
arraysEmpty[] := <|"Variables" -> {}, "R0" -> {}, "A" -> SparseArray[{}, {0, 0}, 0.],
  "Quad" -> {}, "Remainder" -> {}, "Blocks" -> {}, "Priors" -> {}, "Version" -> 1|>;

(* the stored entries of a matrix of the arrays: {positions, values}. A
   matrix without columns (a likelihood without coordinates) is stored as
   a list, not as a SparseArray. *)
arraysEntries[m_] := If[Head[m] === SparseArray, {m["NonzeroPositions"], m["NonzeroValues"]},
  With[{r = Most[ArrayRules[m]]}, {r[[All, 1]], r[[All, 2]]}]];

(* arraysWiden[arrays, vars] -- the same arrays in the coordinates vars, a
   sorted superset of arrays["Variables"]: zero columns are inserted at the
   positions of the new symbols in "A" and in every U_i (AddPriors, merges). *)
arraysWiden[arr_Association, vars_List] := Module[{pos, n = Length[vars], re},
  If[arr["Variables"] === vars, Return[arr]];
  pos = Developer`ToPackedArray[Lookup[AssociationThread[vars -> Range[n]], arr["Variables"]]];
  (* the stored entries with their column re-indexed, as packed lists (a
     Map over the ArrayRules took 1.6 s for a likelihood with running) *)
  re = Function[m, With[{e = arraysEntries[m]},
    If[Length[e[[1]]] === 0, SparseArray[{}, {Length[m], n}, 0.],
      SparseArray[Transpose[{e[[1, All, 1]], pos[[e[[1, All, 2]]]]}] -> e[[2]], {Length[m], n}, 0.]]]];
  <|arr, "Variables" -> vars,
    "A"    -> If[Length[arr["R0"]] === 0, SparseArray[{}, {0, n}, 0.], re[arr["A"]]],
    "Quad" -> Map[If[AssociationQ[#], <|#, "U" -> re[#["U"]]|>, #] &, arr["Quad"]]|>];

(* arraysMerge[{arrays1, arrays2, ...}] -- MergeLikelihoods: the sorted
   union of the coordinates; each input re-indexed to it; bins, blocks
   (bin ranges shifted) and priors concatenated in input order. *)
arraysMerge[list_List] := If[AnyTrue[list, KeyExistsQ[#, "SMInputs"] &], smInputsMerge[list], arraysMergePlain[list]];
arraysMergePlain[list_List] := Module[{vars = Union @@ (#["Variables"] & /@ list), wide, offs},
  wide = arraysWiden[#, vars] & /@ list;
  offs = Most[FoldList[Plus, 0, Length[#["R0"]] & /@ list]];
  <|"Variables" -> vars,
    "R0"        -> Join @@ (#["R0"] & /@ list),
    "A"         -> With[{parts = Select[MapThread[Function[{w, off},
                       If[Length[w["R0"]] === 0, None,
                         With[{e = arraysEntries[w["A"]]},
                           If[Length[e[[1]]] === 0, None,
                             {Transpose[{e[[1, All, 1]] + off, e[[1, All, 2]]}], e[[2]]}]]]],
                       {wide, offs}], # =!= None &]},
                     SparseArray[If[parts === {}, {},
                         (Join @@ parts[[All, 1]]) -> (Join @@ parts[[All, 2]])],
                       {Total[Length[#["R0"]] & /@ list], Length[vars]}, 0.]],
    "Quad"      -> Join @@ (#["Quad"] & /@ wide),
    "Remainder" -> Join @@ (#["Remainder"] & /@ list),
    "Blocks"    -> Join @@ MapThread[Function[{arr, off},
                     Map[<|#, "Observables" -> ((#[[1]] -> #[[2]] + off) & /@ #["Observables"])|> &,
                       arr["Blocks"]]], {list, offs}],
    "Priors"    -> Join @@ (#["Priors"] & /@ list),
    "Version"   -> 1|>];

(* ============================================================
   THE SM INPUTS INTEGRATED OUT ("SMInputPriors" of BuildLikelihood).

   With "ParametricSM" -> "Linear" the residuals are r - S p, with p the
   shifts of the SM inputs and S the response of the bins to them. With
   Gaussian priors, (p - mu).K.(p - mu), the minimum of the chi^2 over p at
   every value of the other variables is

     r'.W'.r',  r' = r - S mu,
     W' = W - W S (S^T W S + K)^-1 S^T W = (W^-1 + S K^-1 S^T)^-1,

   i.e. the covariance of the data gets the parametric uncertainty
   S K^-1 S^T of the predictions. Minimizing over p and integrating over it
   are the same up to a constant. It is exact, also with quadratic terms in
   the coefficients, because p enters every residual linearly and on its
   own.

   With wide priors W' is nearly flat along as many directions as there are
   inputs that the data must determine themselves, and its rounding to
   machine numbers (1e-16 of its largest element) would hide what the data
   say about them. So the joint block also carries "F", the triangular
   factor of W' (W' = F^T F) formed with 60 digits before the rounding, and
   everything that uses the weight of a block uses "F" when it is there
   (blockFactor, blockForm, blockWeight, arraysWR, arraysRWR).

   smInputsEliminate does this once, right after the arrays of a build (or
   of a replay) are made: the shifts are no longer coordinates, and the
   blocks whose bins respond to them become one block with W'. Running,
   flavor symmetries, models and every function act on the result as on
   any other likelihood. The arrays keep the key

     "SMInputs" -> <|"Shifts" -> the shifts, "S" -> bins x shifts,
                     "Priors" -> the normalized rules, "Blocks" -> the
                     blocks before (their W)|>

   so that a merge puts the blocks before and S together and eliminates
   once (smInputsMerge): two likelihoods with the same priors can be merged
   in any order, and the priors count once.
   ============================================================ *)
(* the arrays that hold the bins: those of the slots for a symbolic scale, those underneath a model *)
smInputsOf[arr_] := Which[!AssociationQ[arr], None, modelArraysQ[arr], smInputsOf[arr["Under"]],
  scaleArraysQ[arr], smInputsOf[arr["Slots"]], True, Lookup[arr, "SMInputs", None]];
smInputStamp[o_] := Replace[Lookup[o, "SMInputPriors", None], _Missing -> None];
(* smInputPriorSpec[fn, spec] -- the rules of "SMInputPriors", normalized as those of AddPriors *)
smInputPriorSpec[fn_String, spec_] := Module[{rules, bad, norm, vars, m},
  rules = If[AssociationQ[spec], Normal[spec], spec];
  bad = If[!ListQ[rules] || rules === {}, {spec},
    Select[rules, !(MatchQ[#, (Rule | RuleDelayed)[k_, s_ | {_?priorRealQ, s_}] /; priorRealQ[s] && N[s] > 0 &&
                       (priorComboKeyQ[k] || priorSymbolQ[k])] &&
                    SubsetQ[profileSMInputs[], priorVars[First[#]]]) &]];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- \"SMInputPriors\" must be None or priors on the shifts of the SM inputs (",
          StringRiffle[ToString[#, InputForm] & /@ profileSMInputs[], ", "], "): a list of rules shift -> sigma or ",
          "shift -> {mu, sigma}, where a linear combination of shifts can take the place of one, e.g. ",
          "SMInputPriorsPDG2025 or SMInputPriorsFCCee; got ", ToString[Short[InputForm[First[bad]], 3]], "."];
    Abort[]];
  (* means and widths as machine numbers, so that s and {0, s} are the same prior in a merge *)
  norm = normalizePriorRule /@ rules /. (Rule[k_, {mu_, s_}] :> (k -> N[{mu, s}]));
  {vars, m} = smInputPriorMatrix[norm];
  If[MatrixRank[m] < Length[norm],
    Print["ERROR: ", fn, " -- \"SMInputPriors\" gives more than one prior for the same input or combination of inputs. ",
          "Combine them into one."];
    Abort[]];
  If[MatrixRank[m] < Length[vars],
    Print["ERROR: ", fn, " -- \"SMInputPriors\" does not constrain ", StringRiffle[ToString[#, InputForm] & /@ vars, ", "],
          " separately: with priors on combinations, give as many independent ones as there are inputs in them."];
    Abort[]];
  norm];
(* the shifts of the rules, in the order of the package, and the coefficients: rules x shifts *)
smInputPriorMatrix[norm_List] := With[{vars = Select[profileSMInputs[], MemberQ[priorAllVars[First /@ norm], #] &]},
  {vars, Map[Function[r, With[{t = Association[Rule @@@ priorTerms[First[r]]]}, N[Lookup[t, vars, 0]]]], norm]}];
(* {K, mu} of the rules, with 60 digits: (p - mu).K.(p - mu) = the sum of ((v.p - m)/sigma)^2 *)
smInputPriorForm[norm_List] := Module[{m = SetPrecision[Last[smInputPriorMatrix[norm]], 60]},
  {Transpose[m] . (m/SetPrecision[norm[[All, 2, 2]], 60]^2), LinearSolve[m, SetPrecision[N[norm[[All, 2, 1]]], 60]]}];
(* W' from W, S (the bins of W) and K, with 60 digits *)
smInputsWeightPrec[w_, s_, k_] := Module[{wp = SetPrecision[w, 60], sp = SetPrecision[s, 60], ws, r},
  wp = (wp + Transpose[wp])/2;
  ws = wp . sp;
  r = wp - ws . LinearSolve[Transpose[sp] . ws + k, Transpose[ws]];
  (r + Transpose[r])/2];
smInputsWeight[w_, s_, k_] := Developer`ToPackedArray[N[smInputsWeightPrec[w, s, k]]];
(* the keys "W" and "F" of a block; without "F" when the matrix has no factor *)
smInputsWeightKeys[w_, s_, k_] := Module[{m = smInputsWeightPrec[w, s, k], f},
  f = Quiet[CholeskyDecomposition[m]];
  <|"W" -> Developer`ToPackedArray[N[m]],
    If[MatrixQ[f, NumericQ] && Dimensions[f] === Dimensions[m] && FreeQ[f, _Complex], "F" -> Developer`ToPackedArray[N[f]], {}]|>];
(* the weight of a pull row: the own covariance of its bins with their parametric part *)
smInputsRowWeight[arr_, bins_List, w_] := With[{sm = smInputsOf[arr]},
  If[sm === None || Max[Abs[sm["S"][[bins]]]] == 0, w,
    smInputsWeight[w, sm["S"][[bins]], First[smInputPriorForm[sm["Priors"]]]]]];
(* the blocks with the inputs integrated out: those that respond to them are one block, at the place of the first *)
smInputsBlocks[sm_Association] := Module[{bl = sm["Blocks"], s = sm["S"], dep, idx, w, at = 0, joint},
  dep = Select[Range[Length[bl]], Max[Abs[s[[arraysBlockBins[bl[[#]]]]]]] > 0 &];
  If[dep === {}, Return[bl, Module]];
  idx = Join @@ (arraysBlockBins[bl[[#]]] & /@ dep);
  w = ConstantArray[0., {Length[idx], Length[idx]}];
  Scan[Function[b, With[{p = Range[at + 1, at + Length[b["W"]]]}, w[[p, p]] = Normal[b["W"]]; at += Length[b["W"]]]], bl[[dep]]];
  joint = <|"Name" -> If[Length[dep] === 1, bl[[dep[[1]]]]["Name"], "blocks that depend on the SM inputs"],
    "Experiment" -> StringRiffle[DeleteDuplicates[ToString[#["Experiment"]] & /@ bl[[dep]]], ", "],
    "Observables" -> Join @@ (#["Observables"] & /@ bl[[dep]]),
    smInputsWeightKeys[w, s[[idx]], First[smInputPriorForm[sm["Priors"]]]]|>;
  Join[bl[[;; dep[[1]] - 1]], {joint}, Delete[bl[[dep[[1]] ;;]], List /@ (dep - dep[[1]] + 1)]]];
smInputsEliminate[fn_String, arr_Association, norm_List] := Module[
  {vars = arr["Variables"], nb = Length[arr["R0"]], pres, pos, keep, shifts, miss, a, s, bad, sm},
  pres = Select[profileSMInputs[], MemberQ[vars, #] &];
  If[pres === {}, Return[arr, Module]];   (* no bin responds to the inputs *)
  shifts = First[smInputPriorMatrix[norm]];
  miss = Complement[pres, shifts];
  If[miss =!= {},
    Print["ERROR: ", fn, " -- \"SMInputPriors\" has no prior for ", StringRiffle[ToString[#, InputForm] & /@ miss, ", "],
          ", on which the SM predictions of these observables depend. Give one for each input (a wide one, e.g. ",
          "sigma = 1, leaves the input to the data)."];
    Abort[]];
  pos = Flatten[Position[vars, #, {1}, Heads -> False] & /@ pres];
  bad = Select[Range[nb], !FreeQ[arr["Remainder"][[#]], Alternatives @@ pres] ||
          (AssociationQ[arr["Quad"][[#]]] && Max[Abs[Normal[arr["Quad"][[#]]["U"]][[All, pos]]]] > 0) &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- \"SMInputPriors\": the prediction of ", arraysBinName[arr["Blocks"], First[bad]],
          " is not linear in the SM inputs (an override of yours that contains them?)."];
    Abort[]];
  a = Normal[arr["A"]];
  s = ConstantArray[0., {nb, Length[shifts]}];
  s[[All, Flatten[Position[shifts, #, {1}, Heads -> False] & /@ pres]]] = a[[All, pos]];
  keep = Complement[Range[Length[vars]], pos];
  sm = <|"Shifts" -> shifts, "S" -> Developer`ToPackedArray[s], "Priors" -> norm, "Blocks" -> arr["Blocks"]|>;
  <|arr, "Variables" -> vars[[keep]],
    "R0" -> Developer`ToPackedArray[arr["R0"] - s . N[Last[smInputPriorForm[norm]]]],
    "A" -> SparseArray[a[[All, keep]], {nb, Length[keep]}, 0.],
    "Quad" -> Map[If[AssociationQ[#],
        <|#, "U" -> SparseArray[Normal[#["U"]][[All, keep]], {Length[#["q"]], Length[keep]}, 0.]|>, #] &, arr["Quad"]],
    "Blocks" -> smInputsBlocks[sm], "SMInputs" -> sm|>];
(* the merge: the blocks before and the responses of all inputs together, then one elimination (the priors are the same
   on all inputs that depend on the shifts: CHECK 8 of likCombinationChecks) *)
smInputsMerge[list_List] := Module[{first = SelectFirst[list, KeyExistsQ[#, "SMInputs"] &]["SMInputs"], n, res, sm},
  n = Length[first["Shifts"]];
  res = arraysMergePlain[Map[If[KeyExistsQ[#, "SMInputs"], <|#, "Blocks" -> #["SMInputs"]["Blocks"]|>, #] &, list]];
  sm = <|first, "S" -> Developer`ToPackedArray[Join @@ Map[If[KeyExistsQ[#, "SMInputs"], #["SMInputs"]["S"],
            ConstantArray[0., {Length[#["R0"]], n}]] &, list]], "Blocks" -> res["Blocks"]|>;
  <|res, "Blocks" -> smInputsBlocks[sm], "SMInputs" -> sm|>];
(* does a likelihood depend on the SM inputs? True also when they are held at their central values *)
smInputsDependQ[lik_] := With[{l = likAssoc[lik]},
  smInputsOf[Lookup[l, "Arrays", None]] =!= None || IntersectingQ[Lookup[l, "Variables", {}], profileSMInputs[]] ||
  (AssociationQ[SMShiftTable] && AnyTrue[Flatten[#["Observables"] & /@ Lookup[l, "Dataset", {}]], KeyExistsQ[SMShiftTable, #] &])];
(* the ERROR of a function that gets a shift of the SM inputs for a likelihood without them *)
smInputsGoneCheck[fn_String, lik_Association, names_List] := With[{bad = Select[names, MemberQ[profileSMInputs[], #] &]},
  If[bad =!= {} && smInputStamp[Lookup[lik, "Options", <||>]] =!= None && !IntersectingQ[Lookup[lik, "Variables", {}], bad],
    Print["ERROR: ", fn, " -- ", StringRiffle[ToString[#, InputForm] & /@ bad, ", "], ": the SM inputs of this likelihood ",
          "are integrated out (it was built with \"SMInputPriors\"), so they are no longer variables. Build it with ",
          "\"ParametricSM\" -> \"Linear\" instead to keep them."];
    Abort[]]];

(* arraysProject[fn, arrays, rules] -- a linear change of coordinates
   (ImposeFlavorSymmetry). rules: coordinate -> a homogeneous linear
   combination of parameter atoms with numerical coefficients, or 0; a
   coordinate without a rule stays. Bin by bin, the residual
   r_i = R0_i - A_i.C - (U_i C).q_i.(U_i C) - rho_i(C) is rewritten at
   C = P theta:

   - "A" and every U_i are multiplied by the matrix P of the map;
   - a remainder gets all rules at once; one that the rules change is
     decomposed again by the rule of the build (arraysTerms): what has
     become a number, a linear or a quadratic term joins R0_i, the row
     of A and the quadratic part of ITS bin, so that x - y Exp[x - y]
     with x, y sent to one parameter leaves nothing;
   - a coefficient that cancels between the images (x - y) is decided
     with the stored numbers taken as they are: where the machine sum is
     below 1e-10 of the sum of the absolute values of its terms, it is
     computed again exactly (the machine numbers as rationals, the map
     exact), and it is zero when the exact sum is at most
     $arraysProjectZero = 2^-46 (1.4e-14) of the sum of the absolute
     values -- the rounding of the stored numbers themselves, which come
     from sums and products of a few terms. A response that survives a
     cancellation by more than that is kept (2^44 x - (2^44 - 1) y, which
     a cut of 1e-13 on the machine sum would lose);
   - the quadratic part of a bin is decided once, for support and for
     evaluation: a parameter whose row of P^T U_i^T q_i U_i P is zero
     (same rule) has its column of U_i P set to zero, and a bin without
     a column left has no quadratic part. A bin's chi2 is then the same
     alone and in a merge;
   - a remainder that has become a constant must be a finite real number
     (1/(x - y) and Sqrt[(x - y)^2 - 1] on x = y are an ERROR naming the
     bin); one that still depends on coordinates stays as it is, and the
     accessors test its value at each point as for any remainder.

   The coordinates are found again by the rule of the build: the atoms
   with a coefficient that is not zero in some bin, the atoms of the
   remainders, the prior symbols. Bins, blocks and priors are unchanged;
   a prior on a coordinate that the map changes is an ERROR. *)
arraysImage[fn_String, c_, rhs_] := Module[{e = Expand[rhs], at, co},
  If[e === 0, Return[<||>]];
  at = likelihoodVariables[e]; co = Coefficient[e, #] & /@ at;
  If[!(at =!= {} && AllTrue[co, NumericQ] && Expand[e - co . at] === 0),
    Print["ERROR: ", fn, " -- the image of ", c, " is not a linear combination of parameters: ",
          ToString[rhs, InputForm], "."];
    Abort[]];
  AssociationThread[at -> co]];
$arraysProjectZero = 2.^-46;
(* a number as it is stored, exactly *)
arraysExact[x_SparseArray] := SparseArray[x["NonzeroPositions"] -> SetPrecision[x["NonzeroValues"], Infinity], Dimensions[x], 0];
arraysExact[x_] := SetPrecision[x, Infinity];
(* a finite real number (a constant of a bin) *)
arraysRealQ[x_] := With[{v = Quiet[N[x]]}, NumberQ[v] && Head[v] =!= Complex];
(* x . P for a machine matrix x (rows x old coordinates), with the
   entries that cancel decided exactly: pm = N[P], apm = |pm|, px = P
   exact (sparse, old x new). The machine product is kept where it is
   above 1e-10 of ref = |x| . |P|; elsewhere the exact sum, set to zero
   when it is at most $arraysProjectZero ref. *)
arraysContract[x_, pm_, apm_, px_] := Module[{m = SparseArray[x . pm], ref = SparseArray[Abs[x] . apm], pos, rv, mv, amb, new, xr, mask},
  pos = ref["NonzeroPositions"];
  If[pos === {}, Return[m, Module]];
  rv = ref["NonzeroValues"]; mv = Extract[m, pos];
  amb = Flatten[Position[UnitStep[1.*^-10 rv - Abs[mv]], 1]];
  If[amb === {}, Return[m, Module]];
  new = Map[Function[k, With[{i = pos[[k, 1]], j = pos[[k, 2]]},
      xr = SparseArray[x[[i]]];
      With[{cs = Flatten[xr["NonzeroPositions"]]},
        With[{e = If[cs === {}, 0, arraysExact[xr["NonzeroValues"]] . Normal[px[[cs, j]]]]},
          If[Abs[e] <= $arraysProjectZero rv[[k]], 0., N[e]]]]]], amb];
  mask = SparseArray[Thread[pos[[amb]] -> 1.], Dimensions[m], 0.];
  m - m mask + SparseArray[Thread[pos[[amb]] -> new], Dimensions[m], 0.]];
(* The quadratic part <|"U", "q"|> of a bin in the new coordinates (u =
   U.P already contracted; ux[] gives U.P exactly, on demand): the
   columns of the parameters whose row of M = u^T q u is zero are set to
   zero; None when no column is left. A row is looked at exactly only
   when every entry of it is below 1e-10 of its bound. The form stays
   factorised and is evaluated in machine numbers as (u C).q.(u C), like
   the original at the mapped point: an entry that survives a strong
   cancellation (2^44 x^2 - (2^44 - 1) y^2 with x, y sent to one
   parameter) has the rounding error of the original, no more. (Storing
   such bins as an exact M was tried: exactly cancelling
   cross terms are common, the imposing took three times as long, and
   with running it would not be affordable.) *)
arraysQuadSupport[u_, q_, ux_] := Module[{nn = Last[Dimensions[u]], supp, ud, m, ref, cand, zero = {}, uxd, qx, me},
  supp = arraysColumns[u];
  If[supp === {}, Return[None, Module]];
  ud = Normal[u[[All, supp]]];
  m = Transpose[ud] . q . ud; ref = Transpose[Abs[ud]] . Abs[q] . Abs[ud];
  cand = Flatten[Position[Total[UnitStep[Abs[m] - 1.*^-10 ref - $MinMachineNumber], {2}], 0]];
  If[cand =!= {},
    If[Max[ref[[cand]]] == 0, zero = cand,
      uxd = Normal[ux[][[All, supp]]]; qx = arraysExact[q];
      me = Transpose[uxd[[All, cand]]] . qx . uxd;           (* the candidate rows, exactly *)
      zero = Pick[cand, Map[Max, UnitStep[Abs[N[me]] - $arraysProjectZero ref[[cand]] - $MinMachineNumber]], 0]]];
  If[Length[zero] === Length[supp], Return[None, Module]];
  <|"U" -> If[zero === {}, u,
      u . SparseArray[Thread[Transpose[{#, #}] &[Complement[Range[nn], supp[[zero]]]] -> 1.], {nn, nn}, 0.]], "q" -> q|>];
arraysProject[fn_String, arr_Association, rules_List] := Module[
  {old = arr["Variables"], ra = Association[rules], nB = Length[arr["R0"]], img, cand, n, idx, pm, apm, px,
   aNew, r0, quads, rem0, rem, chg, dec, keep, nC, fail, ex, add, i, t},
  If[old === {} || !AnyTrue[old, KeyExistsQ[ra, #] &], Return[arr]];
  With[{p = Select[priorAllVars[First /@ arr["Priors"]], KeyExistsQ[ra, #] &]}, If[p =!= {},
    Print["ERROR: ", fn, " -- the likelihood has a prior on ", p, ", which the change of coordinates replaces."];
    Abort[]]];
  img = Map[Function[c, If[KeyExistsQ[ra, c], arraysImage[fn, c, ra[c]], <|c -> 1|>]], old];
  cand = Union @@ (Keys /@ img);
  n = Length[cand]; idx = AssociationThread[cand -> Range[n]];
  If[n === 0, cand = {old[[1]]}; n = 1; idx = <|old[[1]] -> 1|>];   (* every coordinate is sent to 0: one empty column, dropped below *)
  px = SparseArray[Flatten[MapIndexed[Function[{as, i},
         KeyValueMap[Function[{k, v}, {i[[1]], idx[k]} -> arraysExact[v]], as]], img], 1], {Length[old], n}, 0];
  pm = SparseArray[N[px]]; apm = Abs[pm];
  fail[i_, was_, now_] := (
    Print["ERROR: ", fn, " -- ", arraysBinName[arr["Blocks"], i],
          " has no real value on the new coordinates: its shift ",
          ToString[Short[was, 3], InputForm], " becomes ", ToString[Short[now, 3], InputForm], "."];
    Abort[]);
  r0 = arr["R0"];
  aNew = If[nB === 0, None, arraysContract[arr["A"], pm, apm, px]];
  quads = Map[If[# === None, None, <|#, "U" -> arraysContract[#["U"], pm, apm, px]|>] &, arr["Quad"]];
  rem0 = arr["Remainder"];
  rem = Quiet[rem0 /. Dispatch[rules]];
  chg = Select[Range[Length[rem]], rem[[#]] =!= rem0[[#]] &];
  (* a changed remainder: decomposed again, its polynomial part to the arrays of its bin *)
  add = <||>;   (* bin -> the exact linear terms that came out of its remainder *)
  Do[
    dec = Quiet[arraysTerms[rem[[i]]]];
    If[!AssociationQ[dec] || !arraysRealQ[dec["Const"]] || !AllTrue[Join[Values[dec["Lin"]], Values[dec["Quad"]]], arraysRealQ] ||
       (likelihoodVariables[dec["Rem"]] === {} && !TrueQ[dec["Rem"] == 0]) ||
       !SubsetQ[cand, Join[Keys[dec["Lin"]], Flatten[Keys[dec["Quad"]], 1], likelihoodVariables[dec["Rem"]]]],
      fail[i, rem0[[i]], rem[[i]]]];
    r0[[i]] = r0[[i]] - N[dec["Const"]];
    If[Length[dec["Lin"]] > 0,
      (* the row of the bin: the exact sum of the contracted row and the new terms, by the rule of arraysContract *)
      With[{js = Lookup[idx, Keys[dec["Lin"]]], lv = Values[dec["Lin"]], xr = SparseArray[arr["A"][[i]]]},
        With[{cs = Flatten[xr["NonzeroPositions"]], xv = arraysExact[xr["NonzeroValues"]]},
          Do[With[{j = js[[t]]},
              ex = If[cs === {}, 0, xv . Normal[px[[cs, j]]]] + arraysExact[lv[[t]]];
              With[{rf = If[cs === {}, 0., Abs[xr["NonzeroValues"]] . Normal[apm[[cs, j]]]] + Abs[N[lv[[t]]]]},
                aNew[[i, j]] = If[Abs[ex] <= $arraysProjectZero rf, 0., N[ex]]]], {t, Length[js]}]]]];
    If[Length[dec["Quad"]] > 0,
      (* C.Q.C joins the quadratic part: unit rows for its atoms, q with the coefficients *)
      With[{ats = Union @@ Keys[dec["Quad"]]},
        With[{k = Length[ats], at = AssociationThread[ats -> Range[Length[ats]]]},
          Module[{qq = ConstantArray[0., {k, k}], uu, qd = quads[[i]]},
            KeyValueMap[Function[{pr, v}, With[{a = at[pr[[1]]], c = at[pr[[2]]], w = N[v]},
              If[a === c, qq[[a, a]] += w, qq[[a, c]] += w/2; qq[[c, a]] += w/2]]], dec["Quad"]];
            uu = SparseArray[Thread[Transpose[{Range[k], Lookup[idx, ats]}] -> 1.], {k, n}, 0.];
            quads[[i]] = If[qd === None, <|"U" -> uu, "q" -> qq, "Exact" -> True|>,
              <|"U" -> SparseArray[Join[Normal[qd["U"]], Normal[uu]], {Length[qd["q"]] + k, n}, 0.],
                "q" -> ArrayFlatten[{{qd["q"], 0.}, {0., qq}}], "Extra" -> {uu, k}|>]]]]];
    rem[[i]] = dec["Rem"], {i, chg}];
  (* the quadratic parts: support and evaluation decided together *)
  quads = MapIndexed[Function[{qd, ii}, If[qd === None, None,
      With[{i = ii[[1]]},
        arraysQuadSupport[qd["U"], qd["q"], Function[
          Which[
            TrueQ[Lookup[qd, "Exact", False]], arraysExact[qd["U"]],
            KeyExistsQ[qd, "Extra"], SparseArray[Join[Normal[arraysExact[arr["Quad"][[i]]["U"]] . px], Normal[arraysExact[qd["Extra"][[1]]]]]],
            True, arraysExact[arr["Quad"][[i]]["U"]] . px]]]]]], quads];
  keep = Union[
    If[aNew === None, {}, arraysColumns[aNew]],
    Join @@ Map[If[# === None, {}, arraysColumns[#["U"]]] &, quads],
    DeleteMissing[Lookup[idx, Join[likelihoodVariables[rem], priorAllVars[First /@ arr["Priors"]]]]]];
  nC = Length[keep];
  <|arr, "Variables" -> cand[[keep]], "R0" -> r0,
    "A"    -> If[nB === 0, SparseArray[{}, {0, nC}, 0.], SparseArray[aNew[[All, keep]], {nB, nC}, 0.]],
    "Quad" -> Map[If[# === None, None,
                <|"U" -> SparseArray[#["U"][[All, keep]], {Length[#["q"]], nC}, 0.], "q" -> #["q"]|>] &, quads],
    "Remainder" -> rem|>];

(* The stamped flavor symmetry of a set of options (the list of factors
   that ImposeFlavorSymmetry writes), or None; and the ERROR when a stamped
   likelihood meets a copy of Maeli without code/FlavorSymmetry.m. *)
flavorStamp[o_] := Replace[Lookup[o, "FlavorSymmetry", None], _Missing -> None];
flavorNeed[fn_String] := If[DownValues[flavorProjectArrays] === {},
  Print["ERROR: ", fn, " -- this likelihood carries a flavor symmetry (lik[\"Options\"][\"FlavorSymmetry\"]), ",
        "and code/FlavorSymmetry.m is not loaded in this copy of Maeli."];
  Abort[]];

(* arraysResiduals[arrays, rules] -- the residuals r_i of all bins at the
   point given by rules coordinate -> value, all other coordinates 0
   (formula of the header). The values may be symbolic (Chi2Slice); the
   products with "A" and the U_i run over the columns whose value is not
   exactly zero (the same numbers: the dropped terms are exact zeros), and
   with symbolic values and fewer columns than slots the quadratic part
   is c.(U^T q U).c (a small numerical matrix first). Rules for symbols
   that are not coordinates must be removed by the caller. *)
arraysResiduals[arr_Association, rules_List] := Module[
  {vars = arr["Variables"], pos, c, nz, cn, quad},
  pos = AssociationThread[vars -> Range[Length[vars]]];
  c = ConstantArray[0., Length[vars]];
  Scan[(c[[pos[#[[1]]]]] = #[[2]]) &, rules];
  nz = Flatten[Position[c, x_ /; !(x === 0 || x === 0.), {1}, Heads -> False]];
  If[nz =!= {} && Length[nz] === Length[c], nz = All];   (* every column *)
  cn = c[[nz]];
  quad[qd_] := If[qd === None || nz === {}, 0.,
    With[{un = qd["U"][[All, nz]]},
      If[!VectorQ[cn, NumericQ] && Length[cn] <= Length[qd["q"]],
        With[{ud = Normal[un]}, cn . (Transpose[ud] . qd["q"] . ud) . cn],
        With[{u = Normal[un . cn]}, u . qd["q"] . u]]]];
  If[Length[arr["R0"]] === 0, {},
    arr["R0"] - If[nz === {}, 0., Normal[arr["A"][[All, nz]] . cn]] - Map[quad, arr["Quad"]] -
      (* a Dispatch table, and no replacement in a remainder that is a number: applying the list of all coordinates to
         each of several hundred remainders takes seconds *)
      With[{sub = Dispatch[Thread[vars -> c]]}, Map[If[NumericQ[#], #, # /. sub] &, arr["Remainder"]]]]];

(* the bins of a block of the arrays, in order *)
arraysBlockBins[b_] := Join @@ (Range @@@ Values[b["Observables"]]);

(* arraysChi2Poly[arrays, rules, z] -- the chi^2 of arraysChi2 as an expanded
   polynomial in the one symbol z, when every value of rules is a polynomial
   in z with real numbers as coefficients (and every remainder is one at
   that point); else $Failed. The same polynomial as Expand of arraysChi2
   to rounding, without a symbolic expression of the size of the data: the
   coefficients of the residuals are a matrix (bins x powers of z), those
   of r.W.r the sums along the antidiagonals of R^T W R. Used only where
   $arraysPolyVar is set (the slices of a sampled plane, dcSliceTry): there
   Expand of the symbolic r.W.r took 0.18 s for 470 bins, this 3 ms. *)
$arraysPolyVar = None;
arraysAntiSum[g_] := With[{m = Length[g]},
  Module[{k}, Table[Module[{i}, Sum[g[[i, k + 2 - i]], {i, Max[1, k + 2 - m], Min[m, k + 1]}]], {k, 0, 2 m - 2}]]];
(* arraysQuadPoly[u, q] -- the antidiagonal sums of u^T q u (the coefficients in z of the quadratic part of one bin, u =
   U . cm), with every sum that is at most 1e-10 of its bound (the same sums of |u|^T |q| |u|) formed exactly from the
   stored numbers: a machine product can leave -5.8e-40 where the quadratic responses of two coefficients cancel
   exactly, and a flat direction would get a finite bound. *)
arraysQuadPoly[u_, q_] := Module[{val = arraysAntiSum[Transpose[u] . q . u], ref, ux},
  ref = arraysAntiSum[Transpose[Abs[u]] . Abs[q] . Abs[u]];
  If[NoneTrue[Transpose[{val, ref}], #[[2]] > 0. && Abs[#[[1]]] <= 1.*^-10 #[[2]] &], Return[val, Module]];
  ux = arraysExact[u];
  MapThread[If[#2 > 0. && Abs[#1] <= 1.*^-10 #2, N[#3], #1] &, {val, ref, arraysAntiSum[Transpose[ux] . arraysExact[q] . ux]}]];
(* $arraysPolyPrec: a number of digits above MachinePrecision forms the polynomial with that many digits
   (arraysChi2PolyP); $arraysPolyAbs = True also Sows (tag "arraysPolyAbs") the coefficients of the same contraction in
   absolute values, |r|.|W|.|r| with the priors on coordinates, from which the rounding of the expanded machine
   polynomial is bounded (the bounds of model parameters, boundsCertify) *)
$arraysPolyPrec = MachinePrecision;
$arraysPolyAbs = False;
arraysChi2Poly[arr_Association, rules_List, z_] := Module[
  {vars = arr["Variables"], pos, c, cls, d, cm, nB, lin, quad, rem = {}, rm, tot, val, w},
  (* no coordinates: nothing to contract (the symbolic route) *)
  If[vars === {}, Return[$Failed]];
  If[!AllTrue[rules, PolynomialQ[#[[2]], z] &], Return[$Failed]];
  If[NumericQ[$arraysPolyPrec] && $arraysPolyPrec > MachinePrecision, Return[arraysChi2PolyP[arr, rules, z, $arraysPolyPrec]]];
  cls = CoefficientList[#[[2]], z] & /@ rules;
  If[!AllTrue[cls, VectorQ[#, accessorRealQ] &], Return[$Failed]];
  d = Max[1, Max[Length /@ cls, 1]];                      (* powers 0 .. d - 1 of the values *)
  pos = AssociationThread[vars -> Range[Length[vars]]];
  cm = ConstantArray[0., {Length[vars], d}];
  MapThread[(cm[[pos[#1[[1]]]]] = PadRight[Re[N[#2]], d]) &, {rules, cls}];
  c = ConstantArray[0., Length[vars]];
  Scan[(c[[pos[#[[1]]]]] = #[[2]]) &, rules];
  nB = Length[arr["R0"]];
  w = 2 d - 1;                                            (* powers 0 .. 2 d - 2 of a residual, more with a remainder *)
  rm = If[nB === 0, {},
    rem = With[{sub = Thread[vars -> c]}, Map[# /. sub &, arr["Remainder"]]];
    If[!AllTrue[rem, PolynomialQ[#, z] &], Return[$Failed]];
    rem = CoefficientList[#, z] & /@ rem;
    If[!AllTrue[rem, VectorQ[#, accessorRealQ] &], Return[$Failed]];
    (* a remainder of a higher degree (a cubic override) is included: so the polynomial has its rounding estimate; the
       symbolic slice has none, and allowed wells could be lost *)
    w = Max[w, Length /@ rem];
    (* the contractions with the coefficient matrix of the rules decided exactly where they cancel (arraysContract):
       a machine product can leave -1.6e-18 where two equal coefficients cancel, a spurious z^2 term and a finite bound
       on a flat direction *)
    With[{cs = SparseArray[cm]}, With[{acs = Abs[cs], xcs = arraysExact[cs]},
      lin = Normal[arraysContract[arr["A"], cs, acs, xcs]];
      quad = Map[If[# === None, ConstantArray[0., w],
          With[{u = Normal[arraysContract[#["U"], cs, acs, xcs]]}, PadRight[arraysQuadPoly[u, #["q"]], w]]] &, arr["Quad"]]]];
    Map[PadRight[{#}, w] &, N[arr["R0"]]] - Map[PadRight[#, w] &, lin] - quad - Map[PadRight[Re[N[#]], w] &, rem]];
  tot = If[nB === 0, {0.},
    Total[Map[With[{rb = rm[[arraysBlockBins[#]]]}, arraysAntiSum[blockForm[#, rb]]] &, arr["Blocks"]]]];
  val = Association[rules];
  If[!VectorQ[tot, NumericQ], Return[$Failed]];
  If[TrueQ[$arraysPolyAbs], Sow[arraysChi2PolyAbs[arr, cm, rem, w, val, z], "arraysPolyAbs"]];
  Expand[tot . z^Range[0, Length[tot] - 1] +
    Total[(((priorKeyValue[#[[1]], Lookup[val, #, 0.] &] - #[[2, 1]])/#[[2, 2]])^2) & /@ arr["Priors"]]]];
(* the coefficients of |r|.|W|.|r| (and of the priors on coordinates, from the absolute values of their expanded
   terms): with cm the coefficients of the rules (coordinates x powers of z), rem those of the remainders. The rounding
   of the machine polynomial of arraysChi2Poly is at most a modest multiple of 2^-53 times this polynomial in |z| *)
arraysChi2PolyAbs[arr_Association, cm_, rem_List, w_Integer, val_Association, z_] := Module[
  {nB = Length[arr["R0"]], acm = SparseArray[Abs[cm]], linA, quadA, rbA, totA, prA},
  totA = If[nB === 0, {0.},
    linA = Normal[Abs[arr["A"]] . acm];
    quadA = Map[If[# === None, ConstantArray[0., w],
        With[{ua = Normal[Abs[#["U"]] . acm]}, PadRight[arraysAntiSum[Transpose[ua] . Abs[Normal[#["q"]]] . ua], w]]] &, arr["Quad"]];
    rbA = Map[PadRight[{#}, w] &, Abs[N[arr["R0"]]]] + Map[PadRight[#, w] &, linA] + quadA +
      If[rem === {}, 0., Map[PadRight[Abs[Re[N[#]]], w] &, rem]];
    Total[Map[With[{rb = rbA[[arraysBlockBins[#]]]}, arraysAntiSum[blockForm[Abs[KeyTake[#, {"W", "F"}]], rb]]] &, arr["Blocks"]]]];
  prA = Map[Function[pr, With[{a = priorAbsList[pr, Lookup[val, #, 0.] &, z]}, ListConvolve[a, a, {1, -1}, 0]]], arr["Priors"]];
  With[{n = Max[Length[totA], Max[Length /@ prA, 0]]}, PadRight[totA, n] + Total[PadRight[#, n] & /@ prA]]];
(* the coefficients in |z| of the terms of a prior's residual in absolute values, before they cancel (a combination
   CHD + 13 CHWB on the line {x, -x/13}: 2 |x|, not 0); f: the value of a variable on the line *)
priorAbsList[pr_, f_, z_] := Module[{vs = Expand[f[#]] & /@ priorVars[pr[[1]]], ls},
  If[!AllTrue[vs, PolynomialQ[#, z] &], Return[$Failed, Module]];
  ls = Append[MapThread[Abs[#2] Abs[N[CoefficientList[#1, z]]] &, {vs, Last /@ priorTerms[pr[[1]]]}], {Abs[N[pr[[2, 1]]]]}];
  With[{n = Max[Length /@ ls, 1]}, (Total[PadRight[#, n] & /@ ls] + ConstantArray[0., n])/pr[[2, 2]]]];
(* the coefficients of the priors of a model on the line z (val: the value of a symbol on the line), in absolute values:
   the bound on their rounding in the expanded polynomial, as the priors of arraysChi2PolyAbs *)
modelPriorAbs[priors_List, val_, z_] := Module[{as},
  as = Map[Function[pr, With[{a = priorAbsList[pr, val, z]}, If[a === $Failed, {}, ListConvolve[a, a, {1, -1}, 0]]]], priors];
  With[{n = Max[Length /@ as, 1]}, Total[PadRight[#, n] & /@ as] + ConstantArray[0., n]]];
(* arraysChi2Poly with every number taken as exact and the arithmetic done with prec digits (fixed precision) *)
arraysPrecArray[x_SparseArray, p_] := SparseArray[x["NonzeroPositions"] -> SetPrecision[x["NonzeroValues"], p], Dimensions[x], 0];
arraysPrecArray[x_, p_] := SetPrecision[x, p];
arraysChi2PolyP[arr_Association, rules_List, z_, prec_] := Block[{$MinPrecision = prec, $MaxPrecision = prec}, Module[
  {vars = arr["Variables"], pos, c, cls, d, cm, nB, lin, quad, rem, rm, tot, val, w, sp = SetPrecision[#, prec] &},
  cls = sp[Re[CoefficientList[#[[2]], z]]] & /@ rules;
  If[!AllTrue[cls, VectorQ[#, accessorRealQ] &], Return[$Failed, Module]];
  d = Max[1, Max[Length /@ cls, 1]];
  pos = AssociationThread[vars -> Range[Length[vars]]];
  cm = ConstantArray[0, {Length[vars], d}];
  MapThread[(cm[[pos[#1[[1]]]]] = PadRight[#2, d]) &, {rules, cls}];
  c = ConstantArray[0, Length[vars]];
  Scan[(c[[pos[#[[1]]]]] = sp[#[[2]]]) &, rules];
  nB = Length[arr["R0"]];
  w = 2 d - 1;
  rm = If[nB === 0, {},
    rem = With[{sub = Thread[vars -> c]}, Map[sp[# /. sub] &, arr["Remainder"]]];
    If[!AllTrue[rem, PolynomialQ[#, z] &], Return[$Failed, Module]];
    rem = sp[CoefficientList[#, z]] & /@ rem;
    If[!AllTrue[rem, VectorQ[#, accessorRealQ] &], Return[$Failed, Module]];
    w = Max[w, Length /@ rem];
    lin = Normal[arraysPrecArray[arr["A"], prec] . cm];
    quad = Map[If[# === None, ConstantArray[0, w],
        With[{u = Normal[arraysPrecArray[#["U"], prec] . cm]}, PadRight[arraysAntiSum[Transpose[u] . sp[Normal[#["q"]]] . u], w]]] &, arr["Quad"]];
    Map[PadRight[{#}, w] &, sp[arr["R0"]]] - Map[PadRight[#, w] &, lin] - quad - Map[PadRight[Re[#], w] &, rem]];
  tot = If[nB === 0, {0},
    Total[Map[With[{rb = rm[[arraysBlockBins[#]]]}, arraysAntiSum[Transpose[rb] . blockWeight[#, prec] . rb]] &, arr["Blocks"]]]];
  val = Association[Thread[(First /@ rules) -> (sp[#[[2]]] & /@ rules)]];
  If[!VectorQ[tot, NumericQ], Return[$Failed, Module]];
  Expand[tot . z^Range[0, Length[tot] - 1] +
    Total[(((priorKeyValue[#[[1]], Lookup[val, #, 0] &] - sp[#[[2, 1]]])/sp[#[[2, 2]]])^2) & /@ arr["Priors"]]]]];

(* arraysChi2[arrays, rules] -- INTERNAL (the accessors, the tests): the
   chi^2 from the arrays at the point given by rules coordinate -> value,
   all other coordinates 0; remainders and priors included. A rule for a
   symbol that is not a coordinate is an ERROR. *)
arraysChi2[arr_Association, rules_List] := Module[{bad, r, val},
  bad = Complement[First /@ rules, arr["Variables"]];
  If[bad =!= {},
    Print["ERROR: arraysChi2 -- not coordinates of the arrays: ", bad, "."];
    Abort[]];
  (* the slices of a sampled plane: the polynomial in one symbol from numbers *)
  If[$arraysPolyVar =!= None,
    With[{p = arraysChi2Poly[arr, rules, $arraysPolyVar]}, If[p =!= $Failed, Return[p, Module]]]];
  r = arraysResiduals[arr, rules];
  val = Association[rules];
  Total[Map[With[{rb = r[[arraysBlockBins[#]]]}, If[KeyExistsQ[#, "F"], Total[(#["F"] . rb)^2], rb . #["W"] . rb]] &, arr["Blocks"]]] +
    Total[(((priorKeyValue[#[[1]], Lookup[val, #, 0.] &] - #[[2, 1]])/#[[2, 2]])^2) & /@ arr["Priors"]]];


(* ============================================================
   The symbolic chi^2 and pull rows, written from the arrays.

   A quadratic form r . W . r of some bins is written as a sum of
   squares: with Ws = (W + W^T)/2 (the same form) and its Cholesky factor
   R (upper triangular, Ws = R^T R), r.W.r = Sum_k s_k^2, s = R . r. Each
   s_k is written once, as a collected polynomial in the coordinates:

     s_k = (R.R0)_k - (R.A)_k . C - C . M_k . C - (R.rho)_k,
     M_k = Sum_i R_ki U_i^T q_i U_i   (symmetric),

   so the monomial C_p C_q with p < q has the coefficient 2 M_k,pq. The
   sum of squares is smaller than the double sum over pairs of bins and,
   unlike an explicit quadratic form c0 + b.C + C.F.C, it does not cancel
   along flat directions. If the factor cannot be formed (arraysBlockFactor
   gives $Failed), the form is written as p . W . p with the polynomials
   p_i of the bins themselves: no covariance accepted by checkBlockSigma
   is rejected here.
   ============================================================ *)

(* the Cholesky factor R of the symmetric part of w (w = R^T R as a
   quadratic form), or $Failed. The factor is accepted only if it gives
   the quadratic form in EVERY direction: with G = R^-T ws R^-1 - 1,
   computed with 50 digits from the machine numbers of R and ws, and d
   its Frobenius norm (an upper bound of its largest eigenvalue), the
   error of v.R^T.R.v is at most d relative to itself and d/(1 - d)
   relative to v.ws.v; d must be at most 1e-10. A test on the
   matrix elements (|R^T R - ws| against the largest element) passes a
   factor that is wrong in a weak direction of a badly conditioned matrix
   (correlation 1 - 1e-14: 0.8% on the chi2). The registry's worst block
   has 2e-13; none falls back. *)
arraysBlockFactor[w_] := Module[{ws, r, ri, g},
  If[!MatrixQ[w, NumericQ] || Length[w] === 0, Return[$Failed]];
  ws = (w + Transpose[w])/2;
  r = Quiet[CholeskyDecomposition[ws]];
  If[!(MatrixQ[r, NumericQ] && Dimensions[r] === Dimensions[ws] && FreeQ[r, _Complex]),
    Return[$Failed]];
  (* against the symmetric part of w formed with 50 digits: the average
     of two elements of 1e15 that differ in their last digit is rounded in
     machine numbers, by enough to move a bound by 0.3% *)
  g = Quiet[Check[
    ri = Inverse[SetPrecision[r, 50]];
    Transpose[ri] . With[{wp = SetPrecision[w, 50]}, (wp + Transpose[wp])/2] . ri - IdentityMatrix[Length[ws]],
    $Failed]];
  If[MatrixQ[g, NumericQ] && Norm[N[g], "Frobenius"] <= 1.*^-10, r, $Failed]];

(* the weight of a block b: its factor "F" when the block has one (W = F^T F, formed with more digits than W: the
   block "THE SM INPUTS INTEGRATED OUT"), otherwise its "W". blockFactor: the factor, or $Failed. blockForm: x^T W x of
   a matrix x of rows = bins. blockWeight: W with prec digits. *)
blockFactor[b_Association] := If[KeyExistsQ[b, "F"], b["F"], arraysBlockFactor[b["W"]]];
blockForm[b_Association, x_] := If[KeyExistsQ[b, "F"], With[{y = b["F"] . x}, Transpose[y] . y], Transpose[x] . Normal[b["W"]] . x];
blockWeight[b_Association, prec_] := If[KeyExistsQ[b, "F"],
  With[{f = SetPrecision[b["F"], prec]}, Transpose[f] . f],
  With[{w = SetPrecision[Normal[b["W"]], prec]}, (w + Transpose[w])/2]];
(* the same for the restricted arrays R (arraysRestrict): W r, and r.W.r from r and W r *)
arraysWR[R_Association, r_] := If[KeyExistsQ[R, "F"],
  Normal[R["W"] . r] + Normal[Transpose[R["F"]] . Normal[R["F"] . r]], Normal[R["W"] . r]];
arraysRWR[R_Association, r_, wr_] := If[KeyExistsQ[R, "F"], r . Normal[R["W"] . r] + Total[Normal[R["F"] . r]^2], r . wr];

(* The columns (coordinates) that a numerical matrix uses. On a dense
   copy: Total of a SparseArray matrix can crash the kernel (Wolfram
   15.0.1), so the SparseArrays of the arrays are only read here (Normal,
   Part) and never used in arithmetic.
   The cause: Total[s], Mean[s] and v . s of a machine
   SparseArray matrix s go through the kernel's transposed sparse
   matrix-vector product, whose overflow check reads the 8 bytes before
   its result; when the result starts a page after an unmapped one, the
   kernel dies (exit 139). Also faulty: Total[s, {1}], Total[Transpose[s]],
   Mean[Transpose[s]], complex matrices. Safe: Total[s, {2}], s . v,
   Transpose[s] . v, products with a matrix.
   arraysProject and arraysQuadSupport use this function for the same
   reason. *)
arraysColumns[m_] := With[{d = Normal[m]},
  If[d === {} || Length[First[d]] === 0, {}, Pick[Range[Length[First[d]]], Unitize[Total[Abs[d]]], 1]]];

(* U_i^T q_i U_i of one bin on the coordinates U_i uses: {coordinates,
   dense matrix}, or None without a quadratic part *)
arraysBinQuad[qd_] := If[qd === None, None,
  With[{supp = arraysColumns[qd["U"]]},
    If[supp === {}, None,
      With[{ud = Normal[qd["U"]][[All, supp]]}, {supp, Transpose[ud] . qd["q"] . ud}]]]];

(* arraysPolys[arrays, idx, tm] -- the polynomials (tm . r)_k of the bins
   idx, tm a numerical matrix (rows x bins), each collected in the
   coordinates. Dense arithmetic on the coordinates each row uses.
   linF: None, or a function of the numbers in front of the variables
   that writes the linear part (a symbolic scale: scaleLinearPart). *)
arraysPolys[arr_, idx_List, tm_, linF_ : None] := Module[
  {vars = arr["Variables"], n, aD, ta, c0, quads, rem, k},
  n = Length[vars];
  aD = If[n === 0, ConstantArray[0., {Length[idx], 0}], Normal[arr["A"][[idx]]]];
  ta = tm . aD; c0 = tm . arr["R0"][[idx]];
  quads = arraysBinQuad /@ arr["Quad"][[idx]];
  rem = arr["Remainder"][[idx]];
  Table[Module[{pos, lin, js, quad, rk, i},
    pos = If[n === 0, {}, Pick[Range[n], Unitize[ta[[k]]], 1]];
    lin = Which[pos === {}, 0, linF === None, ta[[k, pos]] . vars[[pos]], True, linF[ta[[k]]]];
    js = Select[Range[Length[idx]], quads[[#]] =!= None && tm[[k, #]] != 0 &];
    quad = If[js === {}, 0,
      Module[{sup = Union @@ (quads[[#, 1]] & /@ js), ns, at, mm, flat, sel, ps, qs, vS, j},
        ns = Length[sup]; at = AssociationThread[sup -> Range[ns]];
        mm = ConstantArray[0., {ns, ns}];
        Do[With[{p = Lookup[at, quads[[j, 1]]]}, mm[[p, p]] += tm[[k, j]] quads[[j, 2]]], {j, js}];
        (* the monomial C_p C_q, p < q, has the coefficient M_pq + M_qp *)
        flat = Flatten[UpperTriangularize[mm + Transpose[mm], 1] + DiagonalMatrix[Diagonal[mm]]];
        sel = Pick[Range[Length[flat]], Unitize[flat], 1];
        If[sel === {}, 0,
          ps = Quotient[sel - 1, ns] + 1; qs = Mod[sel - 1, ns] + 1; vS = vars[[sup]];
          flat[[sel]] . (vS[[ps]] vS[[qs]])]]];
    rk = Total[Table[If[tm[[k, i]] == 0 || rem[[i]] === 0, 0, tm[[k, i]] rem[[i]]],
      {i, Length[idx]}]];
    c0[[k]] - lin - quad - rk], {k, Length[tm]}]];

(* arraysForm[arrays, idx, w] -- the symbolic r . w . r of the bins idx *)
arraysForm[arr_, idx_List, w_, linF_ : None, fac_ : Automatic] := With[{r = If[fac === Automatic, arraysBlockFactor[w], fac]},
  If[r === $Failed,
    With[{p = arraysPolys[arr, idx, IdentityMatrix[Length[idx]], linF]}, p . (w . p)],
    Total[arraysPolys[arr, idx, r, linF]^2]]];

(* arraysSymbolicChi2[arrays] -- lik["Chi2"]: the blocks, then the priors
   (written as AddPriors writes them) *)
arraysSymbolicChi2[arr_Association, linF_ : None] :=
  Total[arraysForm[arr, arraysBlockBins[#], #["W"], linF, blockFactor[#]] & /@ arr["Blocks"]] +
    Total[(((#[[1]] - #[[2, 1]])/#[[2, 2]])^2) & /@ arr["Priors"]];

(* arraysSymbolicBound[arrays] -- an upper bound of the number of terms of
   arraysSymbolicChi2, without forming any U^T q U: for each s_k, the
   coordinates that the bins entering it (R_ki != 0) can bring, linearly
   and in pairs, and the remainders of those bins (what the arrays do not
   hold: terms of degree 3 or more, non-polynomial pieces, products left
   unexpanded by a nonlinear running). A remainder is written as it is
   stored, times a number, as one summand of the row: it is counted as
   that one plus the summands it shows at any depth (the total length of
   its sums), or by a quarter of its LeafCount if that is larger. It
   decides "SymbolicChi2" -> Automatic ($SymbolicChi2MaxTerms). *)
arraysRemainderSize[e_] := If[e === 0, 0,
  Max[1 + Total[Length /@ Cases[e, _Plus, {0, Infinity}]], Ceiling[LeafCount[e]/4]]];
arraysSymbolicBound[arr_Association] := Total[Map[Function[b, Module[
    {idx = arraysBlockBins[b], r, lin, qs, rs, i, k},
    r = blockFactor[b];
    If[r === $Failed, r = ConstantArray[1., {Length[idx], Length[idx]}]];
    lin = If[Length[arr["Variables"]] === 0, Table[{}, {idx}],
            Pick[Range[Length[#]], Unitize[#], 1] & /@ Normal[arr["A"][[idx]]]];
    qs  = Table[With[{qd = arr["Quad"][[i]]}, If[qd === None, {}, arraysColumns[qd["U"]]]], {i, idx}];
    rs  = arraysRemainderSize /@ arr["Remainder"][[idx]];
    Total[Table[With[{js = Flatten[Position[r[[k]], x_ /; x != 0, {1}, Heads -> False]]},
        With[{nl = Length[Union @@ lin[[js]]], nq = Length[Union @@ qs[[js]]]},
          1 + nl + nq (nq + 1)/2 + Total[rs[[js]]]]], {k, Length[r]}]]]], arr["Blocks"]]] + Length[arr["Priors"]];


(* ============================================================
   Pull rows from the arrays.

   lik["PullArrays"] = <|"Rows" -> rows, "Source" -> Automatic | arrays,
   "Pulls" -> "blocks" | "bins"|>. A row is
     <|"Name", "Experiment", "Bins" -> bins of the source arrays,
       "W" -> matrix|>      one observable ("blocks": W = the inverse of
                            its OWN covariance, obsOwnSigma) or one bin
                            ("bins": W = {{1 / its marginal variance}}),
     <|"Name", "Experiment" -> "prior", "Prior" -> symbol -> {mu, sigma}|>.
   Its value at a point is r_bins . W . r_bins, or ((C - mu)/sigma)^2.
   "Source" -> Automatic: the bins are those of lik["Arrays"] (pull rows
   built with the likelihood). After BuildPullTable[lik] the source is a
   set of arrays of its own, rebuilt from the registry as it is at the
   time of that call: the stored chi^2 and arrays of lik are not used for
   it and not changed (as in every replay).
   ============================================================ *)

(* buildPullArrays[datasetDef, arrays, pmode] -- the observable rows, in
   dataset order. Must run inside the build environment (own covariances
   through the accessors). arrays must be the arrays of datasetDef. *)
buildPullArrays[datasetDef_List, arr_Association, pmode_] := Module[{rows},
  (* with the SM inputs integrated out: the blocks of the data set, and each own covariance with its parametric part *)
  rows = Join @@ MapThread[Function[{b, ab}, Module[{expt = b["Experiment"]},
      Join @@ Map[Function[rule, Module[{obs = rule[[1]], bins = Range @@ rule[[2]], sig, names, i},
          sig = obsOwnSigma[obs, expt];
          If[pmode === "bins",
            names = pullBinNames[obs, Length[bins]];
            Table[<|"Name" -> names[[i]], "Experiment" -> expt, "Bins" -> {bins[[i]]},
                    "W" -> smInputsRowWeight[arr, {bins[[i]]}, {{1/sig[[i, i]]}}], "Obs" -> obs, "Bin" -> i|>, {i, Length[bins]}],
            {<|"Name" -> obs, "Experiment" -> expt, "Bins" -> bins,
               "W" -> smInputsRowWeight[arr, bins, safeInverse[sig, ToString[obs] <> "@" <> ToString[expt]]], "Obs" -> obs|>}]]],
        ab["Observables"]]]], {datasetDef, With[{sm = smInputsOf[arr]}, If[sm === None, arr["Blocks"], sm["Blocks"]]]}];
  <|"Rows" -> rows, "Source" -> Automatic, "Pulls" -> pmode|>];

(* the rows of priors (normalized rules symbol -> {mu, sigma}) *)
pullPriorRows[norm_List] := Map[
  <|"Name" -> priorRowName[#[[1]]], "Experiment" -> "prior", "Prior" -> #|> &, norm];

(* arraysPullSymbolic[arrays, rows] -- lik["PullTable"]: per row
   {name, experiment, its chi^2 (symbolic), its value at all coordinates 0} *)
arraysPullSymbolic[arr_Association, rows_List, linF_ : None] := Module[{r0 = arraysResiduals[arr, {}]},
  Map[Function[row, If[KeyExistsQ[row, "Prior"],
      With[{p = row["Prior"]}, {row["Name"], "prior",
        ((p[[1]] - p[[2, 1]])/p[[2, 2]])^2, (p[[2, 1]]/p[[2, 2]])^2}],
      With[{rb = r0[[row["Bins"]]]}, {row["Name"], row["Experiment"],
        arraysForm[arr, row["Bins"], row["W"], linF], rb . row["W"] . rb}]]], rows]];

(* arraysPullValues[arrays, rows, point] -- the value of each row at the
   point (rules, in lists nested to any depth; symbols that are not
   coordinates only matter for prior rows; everything not mentioned is
   0). A symbol given twice takes its FIRST rule, as in expr /. point. *)
(* arraysResidualsAt[arrays, point] -- the residuals of all bins at the
   point (the point as in arraysPullValues) *)
arraysResidualsAt[arr_Association, point_List] := Module[
  {val = Association[Reverse[Flatten[point]]], isC = AssociationThread[arr["Variables"] -> True]},
  arraysResiduals[arr, Select[Normal[val], Lookup[isC, Key[First[#]], False] &]]];
(* pullRowIds[src, rows] -- per pull row {observable, bin or None}, or None (a prior row): from the
   row's keys "Obs", "Bin"; for a row without them, from the bin ranges of the stored
   arrays ("Blocks" -> "Observables" -> {obs -> {first, last}}), so that ConstrainingObs and the bounds
   name such a row the same way *)
pullRowIds[src_, rows_List] := Module[{map = <||>, j},
  If[AssociationQ[src] && ListQ[Lookup[src, "Blocks", None]],
    Scan[Function[blk, Scan[Function[r,
        If[MatchQ[r, _ -> {_Integer, _Integer}],
          Do[map[j] = {r[[1]], j - r[[2, 1]] + 1, r[[2, 2]] - r[[2, 1]] + 1}, {j, r[[2, 1]], r[[2, 2]]}]]],
        Lookup[blk, "Observables", {}]]], src["Blocks"]]];
  Map[Function[row, Which[
      KeyExistsQ[row, "Obs"], {row["Obs"], Lookup[row, "Bin", None]},
      ListQ[Lookup[row, "Bins", None]] && row["Bins"] =!= {} && AllTrue[row["Bins"], KeyExistsQ[map, #] &] &&
        Length[Union[map[#][[1]] & /@ row["Bins"]]] === 1,
        With[{m = map[First[row["Bins"]]]}, {m[[1]], If[Length[row["Bins"]] === 1 && m[[3]] > 1, m[[2]], None]}],
      True, None]], rows]];
(* the label of a pull row without an observable (a prior row, a row of a file not understood) *)
rowNameLabel[row_] := labelString[Lookup[ObsDisplayNames, row["Name"], row["Name"]]];

arraysPullValues[arr_Association, rows_List, point_List] := arraysPullValues[arr, rows, point, arraysResidualsAt[arr, point]];
(* with the residuals r of all bins at the point (arraysResidualsAt), when the caller has them already *)
arraysPullValues[arr_Association, rows_List, point_List, r_List] := Module[
  {val = Association[Reverse[Flatten[point]]]},
  Map[Function[row, If[KeyExistsQ[row, "Prior"],
      With[{p = row["Prior"]}, ((priorKeyValue[p[[1]], Lookup[val, Key[#], 0.] &] - p[[2, 1]])/p[[2, 2]])^2],
      With[{rb = r[[row["Bins"]]]}, rb . row["W"] . rb]]], rows]];

(* the arrays that the rows of a likelihood's "PullArrays" refer to, or
   Missing *)
pullSource[lik_Association] := With[{pa = Lookup[lik, "PullArrays", Missing["NotBuilt"]]},
  If[!AssociationQ[pa], Missing["NotBuilt"],
    If[pa["Source"] === Automatic,
      (* (a model likelihood: the arrays underneath, to which its rows refer) *)
      With[{a = Lookup[lik, "Arrays", Missing["NotBuilt"]]}, If[modelArraysQ[a], a["Under"], a]],
      pa["Source"]]]];


(* ============================================================
   Accessors of the arrays: Chi2Function, Chi2Slice, Chi2QuadraticForm,
   Chi2Gradient, Chi2Hessian. Each takes a LikelihoodObject or its
   Association; an ERROR ("rebuild with BuildLikelihood") when
   lik["Arrays"] is Missing["NotBuilt"] or absent.

   Argument rules, the same for all ("listed" = an element of vars, a
   left-hand side of a rule of a slice, or a key of "Fixed"):
     - a listed variable must be a parameter atom (a symbol, a symbol
       with integer indices, SMP["..."]), else ERROR;
     - listed twice, or both in vars and in "Fixed": ERROR (also when it
       is absent);
     - neither a coordinate of the arrays nor an element of
       lik["Variables"]: ERROR with a "did you mean" hint, unless
       "AllowAbsent" -> True, which ignores it (the chi^2 does not depend
       on it); an element of lik["Variables"] that is not a coordinate is
       accepted silently, the chi^2 does not depend on it either;
     - "Fixed" (rules variable -> real number) for Chi2Function,
       Chi2Gradient and Chi2Hessian only;
     - every coordinate not listed is 0; priors (also on coordinates not
       listed) and remainders are always included.

   The numerical accessors restrict the arrays once (arraysRestrict: the
   columns of the listed coordinates, the fixed values folded in, the
   remainders with the other coordinates substituted and, for the
   derivatives, differentiated with D) and evaluate them with packed
   arrays at each call (arraysPoint). The functions they return stay
   unevaluated unless called with n numbers (f[v1, ..., vn] or
   f[{v1, ..., vn}]). No dense vector or matrix is ever put on the left
   of a SparseArray in a Dot (dense . sparse crashed the kernel, Wolfram
   15.0.1; see buildArrays).
   ============================================================ *)

(* A listed variable must be a parameter atom; an atom whose symbol (or
   head) lives in System` (True, None, All, Infinity, {1, 2}, ...) is
   rejected even though arraysAtomQ would match it. *)
accessorAtomQ[v_] := arraysAtomQ[v] &&
  With[{s = If[AtomQ[v], v, Head[v]]}, Context[s] =!= "System`"];
(* a real number (exact or machine), as a value of "Fixed" or a result *)
accessorRealQ[x_] := NumericQ[x] && TrueQ[Im[x] == 0];
(* what a returned function counts as a number: anything numeric, and the
   infinities and Indeterminate (which are then an ERROR, not unevaluated) *)
accessorNumberQ[x_] := NumericQ[x] || MatchQ[x, _DirectedInfinity | Indeterminate];
accessorArgsQ[l_List, k_Integer] := Length[l] === k &&
  (With[{p = Developer`ToPackedArray[l]}, Developer`PackedArrayQ[p] && ArrayDepth[p] === 1] ||
   VectorQ[l, accessorNumberQ]);

(* ---------- symbols with a value in the session ----------
   Maeli is loaded into Global`, and a likelihood keeps its variables as
   symbols. A variable that is given a value in the session (yy = 0.75, or
   CHl3[1, 1] = 0.02) is then evaluated wherever the likelihood is used:
   without this check a scan in it would return the chi2 at that value
   whatever the argument, without a word. assignedVariables[lik] = {the
   variables with a value ("yy = 0.75"), the numbers that stand where a
   variable was (a text file read while the variable had a value)}. *)
(* a symbol (or name[...]) that evaluates to something else: a number (yy = 0.75), another symbol (yy = zz,
   which would tie two parameters), an expression; its name and value in InputForm (CHq1["ii"] = 0.01) *)
SetAttributes[{heldChangedQ, heldAssignment}, HoldAll];
heldChangedQ[x_] := Hold[x] =!= (Hold @@ {x});
heldAssignment[x_] := ToString[Unevaluated[x], InputForm] <> " = " <> ToString[x, InputForm];
assignedVariables[lik_Association] := Module[{hv, hs},
  hv = If[KeyExistsQ[lik, "Variables"], Extract[lik, Key["Variables"], Hold], Hold[{}]];
  If[!MatchQ[hv, Hold[_List]], hv = Hold[{}]];
  (* the symbol of a symbolic "HiScale", not among the variables *)
  hs = If[AssociationQ[Lookup[lik, "Arrays", None]] && KeyExistsQ[lik["Arrays"], "ScaleSymbol"],
         Extract[lik, {Key["Arrays"], Key["ScaleSymbol"]}, Hold], Hold[None]];
  {DeleteDuplicates[Join[Cases[hv, x : (_Symbol | _Symbol[___]) /; heldChangedQ[x] :> heldAssignment[x], {2}],
                         Cases[hs, x_Symbol /; heldChangedQ[x] :> heldAssignment[x], {1}]]],
   Cases[hv, x : (_Integer | _Real | _Rational | _Complex) :> x, {2}]}];
assignedVariablesCheck[fn_String, lik_Association] := With[{a = assignedVariables[lik]},
  If[a[[1]] =!= {},
    Print["ERROR: ", fn, " -- variable(s) of this likelihood have a value in this session (", StringRiffle[a[[1]], ", "],
          "). The likelihood would use that value instead of the variable (a scan in it would be flat, or two variables ",
          "would be tied). Clear them ",
          "(Clear[name], or name[i, j] =.) and call again."];
    Abort[]];
  If[a[[2]] =!= {},
    Print["ERROR: ", fn, " -- this likelihood has numbers where its variables were (", Short[a[[2]], 2], "): it was ",
          "made, or read from a text file, while those variables had values in the session. Clear them and build or ",
          "import it again."];
    Abort[]]];
(* the coefficient names of Maeli with a value in the session (maeliAssignedCoefficients, Maeli.m): a
   build would put the value into the likelihood in place of the coefficient *)
assignedCoefficientsCheck[fn_String, why_String : "The likelihood would contain that value in place of the symbol."] := With[
  {a = If[ValueQ[maeliCoefficientHeads], maeliAssignedCoefficients[], {}]},
  If[ListQ[a] && a =!= {},
    Print["ERROR: ", fn, " -- coefficient(s) or SM-input shift(s) have a value in this session: ", StringRiffle[a, ", "],
          ". ", why, " Clear them (Clear[CHD], CHl3[1, 1] =., ",
          "Clear[CHl3] for a definition by a pattern) and call again. A definition made before Maeli was loaded is ",
          "already in its data: then load Maeli again in a fresh kernel."];
    Abort[]]];

(* the arrays of lik, or an ERROR *)
accessorArrays[fn_String, lik_Association] := (assignedVariablesCheck[fn, lik]; With[
  {a = Lookup[lik, "Arrays", Missing["NotBuilt"]]},
  If[scaleArraysQ[a],
    Print["ERROR: ", fn, " -- the high scale of this likelihood is the symbol ", a["ScaleSymbol"],
          ": this function needs a likelihood at a number for it. Build it with \"HiScale\" -> number."];
    Abort[]];
  If[modelArraysQ[a],
    Print["ERROR: ", fn, " -- this likelihood is a function of the parameters of a model (\"Model\"): this function ",
          "needs a likelihood in coefficients."];
    Abort[]];
  If[AssociationQ[a], a,
    Print["ERROR: ", fn, " -- this likelihood has no arrays (lik[\"Arrays\"] is ",
          If[KeyExistsQ[lik, "Arrays"], ToString[a, InputForm], "absent"],
          "): rebuild it with BuildLikelihood."];
    Abort[]]]);

(* "bin j of obs at expt (block name)" for bin i of the arrays *)
arraysBinName[blocks_List, i_Integer] := Module[{hit = None, b, o},
  Do[Do[If[o[[2, 1]] <= i <= o[[2, 2]], hit = {b, o}], {o, b["Observables"]}], {b, blocks}];
  If[hit === None, "bin " <> ToString[i],
    "bin " <> ToString[i - hit[[2, 2, 1]] + 1] <> " of " <> ToString[hit[[2, 1]]] <> " at " <>
      ToString[hit[[1]]["Experiment"]] <> " (block " <> ToString[hit[[1]]["Name"]] <> ")"]];

(* accessorResolve[fn, lik, arr, listed, fixed, allowAbsent] -- the
   argument rules above. listed = the variables (or a slice's left-hand
   sides), in order. Returns {cols, cfix, others}: cols = the coordinate
   index of each listed variable, 0 when it is not a coordinate; cfix =
   the "Fixed" values over the coordinates (0. elsewhere); others = the
   rules coordinate -> value (the fixed value or exact 0) for every
   coordinate not listed. *)
accessorResolve[fn_String, lik_Association, arr_Association, listed_List, fixedRaw_,
                allowAbsent_] := Module[
  {coords = arr["Variables"], fixed, known, all, bad, dup, unknown, pos, cfix, cols, hint},
  If[!BooleanQ[allowAbsent],
    Print["ERROR: ", fn, " -- \"AllowAbsent\" must be True or False; got ",
          ToString[allowAbsent, InputForm], "."];
    Abort[]];
  fixed = Which[
    AssociationQ[fixedRaw], Normal[fixedRaw],
    ListQ[fixedRaw] && AllTrue[fixedRaw, MatchQ[#, _Rule | _RuleDelayed] &], fixedRaw,
    True,
      Print["ERROR: ", fn, " -- \"Fixed\" must be a list of rules variable -> real number; got ",
            ToString[Short[InputForm[fixedRaw], 3]], "."];
      Abort[]];
  known = AssociationThread[Union[coords, Lookup[lik, "Variables", {}]] -> True];
  all = Join[listed, First /@ fixed];
  bad = Select[all, !(KeyExistsQ[known, #] || accessorAtomQ[#]) &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- not parameter atoms (a symbol, a symbol with integer indices, ",
          "or SMP[\"...\"]): ", ToString[bad, InputForm], "."];
    Abort[]];
  dup = Select[Tally[all], #[[2]] > 1 &][[All, 1]];
  If[dup =!= {},
    Print["ERROR: ", fn, " -- listed more than once (in the variables, or both there and in ",
          "\"Fixed\"): ", ToString[dup, InputForm], "."];
    Abort[]];
  unknown = Select[all, !KeyExistsQ[known, #] &];
  If[unknown =!= {} && !allowAbsent,
    hint[v_] := absentHint[v, Keys[known]];
    smInputsGoneCheck[fn, lik, unknown];
    Print["ERROR: ", fn, " -- not variables of this likelihood: ",
          StringRiffle[(ToString[#, InputForm] <> hint[#]) & /@ unknown, ", "],
          ". \"AllowAbsent\" -> True ignores them (the chi2 does not depend on them)."];
    Abort[]];
  bad = Select[fixed, !accessorRealQ[#[[2]]] &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- the values of \"Fixed\" must be real numbers; got ",
          ToString[bad, InputForm], "."];
    Abort[]];
  pos = AssociationThread[coords -> Range[Length[coords]]];
  cols = Lookup[pos, listed, 0];
  (* the fixed values of coordinates (a fixed absent variable does nothing) *)
  fixed = Association[(#[[1]] -> Re[N[#[[2]]]]) & /@ Select[fixed, KeyExistsQ[pos, #[[1]]] &]];
  cfix = ConstantArray[0., Length[coords]];
  KeyValueMap[(cfix[[pos[#1]]] = #2) &, fixed];
  {cols, Developer`ToPackedArray[cfix],
   (# -> Lookup[fixed, #, 0]) & /@ coords[[Complement[Range[Length[coords]], cols]]]}];

(* arraysRestrict[arr, cols, cfix, others, order, fn] -- the arrays for
   the coordinates cols (v = their values; cols without zeros), with the
   coordinates fixed by cfix folded in once (with
   c = U_v v + u_f, A C_fixed and u_f.q.u_f go into R0, 2 u_f.q.U_v into
   the linear part) and every other coordinate at 0:
     r = R0 - A . v - Seg . ((U . v) (Q . U . v)) - rho(v)
   "U" stacks the U_v of the bins whose slots depend on v, "Q" holds the
   symmetric parts of their q_i (block-diagonal), "Seg" (bins x slots)
   sums the slots of each bin; "W" = the symmetric parts of the W_b
   (block-diagonal). "Rem": per remainder that is not a real number at
   this restriction, <|"Bin", "Vars" (the listed variables it depends
   on), "Idx" (their positions in v), "Value", "Grad", "Hess"|> (the
   derivatives taken with D once, up to order); a remainder that is a
   real number is folded into R0. "PriorIdx", "PriorMu", "PriorSig" =
   the priors on v (duplicates kept); "PriorConst" = the value of every
   other prior. *)
arraysRestrict[arr_Association, cols_List, cfix_List, others_List, order_Integer,
               fn_String] := Module[
  {nb = Length[arr["R0"]], n = Length[arr["Variables"]], kp = Length[cols], vars,
   fixedQ, r0, aP, corr = {}, off = 0, uList, qPos, qVal, slots, sown,
   w, wf, sub, colPos, idxPos, rem = {}, pIdx = {}, pMu = {}, pSig = {}, pConst = 0., a, i,
   cRows = {}, cOff = {}, cMu = {}, cSig = {}},
  vars = arr["Variables"][[cols]];
  fixedQ = AnyTrue[cfix, # != 0 &];
  r0 = Developer`ToPackedArray[N[arr["R0"]]];
  If[nb > 0 && n > 0 && fixedQ, r0 = r0 - Normal[arr["A"] . cfix]];
  aP = If[nb === 0 || n === 0, SparseArray[{}, {nb, kp}, 0.], arr["A"][[All, cols]]];
  (* "Q" and "Seg" are assembled once, from the positions and values of
     all bins (one Band rule per bin took 0.74 s of 0.93 s on the Future
     LHC + FCC-ee bundle) *)
  sown = Last[Reap[
    Do[With[{qd = arr["Quad"][[i]]}, If[AssociationQ[qd],
      Module[{qs = (qd["q"] + Transpose[qd["q"]])/2, s = Length[qd["q"]], uf, uv},
        uv = qd["U"][[All, cols]];
        If[fixedQ,
          uf = Normal[qd["U"] . cfix];
          r0[[i]] -= uf . qs . uf;
          If[kp > 0, AppendTo[corr, i -> 2 Normal[Transpose[uv] . (qs . uf)]]]];
        If[kp > 0 && Length[uv["NonzeroPositions"]] > 0,
          Sow[{i, off + 1, off + s}, "slot"];
          Sow[uv, "u"];
          Sow[Tuples[Range[off + 1, off + s], 2], "qpos"];
          Sow[Flatten[N[qs]], "qval"];
          off += s]]]], {i, nb}],
    {"slot", "u", "qpos", "qval"}]];
  {slots, uList, qPos, qVal} = If[# === {}, {}, First[#]] & /@ sown;
  If[corr =!= {},
    aP = aP + SparseArray[Flatten[Function[c, Table[{c[[1]], a} -> c[[2, a]], {a, kp}]] /@ corr],
                          {nb, kp}, 0.]];
  (* each bin belongs to one block: the positions of the blocks are disjoint *)
  With[{big = Function[{bl, get}, If[nb === 0 || bl === {}, SparseArray[{}, {nb, nb}, 0.],
      SparseArray[
        (Join @@ Map[Tuples[Join @@ (Range @@@ Values[#["Observables"]]), 2] &, bl]) ->
          (Join @@ Map[Flatten[N[get[#]]] &, bl]),
        {nb, nb}, 0.]]]},
    w = big[Select[arr["Blocks"], !KeyExistsQ[#, "F"] &], (#["W"] + Transpose[#["W"]])/2 &];
    (* the blocks that carry a factor: F instead of W (arraysWR, arraysRWR) *)
    wf = With[{bl = Select[arr["Blocks"], KeyExistsQ[#, "F"] &]}, If[bl === {}, None, big[bl, #["F"] &]]]];

  (* the remainders: the other coordinates substituted, then D *)
  sub = Dispatch[others];
  colPos = AssociationThread[vars -> Range[kp]];
  Do[With[{rho = arr["Remainder"][[i]]}, If[rho =!= 0,
    Module[{e = Quiet[rho /. sub], loc, ph, es, g = None, h = None, formable},
      loc = Select[vars, !FreeQ[e, #] &];
      (* the remainder in the placeholders of arraysSeal before its derivatives are taken, the names kept for the
         messages: the replacement in the derivatives afterwards would take most of the time of a Hessian of the exact
         parametric SM (11 of 13 s) *)
      ph = Array[arraysArg, Length[loc]];
      es = e /. Thread[loc -> ph];
      formable[d_, what_] := If[!FreeQ[d, Derivative | D],
        Print["ERROR: ", fn, " -- the ", what, " of the remainder of ",
              arraysBinName[arr["Blocks"], i], " with respect to ", ToString[loc, InputForm],
              " cannot be formed: ", ToString[Short[InputForm[d /. Thread[ph -> loc]], 3]], "."];
        Abort[]];
      If[order >= 1 && loc =!= {}, g = D[es, {ph}]; formable[g, "first derivative"]];
      If[order >= 2 && loc =!= {}, h = D[es, {ph, 2}]; formable[h, "second derivative"]];
      If[loc === {} && accessorRealQ[e],
        r0[[i]] -= Re[N[e]],
        AppendTo[rem, <|"Bin" -> i, "Vars" -> ph, "Names" -> (ToString[#, InputForm] & /@ loc), "Idx" -> Lookup[colPos, loc],
                        "Value" -> es, "Grad" -> g, "Hess" -> h|>]]]]], {i, nb}];

  (* the priors: on v, or a constant *)
  idxPos = AssociationThread[cols -> Range[kp]];
  colPos = AssociationThread[arr["Variables"] -> Range[n]];
  Scan[Function[p, If[!priorComboQ[p[[1]]], With[{c = Lookup[colPos, p[[1]], 0]},
    If[KeyExistsQ[idxPos, c],
      AppendTo[pIdx, idxPos[c]]; AppendTo[pMu, N[p[[2, 1]]]]; AppendTo[pSig, N[p[[2, 2]]]],
      pConst += ((If[c > 0, cfix[[c]], 0.] - p[[2, 1]])/p[[2, 2]])^2]]]], arr["Priors"]];
  (* the priors on a combination: a row of coefficients over v, the fixed coordinates in an offset; one on fixed
     coordinates only is a constant *)
  Scan[Function[p, If[priorComboQ[p[[1]]], Module[{row = ConstantArray[0., kp], o = 0., cc},
    Scan[Function[t, cc = Lookup[colPos, t[[1]], 0];
        If[KeyExistsQ[idxPos, cc], row[[idxPos[cc]]] += N[t[[2]]], o += N[t[[2]]] If[cc > 0, cfix[[cc]], 0.]]],
      priorTerms[p[[1]]]];
    If[AllTrue[row, # == 0 &],
      pConst += ((o - p[[2, 1]])/p[[2, 2]])^2,
      AppendTo[cRows, row]; AppendTo[cOff, o]; AppendTo[cMu, N[p[[2, 1]]]]; AppendTo[cSig, N[p[[2, 2]]]]]]]],
    arr["Priors"]];

  <|"N" -> kp, "Vars" -> vars, "R0" -> r0, "A" -> aP,
    "U" -> If[uList === {}, SparseArray[{}, {0, kp}, 0.], SparseArray[Join @@ uList, {off, kp}, 0.]],
    "Q" -> If[qPos === {}, SparseArray[{}, {off, off}, 0.],
             SparseArray[(Join @@ qPos) -> (Join @@ qVal), {off, off}, 0.]],
    "Seg" -> If[slots === {}, SparseArray[{}, {nb, off}, 0.],
               SparseArray[(Join @@ Map[Thread[{#[[1]], Range[#[[2]], #[[3]]]}] &, slots]) -> 1.,
                           {nb, off}, 0.]],
    "Slots" -> slots, "W" -> w, If[wf === None, {}, "F" -> wf], "Rem" -> rem,
    "PriorIdx" -> pIdx, "PriorMu" -> Developer`ToPackedArray[pMu],
    "PriorSig" -> Developer`ToPackedArray[pSig], "PriorConst" -> N[pConst],
    "PriorCombo" -> <|"P" -> If[cRows === {}, SparseArray[{}, {0, kp}, 0.], SparseArray[cRows]],
                      "Off" -> Developer`ToPackedArray[N[cOff]], "Mu" -> Developer`ToPackedArray[N[cMu]],
                      "Sig" -> Developer`ToPackedArray[N[cSig]]|>,
    "Blocks" -> arr["Blocks"]|>];

(* arraysPoint[R, v, order, fn] -- the restricted arrays R at v (packed
   reals): "Chi2", and for order >= 1 the parts of the gradient, for
   order >= 2 those of the Hessian (W the symmetric part):
     J = A + 2 (U v)^T Q U + d rho          (rows: bins)
     gradient = -2 J^T W r + priors
     Hessian  = 2 J^T W J - 4 Sum_i (W r)_i U_i^T q_i U_i
                - 2 Sum_i (W r)_i d^2 rho_i + priors.
   A remainder or one of its derivatives that is not a real number at v
   is an ERROR naming the bin and the point. *)
arraysPoint[R_Association, v_List, order_Integer, fn_String] := Module[
  {nb = Length[R["R0"]], kp = R["N"], quadQ = R["Slots"] =!= {}, lin, u, qu, quad, remV, rem,
   r, wr, chi2, la, out, gRem, hRem, jRem, j, gPrior, hPrior, bad,
   cmb = Lookup[R, "PriorCombo", None], comboQ, cz},
  comboQ = AssociationQ[cmb] && Length[cmb["Mu"]] > 0;
  bad[e_, what_, val_] := (
    Print["ERROR: ", fn, " -- the ", what, " of the remainder of ", arraysBinName[R["Blocks"], e["Bin"]],
          " is not a real number at ", arraysPointString[Lookup[e, "Names", e["Vars"]], v[[e["Idx"]]]],
          " (the other coordinates fixed or 0): ", ToString[Short[InputForm[val], 3]], "."];
    Abort[]);
  rem = Map[Function[e, With[{sub = Thread[e["Vars"] -> v[[e["Idx"]]]]},
    Module[{val = Quiet[e["Value"] /. sub], g = {}, h = {{}}},
      If[!accessorRealQ[val], bad[e, "value", val]];
      If[order >= 1 && e["Grad"] =!= None,
        g = Quiet[e["Grad"] /. sub];
        If[!VectorQ[g, accessorRealQ], bad[e, "first derivative", g]]];
      If[order >= 2 && e["Hess"] =!= None,
        h = Quiet[e["Hess"] /. sub];
        If[!MatrixQ[h, accessorRealQ], bad[e, "second derivative", h]]];
      {Re[N[val]], Re[N[g]], Re[N[h]]}]]], R["Rem"]];
  remV = ConstantArray[0., nb];
  MapThread[(remV[[#1["Bin"]]] = #2[[1]]) &, {R["Rem"], rem}];
  lin = If[kp === 0 || nb === 0, 0., Normal[R["A"] . v]];
  {u, qu} = If[quadQ, With[{x = Normal[R["U"] . v]}, {x, Normal[R["Q"] . x]}], {{}, {}}];
  quad = If[quadQ, Normal[R["Seg"] . (u qu)], 0.];
  r = R["R0"] - lin - quad - remV;
  (* order -1 ("Profile"): the residual vector, for the whitened residual of a stable solve *)
  If[order === -1, Return[If[nb === 0, {}, r], Module]];
  wr = If[nb === 0, {}, arraysWR[R, r]];
  chi2 = If[nb === 0, 0., arraysRWR[R, r, wr]] + R["PriorConst"] +
    Total[((v[[R["PriorIdx"]]] - R["PriorMu"])/R["PriorSig"])^2];
  If[comboQ, cz = (Normal[cmb["P"] . v] + cmb["Off"] - cmb["Mu"])/cmb["Sig"]; chi2 += Total[cz^2]];
  out = <|"Chi2" -> chi2|>;
  If[order >= 1,
    la = If[quadQ, Normal[Transpose[R["Seg"]] . wr], {}];   (* each slot's (W r) *)
    gRem = ConstantArray[0., kp];
    MapThread[If[#1["Grad"] =!= None, gRem[[#1["Idx"]]] += wr[[#1["Bin"]]] #2[[2]]] &, {R["Rem"], rem}];
    gPrior = ConstantArray[0., kp];
    MapThread[(gPrior[[#1]] += 2 (v[[#1]] - #2)/#3^2) &, {R["PriorIdx"], R["PriorMu"], R["PriorSig"]}];
    If[comboQ, gPrior += 2 Normal[Transpose[cmb["P"]] . (cz/cmb["Sig"])]];
    out["Gradient"] = <|
      "Data"  -> If[nb === 0 || kp === 0, ConstantArray[0., kp],
                   -2 (Normal[Transpose[R["A"]] . wr] +
                       If[quadQ, 2 Normal[Transpose[R["U"]] . (qu la)], 0.] + gRem)],
      "Prior" -> gPrior|>];
  If[order >= 2,
    jRem = SparseArray[Flatten[MapThread[If[#1["Grad"] === None, {},
        Thread[Thread[{#1["Bin"], #1["Idx"]}] -> #2[[2]]]] &, {R["Rem"], rem}]], {nb, kp}, 0.];
    j = R["A"] + jRem + If[quadQ, 2 R["Seg"] . (DiagonalMatrix[SparseArray[qu]] . R["U"]), 0.];
    hRem = ConstantArray[0., {kp, kp}];
    MapThread[If[#1["Hess"] =!= None,
      hRem[[#1["Idx"], #1["Idx"]]] += -2 wr[[#1["Bin"]]] #2[[3]]] &, {R["Rem"], rem}];
    hPrior = ConstantArray[0., {kp, kp}];
    MapThread[(hPrior[[#1, #1]] += 2/#2^2) &, {R["PriorIdx"], R["PriorSig"]}];
    If[comboQ, hPrior += 2 Normal[Transpose[cmb["P"]] . (DiagonalMatrix[SparseArray[1/cmb["Sig"]^2]] . cmb["P"])]];
    out["Hessian"] = <|
      "GaussNewton" -> If[nb === 0 || kp === 0, ConstantArray[0., {kp, kp}],
                          2 Normal[Transpose[j] . (R["W"] . j)] +
                            If[KeyExistsQ[R, "F"], With[{fj = R["F"] . j}, 2 Normal[Transpose[fj] . fj]], 0.]],
      "Quad"        -> If[quadQ, -4 Normal[Transpose[R["U"]] .
                            (DiagonalMatrix[SparseArray[la]] . (R["Q"] . R["U"]))],
                          ConstantArray[0., {kp, kp}]],
      "Remainder"   -> hRem,
      "Prior"       -> hPrior|>];
  out];

(* the function returned by Chi2Function / Chi2Gradient / Chi2Hessian:
   order 0, 1, 2 = value, gradient, Hessian of the restricted arrays R,
   for the k listed variables (present = the positions of those that are
   coordinates). Unevaluated unless called with k numbers. *)
accessorRun[fn_String, R_Association, present_List, order_Integer, k_Integer, l_List] := Module[
  {x = N[Developer`ToPackedArray[l]], pt, res},
  If[!Developer`PackedArrayQ[x, Real],
    If[VectorQ[x, accessorRealQ], x = Developer`ToPackedArray[Re[x]],
      Print["ERROR: ", fn, " -- the values must be real, finite numbers; got ",
            ToString[Short[InputForm[l], 3]], "."];
      Abort[]]];
  pt = arraysPoint[R, x[[present]], order, fn];
  accessorRealCheck[fn, R, order, pt, R["Vars"], x[[present]]];
  res = Switch[order,
    0, pt["Chi2"],
    1, res = ConstantArray[0., k];
       If[present =!= {}, res[[present]] = Total[Values[pt["Gradient"]]]];
       res,
    2, res = ConstantArray[0., {k, k}];
       If[present =!= {}, res[[present, present]] =
         With[{hm = Total[Values[pt["Hessian"]]]}, (hm + Transpose[hm])/2]];
       res];
  (* the point is formatted only for the ERROR: building the string would
     take most of the time of a call with many coordinates *)
  If[accessorRealQ1[res], Re[res],
    accessorRealResult[fn, R, {"chi2", "gradient", "Hessian"}[[order + 1]],
      arraysPointString[R["Vars"], x[[present]]], res]]];

(* accessorRealCheck[fn, R, order, pt, names, values] -- the gradient and the Hessian only where the chi2 (and, for the
   Hessian, the gradient) of the arrays is real: a complex prediction ("MW" -> I CHD) would give a real Hessian from a
   complex chi2 (also for the likelihood under a model) *)
accessorRealCheck[fn_String, R_Association, order_Integer, pt_Association, names_, x_] := If[order >= 1,
  If[!accessorRealQ1[pt["Chi2"]], accessorRealResult[fn, R, "chi2", arraysPointString[names, x], pt["Chi2"]]];
  If[order === 2 && !accessorRealQ1[Total[Values[pt["Gradient"]]]],
    accessorRealResult[fn, R, "gradient", arraysPointString[names, x], Total[Values[pt["Gradient"]]]]]];
(* accessorRealResult[fn, R, what, point, res] -- a result of a numerical
   accessor (a number, vector or matrix): returned with its real parts if
   every entry is a real, finite number (an exactly zero imaginary part
   is dropped), else an ERROR naming the bins whose restricted arrays R
   hold a number that is not real (a complex coefficient). *)
accessorRealQ1[x_] := Which[
  Developer`PackedArrayQ[x, Real], True,     (* packed machine reals: real and finite *)
  ListQ[x], AllTrue[x, accessorRealQ1],
  True, accessorRealQ[x]];
accessorRealResult[fn_String, R_Association, what_String, point_, res_] := Module[{bad},
  If[accessorRealQ1[res], Return[Re[res], Module]];
  bad = arraysNonRealBins[R];
  Print["ERROR: ", fn, " -- the ", what, " is not a real, finite number",
        If[point === None, "", " at " <> If[StringQ[point], point, ToString[point, InputForm]] <>
          " (the other coordinates fixed or 0)"], ": ", ToString[Short[InputForm[res], 3]], ".",
        If[bad === {}, "",
          " The arrays of " <> StringRiffle[arraysBinName[R["Blocks"], #] & /@ Take[bad, UpTo[3]], ", "] <>
          If[Length[bad] > 3, " (and " <> ToString[Length[bad] - 3] <> " more bins)", ""] <>
          " hold a number that is not real (a complex coefficient)."]];
  Abort[]];

(* arraysNonRealBins[R] -- the bins whose restricted arrays (R0, row of A,
   the U and q of their slots, their block's W) hold a number that is not
   real; for the ERROR of accessorRealResult only. *)
arraysNonRealBins[R_Association] := Module[{realQ, bad},
  realQ[m_] := AllTrue[Flatten[{Normal[m]}], accessorRealQ];
  bad = Select[Range[Length[R["R0"]]], !realQ[R["R0"][[#]]] || !realQ[R["A"][[#]]] &];
  bad = Join[bad, First /@ Select[R["Slots"], !realQ[R["U"][[#[[2]] ;; #[[3]]]]] ||
                                              !realQ[R["Q"][[#[[2]] ;; #[[3]], #[[2]] ;; #[[3]]]]] &]];
  bad = Join[bad, Join @@ Map[If[realQ[#["W"]], {}, Join @@ (Range @@@ Values[#["Observables"]])] &,
                              R["Blocks"]]];
  Union[bad]];

(* MaeliFunction[data] -- what Chi2Function, Chi2Gradient and Chi2Hessian
   return: an expression that carries the restricted arrays, with f[v1,
   ..., vk] and f[{v1, ..., vk}] defined for k numbers and unevaluated
   otherwise. It is an expression and not a symbol with definitions, so
   it is freed with the last reference to it: a symbol made in a Module
   and returned is never removed, which kept the arrays of every function
   ever made (8.6 MB each on the Future LHC + FCC-ee bundle).
   Shown as MaeliFunction[name, <k variables>]. *)
MaeliFunction[d_Association][l_List] /; accessorArgsQ[l, d["K"]] := maeliThreads[
  Which[KeyExistsQ[d, "ProfileGroup"], profileGroupRun[d, l], KeyExistsQ[d, "Model"], modelRun[d, l], KeyExistsQ[d, "Scale"], scaleRun[d, l],
        KeyExistsQ[d, "ModelScale"], modelScaleRun[d, l],
        True, accessorRun[d["Fn"], d["R"], d["Present"], d["Order"], d["K"], l]]];
MaeliFunction[d_Association][l___] /; accessorArgsQ[{l}, d["K"]] := maeliThreads[
  Which[KeyExistsQ[d, "ProfileGroup"], profileGroupRun[d, {l}], KeyExistsQ[d, "Model"], modelRun[d, {l}], KeyExistsQ[d, "Scale"], scaleRun[d, {l}],
        KeyExistsQ[d, "ModelScale"], modelScaleRun[d, {l}],
        True, accessorRun[d["Fn"], d["R"], d["Present"], d["Order"], d["K"], {l}]]];
Format[MaeliFunction[d_Association]] := Row[{"MaeliFunction[", d["Fn"], ", <", d["K"],
  If[d["K"] === 1, " variable", " variables"],
  If[KeyExistsQ[d, "ProfileGroup"] && d["ProfileGroup"]["NU"] > 0, ", " <> ToString[d["ProfileGroup"]["NU"]] <> " profiled", ""], ">]"}];
(* Print in a script (kernel -script) uses ScriptForm: the same short form there;
   InputForm and FullForm stay the whole data *)
Format[MaeliFunction[d_Association], ScriptForm] := "MaeliFunction[" <> ToString[d["Fn"]] <> ", <" <>
  ToString[d["K"]] <> If[d["K"] === 1, " variable", " variables"] <>
  If[KeyExistsQ[d, "ProfileGroup"] && d["ProfileGroup"]["NU"] > 0, ", " <> ToString[d["ProfileGroup"]["NU"]] <> " profiled", ""] <> ">]";
arraysCallable[fn_String, R_Association, present_List, order_Integer, k_Integer] :=
  MaeliFunction[<|"Fn" -> fn, "R" -> arraysSeal[R], "Present" -> present, "Order" -> order, "K" -> k|>];

(* arraysSeal[R] -- the restricted arrays as a function object carries
   them: no coordinate symbol is left in them. The variables of each
   remainder (and of its derivatives) are replaced by the placeholders
   arraysArg[1], arraysArg[2], ..., and the names are kept as strings, for
   the messages only. Otherwise a replacement or a Block that the user
   applies to a call of the function would act inside its data too:
   f[2 a] /. a -> 0.4 would give the value at 0.4 instead of 0.8.
   arraysArg has no definitions. *)
arraysSeal[R_Association] := <|R,
  "Vars" -> (ToString[#, InputForm] & /@ R["Vars"]),
  "Rem" -> Map[Function[e, If[KeyExistsQ[e, "Names"], e,     (* made in the placeholders by arraysRestrict *)
    With[{ph = Array[arraysArg, Length[e["Vars"]]]},
      With[{sub = Thread[e["Vars"] -> ph]},
        <|e, "Names" -> (ToString[#, InputForm] & /@ e["Vars"]), "Vars" -> ph,
          "Value" -> (e["Value"] /. sub), "Grad" -> (e["Grad"] /. sub), "Hess" -> (e["Hess"] /. sub)|>]]]],
    R["Rem"]]|>;
(* "{name -> value, ...}" for a message: names as strings or as symbols *)
arraysPointString[names_List, vals_List] := "{" <> StringRiffle[
  MapThread[If[StringQ[#1], #1, ToString[#1, InputForm]] <> " -> " <> ToString[#2, InputForm] &, {names, vals}],
  ", "] <> "}";

(* the common part of Chi2Function, Chi2Gradient and Chi2Hessian *)
(* a model likelihood: the function of its parameters (block "MODELS") *)
accessorFunction[fn_String, lik0_Association, vars_List, fixed_, allowAbsent_, order_Integer] /; modelLikQ[lik0] :=
  modelFunction[fn, lik0, vars, fixed, allowAbsent, order];
accessorFunction[fn_String, lik0_Association, vars_List, fixed_, allowAbsent_, order_Integer] /; scaleLikQ[lik0] :=
  With[{sym = lik0["Arrays"]["ScaleSymbol"]},
    If[MemberQ[vars, sym],
      (* the scale among the variables: the direct route; the derivatives
         with respect to it from the differentiated series *)
      scaleFunction[fn, lik0, vars, fixed, allowAbsent, order],
      accessorFunction[fn, scalePrep[fn, lik0, fixed], vars, fixed, allowAbsent, order]]];
accessorFunction[fn_String, lik_Association, vars_List, fixed_, allowAbsent_, order_Integer] := Module[
  {arr = accessorArrays[fn, lik], cols, cfix, others, present},
  {cols, cfix, others} = accessorResolve[fn, lik, arr, vars, fixed, allowAbsent];
  present = Flatten[Position[cols, _?Positive, {1}, Heads -> False]];
  arraysCallable[fn, arraysRestrict[arr, cols[[present]], cfix, others, order, fn],
                 present, order, Length[vars]]];

(* ---------- the optional point ----------
   Chi2Function, Chi2Gradient and Chi2Hessian take the values of the listed
   variables as a third argument: Chi2Function[lik, vars, {v1, ..., vn}] is
   Chi2Function[lik, vars][{v1, ..., vn}], the number, vector or matrix
   there. With a symbol among the values it stays that (unevaluated) call
   until they are numbers.
   accessorPointQ[p, vars]: is the third argument p a point, and not a list
   of options? ({} is one; a rule for a listed variable, {CHD -> 0.1}, is
   taken for a point, to get the ERROR below and not one on option names.)
   accessorPointCheck: n values, each a real, finite number or an expression
   that can become one, else an ERROR. *)
accessorPointQ[p_, vars_List] := ListQ[p] && (!OptionQ[p] ||
  AnyTrue[Flatten[{p}], MatchQ[#, _Rule | _RuleDelayed] && MemberQ[vars, First[#]] &]);
accessorPointCheck[fn_String, p_List, vars_List] := Module[{bad, i},
  If[MemberQ[p, _Rule | _RuleDelayed],
    Print["ERROR: ", fn, " -- the point ", ToString[Short[InputForm[p], 3]], " has rules: give the values alone, in the ",
          "order of the variables, ", fn, "[lik, {", StringRiffle[Table["v" <> ToString[i], {i, Min[2, Length[vars]]}], ", "],
          If[Length[vars] > 2, ", ...", ""], "}, {number, ...}]."];
    Abort[]];
  If[Length[p] =!= Length[vars],
    Print["ERROR: ", fn, " -- the point has ", Length[p], " value(s) for ", Length[vars], " variable(s) ",
          ToString[Short[InputForm[vars], 3]], ": give one value for each, in that order."];
    Abort[]];
  bad = Select[p, MatchQ[#, _List | _String | _Association | True | False | None | Null] ||
                  (accessorNumberQ[#] && !accessorRealQ[#]) &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- the values must be real, finite numbers; got ", ToString[Short[InputForm[bad], 3]], "."];
    Abort[]]];

(* Chi2Function[lik, vars, "Fixed" -> rules, "AllowAbsent" -> False] --
   PUBLIC. A function f of the listed variables:
   f[v1, ..., vn] or f[{v1, ..., vn}] is the chi^2 with vars at those
   values, the "Fixed" ones at theirs and every other coordinate at 0
   (priors and remainders included). Unevaluated unless called with n
   numbers; an ERROR if they are not all real and finite, and an ERROR
   naming the bin if a remainder is not a real number there.
   Chi2Function[lik, vars, point, opts]: the value at the point. *)
Options[Chi2Function] = {"Fixed" -> {}, "AllowAbsent" -> False, "Profile" -> None, "Details" -> False};
Chi2Function[LikelihoodObject[asc_Association], rest___] := Chi2Function[asc, rest];
Chi2Function[lik_Association, vars_List, p_List, opts : OptionsPattern[]] /; accessorPointQ[p, vars] :=
  (accessorPointCheck["Chi2Function", p, vars]; Chi2Function[lik, vars, opts][p]);
Chi2Function[lik_Association, vars_List, opts : OptionsPattern[]] /;
  checkOptionNames[Chi2Function, Hold[{opts}], Keys[Options[Chi2Function]]] :=
  If[OptionValue["Profile"] === None && OptionValue["Details"] === False,
    accessorFunction["Chi2Function", lik, vars, OptionValue["Fixed"], OptionValue["AllowAbsent"], 0],
    profileFunction["Chi2Function", lik, vars, OptionValue["Fixed"], OptionValue["AllowAbsent"], 0, OptionValue["Profile"],
                    OptionValue["Details"]]];
Chi2Function[args___] := (
  Print["ERROR: Chi2Function -- expected Chi2Function[lik, {variables}, opts] or Chi2Function[lik, {variables}, {values}, opts]; ",
        "got arguments with heads ",
        ToString[Head /@ {args}, InputForm], "."];
  Abort[]);

(* Chi2Gradient[lik, vars, opts], Chi2Hessian[lik, vars, opts] -- PUBLIC.
   Functions like those of Chi2Function giving the
   vector d chi^2/d v_a and the matrix d^2 chi^2/d v_a d v_b (the full
   Hessian, not only 2 J^T W J) at the point, the other coordinates at 0
   or fixed. A remainder derivative that cannot be formed is an ERROR
   when the function is made; one that is not a real number at the point
   is an ERROR at the call. With a point: the vector or matrix there.
   Chi2Hessian WITHOUT a point returns the matrix itself, not a function,
   when the chi^2 is quadratic in the listed variables (constantHessianQ:
   the Hessian is the same everywhere); with a point it then returns that
   same matrix. *)
Options[Chi2Gradient] = {"Fixed" -> {}, "AllowAbsent" -> False, "Profile" -> None};
Options[Chi2Hessian] = {"Fixed" -> {}, "AllowAbsent" -> False};
Chi2Gradient[LikelihoodObject[asc_Association], rest___] := Chi2Gradient[asc, rest];
Chi2Gradient[lik_Association, vars_List, p_List, opts : OptionsPattern[]] /; accessorPointQ[p, vars] :=
  (accessorPointCheck["Chi2Gradient", p, vars]; Chi2Gradient[lik, vars, opts][p]);
Chi2Gradient[lik_Association, vars_List, opts : OptionsPattern[]] /;
  checkOptionNames[Chi2Gradient, Hold[{opts}], Keys[Options[Chi2Gradient]]] :=
  If[OptionValue["Profile"] === None,
    accessorFunction["Chi2Gradient", lik, vars, OptionValue["Fixed"], OptionValue["AllowAbsent"], 1],
    profileFunction["Chi2Gradient", lik, vars, OptionValue["Fixed"], OptionValue["AllowAbsent"], 1, OptionValue["Profile"], False]];
Chi2Gradient[args___] := (
  Print["ERROR: Chi2Gradient -- expected Chi2Gradient[lik, {variables}, opts] or Chi2Gradient[lik, {variables}, {values}, opts]; ",
        "got arguments with heads ",
        ToString[Head /@ {args}, InputForm], "."];
  Abort[]);
(* ---------- "Profile": variables minimized over at every point ----------
   Chi2Function[lik, vars, "Profile" -> ps] and Chi2Gradient[...], and the planes of DeltaChi2 / DeltaChi2Plot: at each
   point x of the listed variables the chi^2 is minimized over the profiled variables ps. The chi^2 must be quadratic in
   ps with a Hessian 2 F that does not depend on x: every profiled variable enters the predictions linearly (no
   quadratic term, no remainder, not run with the coefficients, not a parameter of a model), else an ERROR. Then
     chi2_prof(x) = chi2(x, pstar(x)),  pstar(x) = the least-squares solve of |w(x) - J p|^2 (profileSolveAt),
   w the whitened residual at p = 0, J the whitened response of ps (its singular-value decomposition formed once,
   profileInverse); one residual and one value per point; the gradient in x is that of chi2 at (x, pstar(x)) (the
   envelope theorem). A direction of ps that the data and priors do not constrain (a singular value of the response,
   scaled to unit rows and columns, below 1e-13) is an ERROR. Several likelihoods summed ("Combine" -> True): one
   minimum over the union of their profiled variables, F the sum (the stacked responses). *)
(* below this smallest singular value of the scaled profiled response the expressions of slices formed in machine numbers
   are not used (planes of models: the numerical route) *)
$profileSliceMinSV = 1.*^-4;
profileSMInputs[] := If[ListQ[SMInputShifts], SMInputShifts,
  {SMP["dMZ"], SMP["dmt"], SMP["dMH"], SMP["dalphas"], SMP["dalphaMZ"]}];
(* the profiled variables of one likelihood: spec None (none), "SMInputs" (its SM input shifts that are neither listed
   nor fixed), a list of variables and possibly "SMInputs". allowAbsent: True drops variables it does not have. *)
profileResolve[fn_String, lik_Association, spec_, vars_List, fixed_List, allowAbsent_] := Module[
  {lv = lik["Variables"], items, ps, fxs = First /@ fixed, bad, absent, sm, plain},
  If[spec === None || spec === {}, Return[{}, Module]];
  items = Which[spec === "SMInputs", {"SMInputs"}, ListQ[spec], spec,
    True, Print["ERROR: ", fn, " -- \"Profile\" must be None, \"SMInputs\" or a list of variables; got ",
                ToString[Short[InputForm[spec], 3]], "."]; Abort[]];
  bad = Select[items, (StringQ[#] && # =!= "SMInputs") || MatchQ[#, _List | _Rule | _RuleDelayed | _?NumericQ | True | False | None] &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- \"Profile\" must be None, \"SMInputs\" or a list of variables (\"SMInputs\" may be one ",
          "of them); got ", ToString[Short[InputForm[First[bad]], 3]], "."];
    Abort[]];
  plain = DeleteCases[items, "SMInputs"];
  If[!DuplicateFreeQ[plain],
    Print["ERROR: ", fn, " -- \"Profile\" names a variable twice: ",
          ToString[First[Select[Tally[plain], #[[2]] > 1 &]][[1]], InputForm], "."];
    Abort[]];
  sm = Select[profileSMInputs[], MemberQ[lv, #] && !MemberQ[vars, #] && !MemberQ[fxs, #] &];
  If[!TrueQ[allowAbsent], smInputsProfileCheck[fn, lik, items]];
  If[MemberQ[items, "SMInputs"] && sm === {} && !TrueQ[allowAbsent],
    Print["ERROR: ", fn, " -- \"Profile\" -> \"SMInputs\": the likelihood ", ToString[lik["Name"], InputForm],
          " has no SM input shift that is neither listed nor fixed",
          If[Intersection[profileSMInputs[], lv] === {}, " (it has none: build it with \"ParametricSM\" -> \"Linear\")", ""], "."];
    Abort[]];
  ps = DeleteDuplicates[Flatten[Replace[items, "SMInputs" -> sm, {1}]]];
  bad = Intersection[ps, vars];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- ", ToString[First[bad], InputForm], " is both a variable of the function (an axis of the ",
          "plane) and profiled: profile only variables that are not listed."];
    Abort[]];
  bad = Intersection[ps, fxs];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- ", ToString[First[bad], InputForm], " is both profiled and in \"Fixed\": a variable is ",
          "either held at a value or minimized over."];
    Abort[]];
  absent = Select[ps, !MemberQ[lv, #] &];
  If[absent =!= {} && !TrueQ[allowAbsent],
    Print["ERROR: ", fn, " -- profiled variable(s) that the likelihood ", ToString[lik["Name"], InputForm], " does not have: ",
          StringRiffle[ToString[#, InputForm] & /@ absent, ", "], ". \"AllowAbsent\" -> True ignores them."];
    Abort[]];
  DeleteCases[ps, Alternatives @@ absent]];

(* the checks that make F constant, on restricted arrays R whose coordinates rpos are the profiled variables *)
profileQuadCheck[fn_String, R_Association, rpos_List, names_List] := Module[{bad},
  bad = Select[R["Rem"], IntersectingQ[#["Idx"], rpos] &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- \"Profile\": the remainder of ", arraysBinName[R["Blocks"], First[bad]["Bin"]],
          " depends on a profiled variable, so the chi2 is not quadratic in them. Profile only variables that enter ",
          "the predictions linearly."];
    Abort[]];
  (* only the rows of the profiled variables decide: the products of all coordinates (2697 x 2697 for a model with a
     free mass) would take two thirds of a set-up; none is formed where the variables do not enter a quadratic term at
     all *)
  Scan[Function[sl, With[{ur = Normal[R["U"][[sl[[2]] ;; sl[[3]], rpos]]]}, If[AnyTrue[Flatten[ur], # != 0 &],
    With[{ud = Normal[R["U"][[sl[[2]] ;; sl[[3]]]]], qs = Normal[R["Q"][[sl[[2]] ;; sl[[3]], sl[[2]] ;; sl[[3]]]]]},
      With[{kk = Transpose[ur] . qs . ud, ka = Transpose[Abs[ur]] . Abs[qs] . Abs[ud]},
        If[AnyTrue[Flatten[Abs[kk] - $arraysProjectZero ka - $MinMachineNumber], # > 0 &],
          Print["ERROR: ", fn, " -- \"Profile\": ", arraysBinName[R["Blocks"], sl[[1]]], " has a quadratic term in a ",
                "profiled variable (", StringRiffle[names, ", "], "), so the minimum over them is not a closed form. ",
                "Profile only variables that enter the predictions linearly (with \"EFTtruncation\" -> \"Linear\" for ",
                "coefficients)."];
          Abort[]]]]]]], R["Slots"]]];
(* the function data of lik on Join[vars, ps] (order: that of the function, at least 0), the whitened response J of
   ps (rows x Length[ps]) and what the whitened residual of a point needs (profileResidualRows): the block factors
   and, for a model, its priors that hold a profiled variable *)
profileResponse[fn_String, lik_Association, vars_List, fixed_List, ps_List, order_Integer] := Module[
  {u = Join[vars, ps], k = Length[vars], np = Length[ps], pp, f, d, kind, R, rpos, J, rows, m, names, q, cols, fac,
   prS = {}, prC = {}},
  pp = k + Range[np];
  names = ToString[#, InputForm] & /@ ps;
  f = accessorFunction[fn, lik, u, fixed, True, Max[order, 0]];
  d = First[f];
  kind = Which[KeyExistsQ[d, "Model"], "Model", KeyExistsQ[d, "ModelScale"], "ModelScale", KeyExistsQ[d, "Scale"], "Scale",
               True, "Arrays"];
  If[kind === "Scale",
    Print["ERROR: ", fn, " -- \"Profile\" with the symbolic high scale among the variables is not available in this ",
          "version: give the scale a value with \"Fixed\" -> {", ToString[lik["Arrays"]["ScaleSymbol"], InputForm], " -> number}."];
    Abort[]];
  If[kind === "Arrays",
    R = d["R"];
    rpos = Flatten[Position[d["Present"], #, {1}, Heads -> False] & /@ pp];
    profileQuadCheck[fn, R, rpos, names];
    fac = hmFactors[R];
    J = First[hmWhitened[R, k + np, d["Present"], fac]];
    J = If[J === {}, ConstantArray[0., {0, np}], J[[All, pp]]],
    m = d[kind]; R = m["R"];
    q = Select[pp, MemberQ[m["PArg"], #] &];
    If[q =!= {},
      Print["ERROR: ", fn, " -- \"Profile\": ", ToString[u[[First[q]]], InputForm], " is a parameter of the model; ",
            "the chi2 is not quadratic in it. Profile SM input shifts or other variables that are not parameters."];
      Abort[]];
    (* the coordinates of the arrays underneath that each profiled variable is (none when the data do not have it) *)
    cols = Map[Function[j, If[kind === "Model",
        m["NV"] + Flatten[Position[m["SArg"], j, {1}, Heads -> False]],
        With[{qq = Flatten[Position[m["PassArg"], j, {1}, Heads -> False]]},
          If[qq === {}, {}, With[{ix = m["PassPos"][[First[qq]]]},
            If[MemberQ[m["ColX"], ix],
              Print["ERROR: ", fn, " -- \"Profile\": ", ToString[u[[j]], InputForm], " is run with the coefficients; ",
                    "profile variables that are not run."]; Abort[]];
            m["FinalIdx"][[Flatten[Position[m["FinalX"], ix, {1}, Heads -> False]]]]]]]]], pp];
    rpos = Flatten[cols];
    profileQuadCheck[fn, R, rpos, names];
    fac = hmFactors[R];
    J = First[hmWhitened[R, R["N"], Range[R["N"]], fac]];
    J = If[J === {}, ConstantArray[0., {0, np}],
      Transpose[If[# === {}, ConstantArray[0., Length[J]], Total[J[[All, #]], {2}]] & /@ cols]];
    (* the model's priors on ps: single ones and combinations *)
    prS = Select[m["Priors"], MemberQ[pp, #[[1]]] &];
    prC = Select[Lookup[m, "PriorsCombo", {}], Max[Abs[#[[1]][[pp]]]] > 0 &];
    rows = Join[
      Map[Function[p, ReplacePart[ConstantArray[0., np], First[FirstPosition[pp, p[[1]]]] -> 1./p[[4]]]], prS],
      Map[#[[1]][[pp]]/#[[4]] &, prC]];
    If[rows =!= {}, J = Join[J, rows]]];
  <|"D" -> d, "Kind" -> kind, "PP" -> pp, "K" -> k, "J" -> N[J], "Factors" -> fac, "PriorS" -> prS, "PriorC" -> prC|>];
(* the whitened residual of a part at its listed values xr and every profiled variable 0, in the rows of its J:
   chi2(xr, p) = |w - J p|^2 + (rows that hold no profiled variable). Data rows f.r per block (r the residual
   vector, arraysPoint with order -1), then a row (mu - v)/sigma per prior and (mu - offset - P.v)/sigma per
   combination of the arrays, then (for a model) its priors that hold a profiled variable *)
profileResidualRows[r_Association, xr_List, fn_String] := Module[
  {d = r["D"], np = Length[r["PP"]], x, R, v, res, data, pri, cmb},
  x = Join[xr, ConstantArray[0., np]];
  If[r["Kind"] === "Arrays",
    R = d["R"]; v = Developer`ToPackedArray[N[x[[d["Present"]]]]];
    If[R["N"] === 0, Return[{}, Module]];
    res = If[Length[R["R0"]] === 0, {}, arraysPoint[R, v, -1, fn]],
    R = d[r["Kind"]]["R"];
    res = MaeliFunction[<|d, "Order" -> -1|>][x];
    v = Lookup[res, "V", {}]; res = res["R"]];
  data = If[r["Factors"] === {}, {}, Join @@ (#[[2]] . res[[#[[1]]]] & /@ r["Factors"])];
  pri = MapThread[(#2 - v[[#1]])/#3 &, {R["PriorIdx"], R["PriorMu"], R["PriorSig"]}];
  cmb = Lookup[R, "PriorCombo", None];
  If[AssociationQ[cmb] && Length[cmb["Mu"]] > 0,
    pri = Join[pri, (cmb["Mu"] - cmb["Off"] - Normal[cmb["P"] . v])/cmb["Sig"]]];
  Join[data, pri,
    (#[[3]]/#[[4]]) & /@ r["PriorS"],
    (-(#[[1]] . x + #[[2]] - #[[3]])/#[[4]]) & /@ r["PriorC"]]];
(* the solve of the profiled variables ps from the stacked response J: an ERROR for a direction that nothing
   constrains; else <|"Finv" -> F^-1 (for the expressions of a plane), "Solve" -> {1/c, U, s, V} with J diag(1/c) =
   U diag(s) V^T (the stable least-squares solve: ps = diag(1/c) V ((U^T w)/s)), "MinSV" -> the smallest singular
   value of the response scaled to unit rows and columns (the condition of the expressions)|> *)
profileInverse[fn_String, J_List, ps_List] := Module[{np = Length[ps], rn, js, jr, cn, cr, sn, sv, usv, sing},
  rn = Norm /@ J; js = Pick[J, Positive /@ rn]; rn = Pick[rn, Positive /@ rn];
  cn = If[js === {}, ConstantArray[0., np], Norm /@ Transpose[js]];
  If[js === {} || Min[cn] == 0,
    Print["ERROR: ", fn, " -- \"Profile\": ", ToString[ps[[If[js === {}, 1, First[Flatten[Position[cn, 0.]]]]]], InputForm],
          " is constrained neither by the data nor by a prior: its minimum is not unique. Add a prior (AddPriors) or ",
          "hold it with \"Fixed\"."];
    Abort[]];
  jr = js/rn; cr = Norm /@ Transpose[jr];
  sn = jr . DiagonalMatrix[1./cr];
  sv = SingularValueList[sn, Tolerance -> 0];
  If[Length[sv] < np || Min[sv] < 1.*^-13,
    (* the null vector of the scaled response, in the variables' own units *)
    sing = SingularValueDecomposition[sn, Tolerance -> 0][[3]][[All, -1]]/cr;
    Print["ERROR: ", fn, " -- \"Profile\": the combination ",
          ToString[Thread[ps -> Round[sing/Max[Abs[sing]], 0.001]], InputForm],
          " of the profiled variables is constrained neither by the data nor by a prior (a flat direction): its minimum ",
          "is not unique. Add a prior (AddPriors) or profile fewer variables."];
    Abort[]];
  usv = SingularValueDecomposition[J . DiagonalMatrix[1./cn], np, Tolerance -> 0];
  With[{s = Diagonal[usv[[2]]]},
    <|"Finv" -> With[{fi = DiagonalMatrix[1./cn] . usv[[3]] . DiagonalMatrix[1./s^2] . Transpose[usv[[3]]] . DiagonalMatrix[1./cn]},
                  (fi + Transpose[fi])/2],
      "Solve" -> {1./cn, usv[[1]], s, usv[[3]]}, "MinSV" -> Min[sv]|>]];
(* a group of likelihoods summed and profiled together: parts = {{lik, listed variables, fixed, ps}, ...}; xmaps = how
   the k numbers of a call give each part its listed values: All (the same numbers), a list of positions, or a
   Function of the k numbers. Returns the data of a MaeliFunction (order 0 or 1) with the key "ProfileGroup". *)
profileGroupData[fn_String, parts_List, xmaps_List, k_Integer, order_Integer, details_] := Module[
  {psU = DeleteDuplicates[Join @@ (#[[4]] & /@ parts)], rs, J, inv},
  rs = MapThread[Function[{p, xm}, If[p[[4]] === {},
      <|"D" -> First[accessorFunction[fn, p[[1]], p[[2]], p[[3]], True, order]], "Kind" -> "Plain", "PP" -> {},
        "K" -> Length[p[[2]]], "Map" -> {}, "XMap" -> xm|>,
      <|profileResponse[fn, p[[1]], p[[2]], p[[3]], p[[4]], order],
        "Map" -> Flatten[Position[psU, #, {1}, Heads -> False] & /@ p[[4]]], "XMap" -> xm|>]], {parts, xmaps}];
  J = Join @@ Map[Function[r, If[r["PP"] === {}, {},
      Module[{m = ConstantArray[0., {Length[r["J"]], Length[psU]}]}, m[[All, r["Map"]]] = r["J"]; m]]], rs];
  inv = If[psU === {}, <|"Finv" -> {}, "Solve" -> None, "MinSV" -> Infinity|>, profileInverse[fn, J, psU]];
  <|"Fn" -> fn, "K" -> k, "Order" -> order, "Details" -> TrueQ[details],
    "ProfileGroup" -> <|"Parts" -> (<|KeyDrop[#, "J"], "Rows" -> Length[Lookup[#, "J", {}]]|> & /@ rs),
                        "Finv" -> inv["Finv"], "Solve" -> inv["Solve"], "MinSV" -> inv["MinSV"],
                        "NU" -> Length[psU], "PComp" -> Compress[psU]|>|>];
profileXs[r_Association, x_List] := Which[r["XMap"] === All, x, ListQ[r["XMap"]], x[[r["XMap"]]], True, r["XMap"] @@ x];
(* the profiled values at x: the least-squares solve of the stacked whitened residual (a solve through F^-1 and the
   gradient loses the digits of the weak directions: 1.1e11 instead of a minimum of 451 in one case) *)
profileSolveAt[g_Association, xs_List, fn_String] := Module[{sol = g["Solve"]},
  If[g["NU"] === 0, Return[{}, Module]];
  sol[[1]] (sol[[4]] . (profileProject[g, xs, fn]/sol[[3]]))];
(* U^T w: the components of the whitened residual (every profiled variable at 0) along the orthonormal columns U of the
   response. The minimum over the profiled variables is chi2(p = 0) - |U^T w|^2 (= c0 - b.F^-1.b/4) *)
profileProject[g_Association, xs_List, fn_String] := Module[{w, u = g["Solve"][[2]]},
  w = Join @@ MapThread[If[#1["PP"] === {}, {}, profileResidualRows[#1, #2, fn]] &, {g["Parts"], xs}];
  If[Length[w] =!= Length[u],
    Print["ERROR: ", fn, " -- \"Profile\": internal mismatch of the residual rows (", Length[w], " against ",
          Length[u], ")."];
    Abort[]];
  Transpose[u] . w];
profileGroupRun[d_Association, l_List] := Module[{g = d["ProfileGroup"], x = N[l], xs, ps, vals},
  If[!VectorQ[x, accessorRealQ],
    Print["ERROR: ", d["Fn"], " -- the values must be real, finite numbers; got ", ToString[Short[InputForm[l], 3]], "."];
    Abort[]];
  x = Re[x];
  xs = profileXs[#, x] & /@ g["Parts"];
  ps = profileSolveAt[g, xs, d["Fn"]];
  If[d["Order"] === 0,
    vals = Total[MapThread[Function[{r, xr}, MaeliFunction[<|r["D"], "Order" -> 0|>][Join[xr, ps[[r["Map"]]]]]], {g["Parts"], xs}]];
    If[TrueQ[d["Details"]],
      <|"Chi2" -> vals, "Profiled" -> Join[Thread[Uncompress[g["PComp"]] -> ps],
          If[KeyExistsQ[d, "SMFit"], smInputsFitted[d["SMFit"], Join[x, ps], d["Fn"]], {}]]|>, vals],
    (* the gradient in the k numbers: each part's gradient in its listed values, through its map *)
    Total[MapThread[Function[{r, xr}, With[{gv = MaeliFunction[<|r["D"], "Order" -> 1|>][Join[xr, ps[[r["Map"]]]]][[1 ;; r["K"]]]},
        Which[r["XMap"] === All, gv,
              ListQ[r["XMap"]], ReplacePart[ConstantArray[0., Length[x]], Thread[r["XMap"] -> gv]],
              True, Print["ERROR: ", d["Fn"], " -- the gradient of a profiled function through a map is not available."]; Abort[]]]],
      {g["Parts"], xs}]]]];

(* Chi2Function / Chi2Gradient with "Profile" (or "Details") *)
profileFunction[fn_String, lik_Association, vars_List, fixed_, allowAbsent_, order_Integer, spec_, details_] := Module[
  {fx = Replace[fixed, a_Association :> Normal[a]], ps},
  If[!BooleanQ[details],
    Print["ERROR: ", fn, " -- \"Details\" must be True or False; got ", ToString[details, InputForm], "."]; Abort[]];
  If[!MatchQ[fx, {((Rule | RuleDelayed)[_, _]) ...}],
    Print["ERROR: ", fn, " -- \"Fixed\" must be a list of rules variable -> number; got ",
          ToString[Short[InputForm[fixed], 3]], "."];
    Abort[]];
  ps = profileResolve[fn, lik, spec, vars, fx, allowAbsent];
  If[ps === {} && !(details && order === 0), Return[accessorFunction[fn, lik, vars, fixed, allowAbsent, order], Module]];
  (* the ERRORs of the function without profiling first (unknown variables, "Fixed", "AllowAbsent") *)
  accessorFunction[fn, lik, vars, fixed, allowAbsent, 0];
  MaeliFunction[<|profileGroupData[fn, {{lik, vars, fx, ps}}, {All}, Length[vars], order, details],
    If[details && order === 0 && smInputsOf[Lookup[lik, "Arrays", None]] =!= None,
      "SMFit" -> smInputsFit[fn, lik, Join[vars, ps], fx], {}]|>]];
(* the values of SM inputs that are integrated out: p = mu + (S^T W S + K)^-1 S^T W r', with r' the residuals at the
   point (the inputs at mu) and W the weights before; the data of a call (smInputsFitted) *)
smInputsFit[fn_String, lik_Association, u_List, fixed_List] := Module[
  {sm = smInputsOf[lik["Arrays"]], d = First[accessorFunction[fn, lik, u, fixed, True, 0]], s, ws, k, mu},
  If[KeyExistsQ[d, "Scale"],
    Print["ERROR: ", fn, " -- \"Details\" with the symbolic high scale among the variables is not available: give the ",
          "scale a value with \"Fixed\"."];
    Abort[]];
  {k, mu} = smInputPriorForm[sm["Priors"]];
  s = SetPrecision[sm["S"], 60];
  ws = 0 s;
  Scan[Function[b, With[{ix = arraysBlockBins[b]}, ws[[ix]] = SetPrecision[Normal[b["W"]], 60] . s[[ix]]]], sm["Blocks"]];
  <|"D" -> d, "G" -> Developer`ToPackedArray[N[LinearSolve[Transpose[s] . ws + k, Transpose[ws]]]],
    "Mu" -> Developer`ToPackedArray[N[mu]], "Shifts" -> Compress[sm["Shifts"]]|>];
smInputsFitted[f_Association, x_List, fn_String] := Module[{d = f["D"], r},
  r = If[KeyExistsQ[d, "Model"] || KeyExistsQ[d, "ModelScale"], MaeliFunction[<|d, "Order" -> -1|>][x]["R"],
    arraysPoint[d["R"], Developer`ToPackedArray[N[x[[d["Present"]]]]], -1, fn]];
  Thread[Uncompress[f["Shifts"]] -> f["Mu"] + f["G"] . r]];
(* the profiled chi2 of an expression that is quadratic in ps: c0 - b.F^-1.b/4 *)
profileExpr[e_, ps_List, finv_] := If[ps === {}, e,
  With[{z = Thread[ps -> 0]}, With[{c0 = e /. z, b = (D[e, #] & /@ ps) /. z}, c0 - b . finv . b/4]]];

(* the same two facts that Chi2QuadraticForm needs, on the data d of the
   function: no remainder that depends on the listed variables and no
   quadratic term in them (with the other coordinates at their values); for
   a model also rules whose second derivatives in them are identically 0.
   A listed variable in the high scale: never. *)
arraysSlotLinearQ[R_Association, sl_List] := With[
  {ud = Normal[R["U"][[sl[[2]] ;; sl[[3]]]]], qs = Normal[R["Q"][[sl[[2]] ;; sl[[3]], sl[[2]] ;; sl[[3]]]]]},
  NoneTrue[Flatten[Transpose[ud] . qs . ud], # != 0 &]];
constantHessianQ[d_Association] := Which[
  KeyExistsQ[d, "Scale"] || KeyExistsQ[d, "ModelScale"], False,
  KeyExistsQ[d, "Model"], With[{m = d["Model"]},
    m["R"]["Rem"] === {} && (m["Hes"] === None || TrueQ[Lookup[m, "HesZero", False]]) &&
      With[{t = modelImage[m, d["K"]]}, AllTrue[m["R"]["Slots"], modelSlotLinearQ[m["R"], #, t] &]]],
  True, d["R"]["Rem"] === {} && AllTrue[d["R"]["Slots"], arraysSlotLinearQ[d["R"], #] &]];
constantHessian[f : MaeliFunction[d_Association]] := If[constantHessianQ[d], f[ConstantArray[0., d["K"]]], f];
Chi2Hessian[LikelihoodObject[asc_Association], rest___] := Chi2Hessian[asc, rest];
Chi2Hessian[lik_Association, vars_List, p_List, opts : OptionsPattern[]] /; accessorPointQ[p, vars] :=
  (accessorPointCheck["Chi2Hessian", p, vars];
   With[{h = Chi2Hessian[lik, vars, opts]}, If[MatchQ[h, _MaeliFunction], h[p], h]]);
Chi2Hessian[lik_Association, vars_List, opts : OptionsPattern[]] /;
  checkOptionNames[Chi2Hessian, Hold[{opts}], Keys[Options[Chi2Hessian]]] :=
  constantHessian[accessorFunction["Chi2Hessian", lik, vars, OptionValue["Fixed"], OptionValue["AllowAbsent"], 2]];
Chi2Hessian[args___] := (
  Print["ERROR: Chi2Hessian -- expected Chi2Hessian[lik, {variables}, opts] or Chi2Hessian[lik, {variables}, {values}, opts]; ",
        "got arguments with heads ",
        ToString[Head /@ {args}, InputForm], "."];
  Abort[]);

(* Chi2Slice[lik, spec, "AllowAbsent" -> False] -- PUBLIC.
   The symbolic chi^2 on a slice: each element of spec is a variable v
   (short for v -> v) or a rule v -> expression; the map is applied once
   and simultaneously (every coordinate on a left-hand side takes its
   right-hand side, every other coordinate is 0), so symbols on the
   right-hand sides are free symbols of the result ({x -> y} on
   x^2 + y^2 gives y^2). The expanded polynomial when every element is a
   bare variable and no remainder depends on them (with the other
   coordinates at 0); otherwise unexpanded. *)
Options[Chi2Slice] = {"AllowAbsent" -> False};
Chi2Slice[LikelihoodObject[asc_Association], rest___] := Chi2Slice[asc, rest];
(* a model likelihood: the slice in its parameters (block "MODELS") *)
Chi2Slice[lik_Association, spec_List, opts : OptionsPattern[]] /; modelLikQ[lik] &&
  checkOptionNames[Chi2Slice, Hold[{opts}], Keys[Options[Chi2Slice]]] :=
  (* (a scale that depends on the parameters must be a number on the slice) *)
  modelSlice["Chi2Slice", If[modelScaleQ[lik["Arrays"]], modelScaleSliceLik["Chi2Slice", lik, spec, OptionValue["AllowAbsent"]], lik],
             spec, OptionValue["AllowAbsent"]];
(* a symbolic high scale: at a number for it (L -> 3000. in the list) the
   slice of the likelihood at that scale; otherwise the function of
   Chi2Function applied to the right-hand sides, which stays as it is
   until they are numbers *)
Chi2Slice[lik_Association, spec_List, opts : OptionsPattern[]] /; scaleLikQ[lik] &&
  checkOptionNames[Chi2Slice, Hold[{opts}], Keys[Options[Chi2Slice]]] :=
  With[{sym = lik["Arrays"]["ScaleSymbol"], ruleQ = MatchQ[#, _Rule | _RuleDelayed] &},
    With[{hit = Cases[spec, (Rule | RuleDelayed)[s_, v_] /; s === sym :> v]},
      Which[
        hit =!= {} && accessorRealQ[First[hit]],
          Chi2Slice[scalePrep["Chi2Slice", lik, spec], spec, opts],
        hit =!= {} || MemberQ[spec, sym],
          With[{f = Chi2Function[lik, If[ruleQ[#], First[#], #] & /@ spec, "AllowAbsent" -> OptionValue["AllowAbsent"]]},
            f @@ (If[ruleQ[#], Last[#], #] & /@ spec)],
        True, scalePrep["Chi2Slice", lik, spec]]]];
Chi2Slice[lik_Association, spec_List, opts : OptionsPattern[]] /;
  checkOptionNames[Chi2Slice, Hold[{opts}], Keys[Options[Chi2Slice]]] := Module[
  {arr = accessorArrays["Chi2Slice", lik], ruleQ, lhs, rhs, cols, cfix, others, present, onVars,
   sub, chi2},
  ruleQ = MatchQ[#, _Rule | _RuleDelayed] &;
  lhs = If[ruleQ[#], First[#], #] & /@ spec;
  rhs = If[ruleQ[#], Last[#], #] & /@ spec;
  {cols, cfix, others} = accessorResolve["Chi2Slice", lik, arr, lhs, {}, OptionValue["AllowAbsent"]];
  present = Flatten[Position[cols, _?Positive, {1}, Heads -> False]];
  (* one simultaneous map: listed coordinates -> right-hand sides, others -> 0 *)
  chi2 = arraysChi2[arr, Join[Thread[arr["Variables"][[cols[[present]]]] -> rhs[[present]]], others]];
  onVars = Alternatives @@ arr["Variables"][[cols[[present]]]];
  sub = Dispatch[others];
  If[NoneTrue[spec, ruleQ] && AllTrue[arr["Remainder"], FreeQ[# /. sub, onVars] &],
    Expand[chi2], chi2]];
Chi2Slice[args___] := (
  Print["ERROR: Chi2Slice -- expected Chi2Slice[lik, {variables or rules variable -> expression}, opts]; ",
        "got arguments with heads ", ToString[Head /@ {args}, InputForm], "."];
  Abort[]);

(* Chi2QuadraticForm[lik, vars, "AllowAbsent" -> False] -- PUBLIC.
   <|"Constant" -> c0, "Linear" -> b, "Matrix" -> F,
   "Variables" -> vars|> with chi^2 = c0 + b.v + v.F.v (F symmetric), the
   other coordinates at 0; vars defaults to all coordinates. Decided on
   the restricted arrays: an ERROR unless every U_v^T q_i U_v vanishes
   and every remainder is free of vars (with the other coordinates at 0;
   a remainder that is not free of them is an ERROR even if it happens to
   be linear). Priors on the other coordinates go into the constant.
   Nothing is inverted. *)
Options[Chi2QuadraticForm] = {"AllowAbsent" -> False};
Chi2QuadraticForm[LikelihoodObject[asc_Association], rest___] := Chi2QuadraticForm[asc, rest];
(* a model likelihood: "Fixed" -> {parameter -> number, ...} is accepted for
   such a likelihood (the parameters that are not listed: a mass) *)
Chi2QuadraticForm[lik_Association, vars : (_List | Automatic) : Automatic, opts : OptionsPattern[]] /; modelLikQ[lik] &&
  checkOptionNames[Chi2QuadraticForm, Hold[{opts}], {"AllowAbsent", "Fixed"}] :=
  With[{d = {"AllowAbsent" -> False, "Fixed" -> {}}},
    (* (a scale that depends on the parameters must not depend on the listed ones) *)
    modelQuadraticForm[If[modelScaleQ[lik["Arrays"]],
        modelScaleQFLik[lik, vars, OptionValue[d, {opts}, "AllowAbsent"], OptionValue[d, {opts}, "Fixed"]], lik],
      vars, OptionValue[d, {opts}, "AllowAbsent"], OptionValue[d, {opts}, "Fixed"]]];
(* a symbolic high scale: "Fixed" -> {L -> number} is accepted for such a
   likelihood, with the scale and nothing else (for any other likelihood
   "Fixed" is no option of Chi2QuadraticForm) *)
Chi2QuadraticForm[lik_Association, vars : (_List | Automatic) : Automatic, opts : OptionsPattern[]] /; scaleLikQ[lik] &&
  checkOptionNames[Chi2QuadraticForm, Hold[{opts}], {"AllowAbsent", "Fixed"}] :=
  With[{sym = lik["Arrays"]["ScaleSymbol"], d = {"AllowAbsent" -> False, "Fixed" -> {}}},
    With[{fx = Replace[OptionValue[d, {opts}, "Fixed"], a_Association :> Normal[a]]},
      If[!MatchQ[fx, {(Rule | RuleDelayed)[s_, _] /; s === sym}],
        Print["ERROR: Chi2QuadraticForm -- for a likelihood with a symbolic high scale give \"Fixed\" -> {", sym,
              " -> number}, the scale and nothing else; got ", ToString[Short[InputForm[fx], 3]], "."];
        Abort[]];
      quadraticFormAt[scalePrep["Chi2QuadraticForm", lik, fx], vars, OptionValue[d, {opts}, "AllowAbsent"], fx]]];
Chi2QuadraticForm[lik_Association, vars : (_List | Automatic) : Automatic, opts : OptionsPattern[]] /;
  checkOptionNames[Chi2QuadraticForm, Hold[{opts}], Keys[Options[Chi2QuadraticForm]]] :=
  quadraticFormAt[lik, vars, OptionValue["AllowAbsent"], {}];
(* fx: rules fixed in the form (the scale of a likelihood built with a
   symbolic one, which is a coordinate at a fixed scale only when it
   carries a prior) *)
quadraticFormAt[lik_Association, vars_, allowAbsent_, fx_List] :=
  KeyTake[quadraticFormParts["Chi2QuadraticForm", lik, vars, allowAbsent, fx, ""],
          {"Constant", "Linear", "Matrix", "Variables"}];
(* the same with the restricted arrays (HessianMarginalize: "R", "Arrays", "Present" = the positions in vs of the
   coordinates); fn names the function in the ERRORs, hint is added to those of a chi2 that is not quadratic *)
quadraticFormParts[fn_String, lik_Association, vars_, allowAbsent_, fx_List, hint_String] := Module[
  {arr, vs, cols, cfix, others, present, R, kp, k, g, wr0, c0, b, f, bOut, fOut},
  arr = accessorArrays[fn, lik];
  vs = If[vars === Automatic, DeleteCases[arr["Variables"], Alternatives @@ (First /@ fx)], vars];
  {cols, cfix, others} = accessorResolve[fn, lik, arr, vs, fx, allowAbsent];
  present = Flatten[Position[cols, _?Positive, {1}, Heads -> False]];
  R = arraysRestrict[arr, cols[[present]], cfix, others, 0, fn];
  Scan[Function[sl, If[!arraysSlotLinearQ[R, sl],
      Print["ERROR: ", fn, " -- the chi2 is not quadratic in ", ToString[vs, InputForm],
            ": ", arraysBinName[arr["Blocks"], sl[[1]]], " has a quadratic term in them (with the ",
            "other coordinates at 0).", hint];
      Abort[]]], R["Slots"]];
  Scan[Function[e,
    Print["ERROR: ", fn, " -- the remainder of ", arraysBinName[arr["Blocks"], e["Bin"]],
          If[e["Vars"] =!= {}, " depends on " <> If[KeyExistsQ[e, "Names"], "{" <> StringRiffle[e["Names"], ", "] <> "}",
                                 ToString[e["Vars"], InputForm]] <>
                               ", so the chi2 is not a quadratic form in them",
             " is not a real number with the other coordinates at 0: " <>
               ToString[Short[InputForm[e["Value"]], 3]]], ".", If[e["Vars"] =!= {}, hint, ""]];
    Abort[]], R["Rem"]];
  kp = R["N"]; k = Length[vs];
  g = Normal[R["A"]];
  wr0 = If[Length[R["R0"]] === 0, {}, arraysWR[R, R["R0"]]];
  c0 = If[wr0 === {}, 0., arraysRWR[R, R["R0"], wr0]] + R["PriorConst"];
  b = If[wr0 === {} || kp === 0, ConstantArray[0., kp], -2 Transpose[g] . wr0];
  f = If[wr0 === {} || kp === 0, ConstantArray[0., {kp, kp}],
         With[{m = Transpose[g] . Normal[R["W"] . g] +
             If[KeyExistsQ[R, "F"], With[{fg = Normal[R["F"] . g]}, Transpose[fg] . fg], 0.]}, (m + Transpose[m])/2]];
  MapThread[(c0 += (#2/#3)^2; b[[#1]] += -2 #2/#3^2; f[[#1, #1]] += 1/#3^2) &,
            {R["PriorIdx"], R["PriorMu"], R["PriorSig"]}];
  With[{cmb = Lookup[R, "PriorCombo", None]}, If[AssociationQ[cmb] && Length[cmb["Mu"]] > 0,
    With[{d = (cmb["Off"] - cmb["Mu"])/cmb["Sig"], pn = Normal[cmb["P"]]},
      c0 += Total[d^2]; b += 2 Transpose[pn] . (d/cmb["Sig"]); f += Transpose[pn] . (pn/cmb["Sig"]^2)]]];
  {c0, b, f} = accessorRealResult[fn, R, "quadratic form (constant, linear part, matrix)",
                                  None, {c0, b, f}];
  bOut = ConstantArray[0., k]; fOut = ConstantArray[0., {k, k}];
  If[present =!= {}, bOut[[present]] = b; fOut[[present, present]] = f];
  <|"Constant" -> c0, "Linear" -> bOut, "Matrix" -> fOut, "Variables" -> vs, "R" -> R, "Arrays" -> arr,
    "Present" -> present|>];
Chi2QuadraticForm[args___] := (
  Print["ERROR: Chi2QuadraticForm -- expected Chi2QuadraticForm[lik] or Chi2QuadraticForm[lik, ",
        "{variables}, opts]; got arguments with heads ", ToString[Head /@ {args}, InputForm], "."];
  Abort[]);


(* ============================================================
   HessianMarginalize -- PUBLIC.
   Bounds on the listed variables, each with all the other listed ones marginalized, for a likelihood whose
   chi^2 is quadratic in them (a Gaussian likelihood: the linear EFT truncation, the default, and
   "ParametricSM" False or "Linear"). From the quadratic form chi^2 = c0 + b.v + v.F.v (Chi2QuadraticForm;
   the unlisted coordinates at 0 or at their "Fixed" values, priors from AddPriors included):
     best fit v^ = -(1/2) F^-1 b, covariance F^-1 (chi^2 = (v - v^).F.(v - v^) + chi^2_min),
     marginalized interval v^_i +- Sqrt[DeltaChi2 (F^-1)_ii] (for a Gaussian the same as profiled),
     individual interval (the other listed ones at 0) -b_i/(2 F_ii) +- Sqrt[DeltaChi2/F_ii].
   FLAT DIRECTIONS are decided on the response, not on F: the linear response of the
   bins to the listed variables with one row per prior on them, rows and then columns scaled to unit length
   (no units, no errors); a singular value below "FlatTolerance" (default 1e-13: the rounding floor of this
   matrix is ~1e-15, while F's eigenvalues are good only to ~n 1e-16, sigma ~ 1e-7) is a flat direction. A
   variable with a component along the flat space (above 1e-6 in its orthonormal basis, scaled coordinates)
   has an infinite marginalized interval and an Indeterminate best fit and covariance; every other variable
   keeps the exact finite interval of the pseudo-inverse (e_i in the range of F). DIRECTIONS (hmDirections):
   the independent combinations of the listed coefficients that the data constrain, i.e. the eigenvectors of
   F with a non-zero eigenvalue, the SM-input shifts marginalized first (without flat directions those of the
   covariance); strongest first, also when some directions are flat. They depend on the normalization of the
   coefficients. WEAK DIRECTIONS: those whose bound |c| (Lambda = 1 TeV) is weaker than "WeakScale" (TeV; default
   0.5 TeV, i.e. |c| > 4), weakest first. Not available for a likelihood built with "Model" (not Gaussian in its
   parameters).
   ============================================================ *)
Options[HessianMarginalize] = {"DeltaChi2" -> 4, "Fixed" -> {}, "AllowAbsent" -> False,
                               "FlatTolerance" -> 1.*^-13, "WeakScale" -> 0.5};
HessianMarginalize[LikelihoodObject[asc_Association], rest___] := HessianMarginalize[asc, rest];
HessianMarginalize[lik_Association, vars : (_List | Automatic) : Automatic, opts : OptionsPattern[]] /;
  !hmResultQ[lik] && checkOptionNames[HessianMarginalize, Hold[{opts}], Keys[Options[HessianMarginalize]]] :=
  hessianMarginalize["HessianMarginalize", lik, vars, OptionValue["DeltaChi2"], OptionValue["Fixed"],
    OptionValue["AllowAbsent"], OptionValue["FlatTolerance"], OptionValue["WeakScale"]];
HessianMarginalize[args___] := (
  Print["ERROR: HessianMarginalize -- expected HessianMarginalize[lik] or HessianMarginalize[lik, {variables}, ",
        "opts]; got arguments with heads ", ToString[Head /@ {args}, InputForm], "."];
  Abort[]);
(* a result of HessianMarginalize (BoundTable takes it; it is no likelihood) *)
hmResultQ[x_] := AssociationQ[x] && KeyExistsQ[x, "FlatDirections"] && KeyExistsQ[x, "Bounds"];
hmShiftQ[v_] := MatchQ[v, SMP[_String]];
hmNum[x_] := StringReplace[ToString[N[x], InputForm], "*^" -> "e"];
(* the whitened response {J, y} of the restricted arrays R over the k listed variables (present = the positions of
   the coordinates among them): chi^2 = |y - J v|^2 + R["PriorConst"] for a chi2 quadratic in v. Each block's rows
   multiplied by the Cholesky factor of its W (arraysBlockFactor; its eigen-decomposition when that is refused), then
   the priors on v: a row e_i/sigma (y = mu/sigma), a combination P/sigma (y = (mu - offset)/sigma). Dense
   arithmetic only (never a dense vector or a sum over the rows of a machine SparseArray matrix, which can
   crash the kernel) *)
(* the factor f (f^T f = W) of each block of R, with its bins: {{bins, f}, ...}; {} when R has no data rows *)
hmFactors[R_Association] := If[Length[R["R0"]] === 0 || R["N"] === 0, {},
  Map[Function[blk, With[{idx = arraysBlockBins[blk]}, Module[{w = N[Normal[blk["W"]]], f},
      w = (w + Transpose[w])/2;
      f = If[KeyExistsQ[blk, "F"], blk["F"], arraysBlockFactor[w]];
      If[f === $Failed, f = With[{es = Eigensystem[w]}, Sqrt[Clip[es[[1]], {0., Infinity}]] es[[2]]]];
      {idx, f}]]], R["Blocks"]]];
hmWhitened[R_Association, k_Integer, present_List, fac_ : Automatic] := Module[
  {a, r0, jr = {}, yr = {}, kp = R["N"], cmb = Lookup[R, "PriorCombo", None]},
  a = If[Length[R["R0"]] === 0 || kp === 0, {}, Normal[R["A"]]];
  r0 = N[Normal[R["R0"]]];
  If[a =!= {},
    Scan[(AppendTo[jr, #[[2]] . a[[#[[1]]]]]; AppendTo[yr, #[[2]] . r0[[#[[1]]]]]) &,
      If[fac === Automatic, hmFactors[R], fac]]];
  jr = If[jr === {}, {}, Join @@ jr]; yr = If[yr === {}, {}, Join @@ yr];
  MapThread[(AppendTo[jr, UnitVector[kp, #1]/#3]; AppendTo[yr, #2/#3]) &, {R["PriorIdx"], R["PriorMu"], R["PriorSig"]}];
  If[AssociationQ[cmb] && Length[cmb["Mu"]] > 0,
    jr = Join[jr, Normal[cmb["P"]]/cmb["Sig"]]; yr = Join[yr, (cmb["Mu"] - cmb["Off"])/cmb["Sig"]]];
  If[jr === {} || kp === 0, {{}, {}},
    {Module[{mm = ConstantArray[0., {Length[jr], k}]}, mm[[All, present]] = jr; mm], yr}]];
(* a direction as rules variable -> component: unit length in the variables' own units, components below 1e-10
   of the largest left out, the largest first *)
hmDirection[vs_List, x_List] := With[{u = x/Norm[x]}, With[{keep = Select[Range[Length[u]], Abs[u[[#]]] > 1.*^-10 Max[Abs[u]] &]},
  (vs[[#]] -> u[[#]]) & /@ SortBy[keep, -Abs[u[[#]]] &]]];
(* hmDirections[vs, jw, yw, nulls, delta] -- the constrained directions, strongest first: <|"Combination",
   "Interval", "EffScale"|>. jw, yw = the whitened response over the variables vs and the whitened residual at 0
   (chi^2 = |yw - jw v|^2 + constant), nulls = the flat directions as columns {scale cs, orthonormal vectors nh}
   (scaled coordinates). The response of the coefficients with the range of the SM-input shifts projected out (the
   shifts profiled) is decomposed on the complement of the flat space in the units of the coefficients: a singular
   value s with its right vector u and left vector w is a bound u.c = w.yw/s +- Sqrt[delta]/s, uncorrelated with the
   others (its individual and marginalized intervals are the same). The center comes from the residual, not from
   the joint best fit: that has components of 10^13 along extremely weak directions, whose rounding can move the
   centers of the strong ones by more than a half-width. The half-width is good to about
   10^-16 of the ratio of the largest singular value to s. The largest component of u is positive. *)
hmDirections[vs_List, jw_, yw_List, {cs_List, nh_}, delta_] := Module[
  {ci = Select[Range[Length[vs]], !hmShiftQ[vs[[#]]] &], si, nC, jc, yc = yw, qc, rank, m, svd, ss, vv, ww, i},
  nC = Length[ci];
  If[nC === 0 || jw === {}, Return[{}]];
  si = Complement[Range[Length[vs]], ci]; jc = jw[[All, ci]];
  If[si =!= {}, Module[{js = Select[Transpose[jw[[All, si]]], Norm[#] > 0 &], d, u},
    If[js =!= {},
      d = SingularValueDecomposition[Transpose[Normalize /@ js], Min[Length[js], Length[jw]], Tolerance -> 0];
      u = d[[1, All, Flatten[Position[Diagonal[d[[2]]], x_ /; x > 10.^-12, {1}, Heads -> False]]]];
      Do[jc = jc - u . (Transpose[u] . jc); yc = yc - u . (Transpose[u] . yc), {2}]]]];
  qc = IdentityMatrix[nC] // N; rank = 0;
  If[nh =!= {} && Length[First[nh]] > 0, Module[{d = SingularValueDecomposition[nh[[ci]], Tolerance -> 0]},
    (* (a flat direction of the shifts alone has no part here) *)
    rank = Count[Diagonal[d[[2]]], x_ /; x > 10.^-8];
    If[rank > 0,
      qc = SingularValueDecomposition[cs[[ci]] d[[1, All, ;; rank]], Tolerance -> 0][[1, All, rank + 1 ;;]]]]];
  m = nC - rank;
  If[m === 0, Return[{}]];
  svd = SingularValueDecomposition[jc . qc, Min[m, Length[jc]], Tolerance -> 0];
  ss = Diagonal[svd[[2]]]; vv = Transpose[qc . svd[[3]]]; ww = Transpose[svd[[1]]];
  Table[If[ss[[i]] > 0,
      With[{sg = Sign[vv[[i, First[Ordering[Abs[vv[[i]]], -1]]]]], hw = Sqrt[N[delta]]/ss[[i]]},
        With[{c = sg (ww[[i]] . yc)/ss[[i]]},
          <|"Combination" -> hmDirection[vs[[ci]], sg vv[[i]]], "Interval" -> c + {-1, 1} hw,
            "EffScale" -> 1/Sqrt[Abs[c] + hw]|>]], Nothing], {i, Length[ss]}]];
hessianMarginalize[fn_String, lik_Association, vars_, delta_, fixed_, allowAbsent_, tol_, weak_] := Module[
  {fx, lik2, arr0, vs, hint, qp, k, F, b, c0, R, present, M, rows, cn, cs, mn, sv, vv, svk, flatIdx, nh, qr,
   affected, fh, fr, covH, cov, vhat, chi2min, marg, indiv, effOf, bounds, covOut, corr, flat, dirs, nCoef, nLow, nRough,
   weakList, okQ, ii, jj, jw, yw},
  If[!(NumericQ[delta] && TrueQ[Im[N[delta]] == 0] && N[delta] > 0),
    Print["ERROR: ", fn, " -- \"DeltaChi2\" must be a positive number; got ", ToString[delta, InputForm], "."]; Abort[]];
  If[!(NumericQ[tol] && TrueQ[0 < N[tol] < 1]),
    Print["ERROR: ", fn, " -- \"FlatTolerance\" must be a number between 0 and 1; got ", ToString[tol, InputForm], "."];
    Abort[]];
  If[!(NumericQ[weak] && TrueQ[Im[N[weak]] == 0] && N[weak] > 0),
    Print["ERROR: ", fn, " -- \"WeakScale\" must be a positive number (TeV); got ", ToString[weak, InputForm], "."];
    Abort[]];
  If[!BooleanQ[allowAbsent],
    Print["ERROR: ", fn, " -- \"AllowAbsent\" must be True or False; got ", ToString[allowAbsent, InputForm], "."];
    Abort[]];
  fx = Replace[fixed, a_Association :> Normal[a]];
  If[!MatchQ[fx, {((Rule | RuleDelayed)[_, _]) ...}],
    Print["ERROR: ", fn, " -- \"Fixed\" must be a list of rules variable -> number; got ",
          ToString[Short[InputForm[fixed], 3]], "."];
    Abort[]];
  If[modelLikQ[lik],
    Print["ERROR: ", fn, " -- a likelihood built with \"Model\" is not Gaussian in its parameters: not available ",
          "in this version. Use the likelihood in the coefficients (\"Coefficients\" = the left-hand sides of the ",
          "rules), or SingleOperatorBounds and DeltaChi2Plot for the model."];
    Abort[]];
  lik2 = lik;
  If[scaleLikQ[lik],
    With[{sym = lik["Arrays"]["ScaleSymbol"]},
      If[!MemberQ[First /@ fx, sym],
        Print["ERROR: ", fn, " -- for a likelihood with a symbolic high scale give \"Fixed\" -> {", sym,
              " -> number, ...}."];
        Abort[]];
      lik2 = scalePrep[fn, lik, Select[fx, First[#] === sym &]]]];
  arr0 = accessorArrays[fn, lik2];
  vs = If[vars === Automatic,
    Select[arr0["Variables"], !hmShiftQ[#] && !MemberQ[First /@ fx, #] &], vars];
  hint = " HessianMarginalize needs a chi2 that is quadratic in the listed variables: build the likelihood with " <>
         "\"EFTtruncation\" -> \"Linear\" (the default) and \"ParametricSM\" -> False or \"Linear\".";
  qp = quadraticFormParts[fn, lik2, vs, allowAbsent, fx, hint];
  k = Length[vs]; F = qp["Matrix"]; b = qp["Linear"]; c0 = qp["Constant"]; R = qp["R"]; present = qp["Present"];
  If[k === 0, Print["ERROR: ", fn, " -- no variables to marginalize."]; Abort[]];
  (* the response: the bins, then one row per prior on the listed variables, as columns of all k variables *)
  M = Join[Normal[R["A"]],
           (UnitVector[R["N"], #] & /@ R["PriorIdx"]),
           If[AssociationQ[Lookup[R, "PriorCombo", None]], Normal[R["PriorCombo"]["P"]], {}]];
  M = If[M === {} || R["N"] === 0, {},
    Module[{mm = ConstantArray[0., {Length[M], k}]}, mm[[All, present]] = M; mm]];
  rows = Select[N[M], Norm[#] > 0 &];
  rows = Normalize /@ rows;
  cn = If[rows === {}, ConstantArray[0., k], Norm /@ Transpose[rows]];
  cs = If[# > 0, 1./#, 1.] & /@ cn;
  If[rows === {},
    svk = ConstantArray[0., k]; vv = IdentityMatrix[k] // N,
    mn = rows . DiagonalMatrix[cs];
    {sv, vv} = With[{d = SingularValueDecomposition[mn, Tolerance -> 0]}, {Diagonal[d[[2]]], d[[3]]}];
    svk = PadRight[sv, k]];
  flatIdx = Flatten[Position[svk, x_ /; x < tol, {1}, Heads -> False]];
  nh = vv[[All, flatIdx]];
  qr = vv[[All, Complement[Range[k], flatIdx]]];
  (* a variable is along a flat direction when its component there is above the rounding of the computed singular
     vectors, 100 eps |M| / (gap between the retained and the flat singular values), at most 1e-6 (a fixed 1e-6 can
     drop a component whose rounding is far smaller, e.g. 3.4e-7 of CH with a rounding of 4e-14: CH would get a finite
     interval though chi2 does not change from CH = -100 to 100) *)
  affected = If[flatIdx === {}, {},
    With[{gap = If[Length[flatIdx] < k, Min[Delete[svk, List /@ flatIdx]] - Max[svk[[flatIdx]]], 0.]},
      With[{vt = If[gap > 0, Min[1.*^-6, 100 $MachineEpsilon Max[svk]/gap], 1.*^-6]},
        Flatten[Position[Norm /@ nh, x_ /; x > vt, {1}, Heads -> False]]]]];
  okQ = !MemberQ[affected, #] & /@ Range[k];
  (* the covariance and the best fit from the whitened response J (chi^2 = |y - J v|^2 + the constant of the
     priors on unlisted coordinates; J = the Cholesky factor of each block times its rows of A, then one row per
     prior divided by its width), on the range of the scaled response: its singular value decomposition keeps
     twice the digits of an inverse of F = J^T J (the weak directions) *)
  {jw, yw} = hmWhitened[R, k, present];
  If[qr === {} || Length[First[qr, {}]] === 0 || jw === {},
    cov = ConstantArray[0., {k, k}]; vhat = ConstantArray[0., k];
    chi2min = If[jw === {}, c0, Total[yw^2] + R["PriorConst"]],
    Module[{jr = (jw . DiagonalMatrix[cs]) . qr, kr, svd, sr, zr},
      kr = Length[First[qr]];
      (* no implicit truncation: the rank is the one "FlatTolerance" chose *)
      svd = SingularValueDecomposition[jr, kr, Tolerance -> 0];
      sr = Diagonal[svd[[2]]];
      If[MemberQ[sr, x_ /; !(x > 0)],
        Print["ERROR: ", fn, " -- the whitened response is singular outside the flat directions (a singular value ",
              hmNum[Min[sr]], "); raise \"FlatTolerance\"."];
        Abort[]];
      covH = qr . (svd[[3]] . DiagonalMatrix[1/sr^2] . Transpose[svd[[3]]]) . Transpose[qr];
      zr = svd[[3]] . ((Transpose[svd[[1]]] . yw)/sr);
      cov = Transpose[(cs # &) /@ Transpose[(cs # &) /@ covH]];
      vhat = cs (qr . zr);
      (* the minimum from the residual of the fit, y - U U^T y (c0 + b.v + v.F.v at large fitted coefficients can
         cancel to a meaningless number, -6.1e6 where chi2 is 48 at zero) *)
      chi2min = With[{res = yw - svd[[1]] . (Transpose[svd[[1]]] . yw)}, res . res + R["PriorConst"]]]];
  cov = (cov + Transpose[cov])/2;
  marg = Table[If[okQ[[ii]], vhat[[ii]] + {-1, 1} Sqrt[N[delta] Max[cov[[ii, ii]], 0.]], {-Infinity, Infinity}],
               {ii, k}];
  indiv = Table[If[F[[ii, ii]] > 0, -b[[ii]]/(2 F[[ii, ii]]) + {-1, 1} Sqrt[N[delta]/F[[ii, ii]]],
                   {-Infinity, Infinity}], {ii, k}];
  effOf[v_, int_] := If[hmShiftQ[v], Missing["NotApplicable"],
    With[{m = Max[Abs[int]]}, Which[m === Infinity || m == Infinity, 0., m == 0, Infinity, True, 1/Sqrt[m]]]];
  bounds = Association[Table[vs[[ii]] -> <|"Marginalized" -> marg[[ii]], "EffScale" -> effOf[vs[[ii]], marg[[ii]]],
      "Individual" -> indiv[[ii]], "IndividualEffScale" -> effOf[vs[[ii]], indiv[[ii]]]|>, {ii, k}]];
  covOut = Table[Which[okQ[[ii]] && okQ[[jj]], cov[[ii, jj]], ii === jj, Infinity, True, Indeterminate],
                 {ii, k}, {jj, k}];
  corr = Table[Which[!(okQ[[ii]] && okQ[[jj]]), Indeterminate, ii === jj, 1.,
                     cov[[ii, ii]] > 0 && cov[[jj, jj]] > 0, cov[[ii, jj]]/Sqrt[cov[[ii, ii]] cov[[jj, jj]]], True, 0.],
               {ii, k}, {jj, k}];
  flat = Table[<|"Combination" -> hmDirection[vs, cs nh[[All, jj]]], "SingularValue" -> svk[[flatIdx[[jj]]]]|>,
               {jj, Length[flatIdx]}];
  (* the constrained directions, strongest first, and those bounded more weakly than "WeakScale", weakest first *)
  dirs = SortBy[hmDirections[vs, jw, yw, {cs, nh}, delta], -#["EffScale"] &];
  weakList = Reverse[Select[dirs, #["EffScale"] < N[weak] &]];
  nCoef = Count[vs, v_ /; !hmShiftQ[v]];
  nLow = Count[Pick[vs, okQ], v_ /; !hmShiftQ[v] && bounds[v]["EffScale"] < N[weak]];
  nRough = Count[dirs, d_ /; (d["Interval"] . {-1, 1}) > 10.^12 Min[(#["Interval"] . {-1, 1}) & /@ dirs]];
  If[flat =!= {} || weakList =!= {} || nLow > 0 || nRough > 0,
    Print["NOTE: ", fn, " -- ", If[flat =!= {}, ToString[Length[flat]] <> " of " <> ToString[k] <>
            " directions are exactly flat (singular value below " <> hmNum[tol] <> " of the unit-scaled " <>
            "response" <> If[nCoef < k, "; of the coefficients alone, " <> ToString[nCoef - Length[dirs]] <> " of " <>
              ToString[nCoef], ""] <> "): every variable with a component along them (" <> ToString[Length[affected]] <>
            ") has an infinite marginalized interval. The flat combinations are under \"FlatDirections\", the " <>
            "constrained ones under \"Directions\". ", ""],
          (* two counts, both given when one of them is not 0: single coefficients (the rows of BoundTable) and
             independent combinations *)
          If[nLow > 0 || weakList =!= {},
            ToString[nLow] <> " of " <> ToString[nCoef] <> If[nCoef === 1, " coefficient has", " coefficients have"] <>
            " a " <> If[flat =!= {}, "finite ", ""] <> "marginalized bound below " <> hmNum[weak] <> " TeV. " <>
            ToString[Length[weakList]] <> " independent combination" <>
            If[Length[weakList] === 1, " of coefficients is", "s of coefficients are"] <> " bounded more weakly than " <>
            hmNum[weak] <> " TeV" <> If[weakList === {}, ". ", ": see \"WeakDirections\". "], ""],
          If[nRough > 0, ToString[nRough] <> " of the " <> ToString[Length[dirs]] <> " constrained directions " <>
            If[nRough === 1, "is", "are"] <> " weaker than about a millionth of the strongest scale: in effect " <>
            "unconstrained, the numbers only orders of magnitude. ", ""],
          "A flavor symmetry, fewer variables or priors remove them."]];
  <|"Variables" -> vs, "BestFit" -> MapThread[If[#2, #1, Indeterminate] &, {vhat, okQ}], "Chi2Min" -> chi2min,
    "Bounds" -> bounds, "Covariance" -> covOut, "Correlation" -> corr, "Directions" -> dirs, "FlatDirections" -> flat,
    "WeakDirections" -> weakList, "Spectrum" -> svk, "DeltaChi2" -> N[delta],
    "Settings" -> <|"FlatTolerance" -> N[tol], "WeakScale" -> N[weak], "Fixed" -> fx|>|>];

(* BoundTable of a result of HessianMarginalize: the coefficients (not the SM-input shifts), the strongest
   marginalized bound first; columns individual, marginalized, and their ratio. With "Directions" -> True (the
   default) and at least two coefficients, a second table with the constrained directions, strongest first: beside the
   first in a notebook, below it elsewhere. A row shows the three largest terms of the combination and one bound (the
   directions are uncorrelated); the last row counts the flat ones among the coefficients. *)
BoundTable[hm_?hmResultQ, opts : OptionsPattern[]] /;
  checkOptionNames[BoundTable, Hold[{opts}], {"Quantity", "Digits", "SortBy", "Directions"}] := Module[
  {d = {"Quantity" -> "EffScale", "Digits" -> 3, "SortBy" -> Automatic, "Directions" -> True}, q, dig, sb, dirQ, cs, str,
   order, cell, head, body, main, dirs, nf},
  q = OptionValue[d, {opts}, "Quantity"]; dig = OptionValue[d, {opts}, "Digits"]; sb = OptionValue[d, {opts}, "SortBy"];
  dirQ = OptionValue[d, {opts}, "Directions"];
  If[!BooleanQ[dirQ],
    Print["ERROR: BoundTable -- \"Directions\" must be True or False; got ", ToString[dirQ, InputForm], "."];
    Abort[]];
  (* "SortBy": Automatic = the strongest marginalized bound first, None = the order of the variables *)
  If[!(sb === Automatic || sb === None),
    Print["ERROR: BoundTable -- for a result of HessianMarginalize \"SortBy\" must be Automatic (the strongest ",
          "marginalized bound first) or None (the order of the variables); got ", ToString[sb, InputForm], "."];
    Abort[]];
  If[!optionIsQ[q, {"EffScale", "Coefficient"}],
    Print["ERROR: BoundTable -- \"Quantity\" must be \"EffScale\" or \"Coefficient\"; got ", ToString[q, InputForm], "."];
    Abort[]];
  If[!(IntegerQ[dig] && dig > 0),
    Print["ERROR: BoundTable -- \"Digits\" must be a positive integer (significant figures); got ",
          ToString[dig, InputForm], "."];
    Abort[]];
  cs = Select[hm["Variables"], !hmShiftQ[#] &];
  str[c_] := With[{m = Max[Abs[hm["Bounds"][c]["Marginalized"]]]}, If[m == Infinity, 0., 1./m]];
  order = If[sb === None, cs, SortBy[cs, {-str[#] &}]];
  cell[c_, key_] := With[{int = hm["Bounds"][c][key]}, With[{m = Max[Abs[int]]}, Which[
      m == Infinity, "flat",
      q === "EffScale", sigString[N[1/Sqrt[m]], dig],
      True, sigString[N[m], dig]]]];
  head = If[q === "EffScale",
    {"#", "Wilson Coef.", Row[{Subscript["\[CapitalLambda]", "indiv"], " [TeV]"}],
     Row[{Subscript["\[CapitalLambda]", "marg"], " [TeV]"}], "marg./indiv."},
    {"#", "Wilson Coef.", Subscript["|c|", "indiv"], Subscript["|c|", "marg"], "marg./indiv."}];
  body = MapIndexed[Function[{c, pos}, With[{mi = Max[Abs[hm["Bounds"][c]["Individual"]]],
                                            mm = Max[Abs[hm["Bounds"][c]["Marginalized"]]]},
      {First[pos], c, cell[c, "Individual"], cell[c, "Marginalized"],
       Which[mm == Infinity || mi == Infinity || mi == 0, "--",
             q === "EffScale", sigString[N[Sqrt[mi/mm]], dig], True, sigString[N[mm/mi], dig]]}]], order];
  main = Grid[Prepend[body, head], Frame -> All];
  dirs = Lookup[hm, "Directions", None];
  If[!dirQ || Length[cs] < 2 || dirs === None, Return[main]];
  (* the flat directions of the coefficients: "FlatDirections" also has those of the listed SM-input shifts alone *)
  nf = Length[cs] - Length[dirs];
  body = MapIndexed[Function[{x, pos}, With[{m = Max[Abs[x["Interval"]]]},
      {First[pos], hmDirectionRow[x["Combination"]], sigString[N[If[q === "EffScale", 1/Sqrt[m], m]], dig]}]], dirs];
  If[nf > 0, AppendTo[body, {"", ToString[nf] <> If[nf === 1, " flat direction", " flat directions"], "flat"}]];
  head = {"#", "Direction", If[q === "EffScale", Row[{"\[CapitalLambda]", " [TeV]"}], "|c|"]};
  dirs = Grid[Prepend[body, head], Frame -> All, Alignment -> {{Center, Left, Center}}, ItemSize -> Full];   (* no line breaks *)
  If[TrueQ[$Notebooks], Grid[{{main, dirs}}, Alignment -> {Left, Top}, Spacings -> {3, 0}, ItemSize -> Full], Column[{main, dirs}, Spacings -> 1]]];
(* the three largest terms of a combination (rules coefficient -> component, the largest first), two decimals; a term
   that would show as 0.00 is left out *)
hmDirectionRow[co_List] := Module[{k = Select[Take[co, UpTo[3]], Abs[#[[2]]] >= 0.005 &]},
  Row[Join[Flatten[MapIndexed[{Which[First[#2] > 1, If[#1[[2]] < 0, " - ", " + "], #1[[2]] < 0, "-", True, ""],
      ToString[NumberForm[N[Abs[#1[[2]]]], {3, 2}]], " ", #1[[1]]} &, k], 1],
    If[Length[k] < Length[co], {" + \[Ellipsis]"}, {}]]]];


(* ============================================================
   SingleOperatorBounds and BoundTable -- PUBLIC. The bound on one
   coefficient at a time, every other coordinate at 0 (or at its
   "Fixed" value), read from the arrays.

   SingleOperatorBounds[lik | {liks}, coefficients, opts] returns one
   Association per coefficient and likelihood (coefficients in the
   order given, likelihoods in theirs); coefficients may be left out or
   All = every coordinate of the likelihoods. BoundTable, with the same
   arguments, formats them as a grid, strongest bound first ("Best" ->
   True, the default: with several likelihoods, three columns of the
   best one, and the rows by its bound; "Best" -> False: no such columns,
   the rows by the first likelihood's bound, ties by the next one's).
   Every number to "Digits" significant figures; a number of a bound
   that is not plain (status other than "ok") carries an asterisk, and
   "Notes" -> True adds a column naming likelihood and status.

   One bound: chi2(z) on the line c -> z is a polynomial of degree at
   most 4 (of any even degree on the slice route). The allowed set is
   where chi2(z) < chi2min + "DeltaChi2"; chi2min, the reference
   minimum, depends on "Region":
   - "SM" (default): C0 = the connected interval around z = 0 on which
     chi2(z) < chi2(0) + "DeltaChi2"; chi2min = the lowest value of
     chi2 in C0 (of several equally deep minima, the one nearest 0). A
     minimum behind a barrier more than "DeltaChi2" above the SM point
     is not the reference. "Lower" and "Upper" = the allowed interval
     that contains 0; if none does (zero excluded, or zero in a gap
     between two allowed intervals), the outermost edges of the
     allowed intervals inside C0.
   - "Global": chi2min = the lowest real stationary point on the line
     (the global minimum); "Lower" and "Upper" = the outermost edges.
   Under both, "Intervals" = every allowed interval of the whole line
   (all real roots found with 40 digits, so that no rescaling is
   needed), so two separate allowed regions are both reported
   ("disjoint"), and "Minimum", "Chi2Min" = the reference minimum. The
   bound is relative to that minimum, not to chi2(0). "Scale" =
   max(|Lower|, |Upper|)^(-1/2), in TeV (the weaker side);
   "ScaleLower" / "ScaleUpper" the same per side, Missing["NoBound"]
   when that edge is on the other side of zero ("zero excluded").
   Scales are Missing for a coordinate that is not a Wilson coefficient.
   "Observable" (and "ObservableLower" / "ObservableUpper") is
   ConstrainingObs at the edge, against the point with the coefficient
   at 0.

   When the chi2 on the line is not a polynomial (a remainder depends
   on the coefficient), the interval around the minimum nearest 0 is
   found numerically with Chi2Function: status "numerical", the same
   under both values of "Region". A second allowed region is then not
   looked for, and a point where the chi2 is not a real number counts
   as outside (an edge there: "domain edge").

   Status: "ok", "disjoint" (more than one allowed interval on the
   line), "zero excluded" (both quoted edges of one sign), "numerical",
   "domain edge" (a quoted edge is where the chi2 stops being a real
   number, the end of the domain of a rule or a prediction, not where it
   reaches the level: no limit from the data; with a NOTE),
   "no dependence" (the likelihood does not have the coefficient, or
   does not depend on it on this line), "unbounded" (no minimum on the
   line), "failed". A coefficient that no likelihood has is an ERROR
   unless "AllowAbsent" -> True.
   ============================================================ *)
Options[SingleOperatorBounds] = {"DeltaChi2" -> 4, "Fixed" -> {}, "ConstrainingObs" -> True, "Bins" -> Automatic,
                                 "AllowAbsent" -> False, "Region" -> "SM",
                                 (* the search range of a parameter of a model without a default value (a mass, GeV) *)
                                 "MassRange" -> {250., 2.5*^19},
                                 (* False = the short form, True = every key; the rule that names the
                                    observable at an edge (as EvalPullTable's) *)
                                 "Details" -> False, "RankBy" -> "DeltaChi2"};
Options[BoundTable] = Join[DeleteCases[Options[SingleOperatorBounds], "Details" -> _],
                           {"Sides" -> "Weaker", "Quantity" -> "EffScale", "Digits" -> 3,
                            (* the three columns of the best likelihood; the column of notes *)
                            "Best" -> True, "Notes" -> False,
                            (* the order of the rows *)
                            "SortBy" -> Automatic}];

(* The output of SingleOperatorBounds. The rows of boundsRows keep the internal keys ("Scale",
   "ScaleLower", "ScaleUpper"; BoundTable reads them). "Details" -> True: those rows with the scale keys named
   "EffScale", "EffScaleLower", "EffScaleUpper". Default: per likelihood an association coefficient -> <|"Interval"
   -> {Lower, Upper}, "EffScale" (when the coordinate has a scale), "Observables" -> {at Lower, at Upper} (with
   "ConstrainingObs"; None at an end at infinity), "Status" (only when it is not "ok")|>; one likelihood given alone: that association, a list of
   likelihoods: a list of them. *)
$boundsSingle = False;
boundsFullRow[r_Association] :=
  KeyMap[Replace[{"Scale" -> "EffScale", "ScaleLower" -> "EffScaleLower", "ScaleUpper" -> "EffScaleUpper"}], r];
boundsShortRow[r_Association] := If[MissingQ[r["Lower"]] && MissingQ[r["Upper"]],
  (* no interval ("no dependence", "unbounded", "failed"): the status alone *)
  <|"Status" -> r["Status"]|>,
  Association[
    "Interval" -> {r["Lower"], r["Upper"]},
    (* (a coordinate without a scale -- an SM input shift, a mass -- has none) *)
    If[KeyExistsQ[r, "Scale"] && !MissingQ[r["Scale"]], "EffScale" -> r["Scale"], {}],
    (* not with "ConstrainingObs" -> False *)
    If[KeyExistsQ[r, "ObservableLower"] && !MatchQ[{r["ObservableLower"], r["ObservableUpper"]}, {Missing["NotRequested"] ..}],
      "Observables" -> Replace[{r["ObservableLower"], r["ObservableUpper"]}, Missing["NoBound"] -> None, {1}], {}],
    If[r["Status"] =!= "ok", "Status" -> r["Status"], {}]]];
boundsOutput[rows_List, nl_Integer, details_] := Which[
  TrueQ[details], boundsFullRow /@ rows,
  (* no row (likelihoods without coordinates): one empty association per likelihood *)
  True, With[{per = If[rows === {}, ConstantArray[<||>, nl],
                Module[{k}, Table[Association[(#["Coefficient"] -> boundsShortRow[#]) & /@ rows[[k ;; ;; nl]]], {k, nl}]]]},
    If[TrueQ[$boundsSingle] && nl === 1, First[per], per]]];

boundsLikQ[x_] := (AssociationQ[x] && !hmResultQ[x]) || MatchQ[x, LikelihoodObject[_Association]];
boundsCoeffsQ[x_] := x === All ||
  (ListQ[x] && FreeQ[x, _Rule | _RuleDelayed, {1}] && NoneTrue[x, boundsLikQ]);
boundsPullsQ[lik_Association] := AssociationQ[pullSource[lik]] ||
  ListQ[Lookup[lik, "PullTable", Missing["NotBuilt"]]];

(* the arguments, checked: <|"Liks", "Names", "Arrays", "Coefficients",
   "Fixed", "Delta", "Obs", "Region"|>; "Obs" per likelihood: True, or
   the reason why no observable is named *)
boundsSetup[fn_String, liksIn_List, coeffsIn_, deltaIn_, fixedRaw_, obsOpt_, allowAbsent_, region_,
            massRange_ : {250., 2.5*^19}] := Module[
  {liks, arrs, fixed, fkeys, known, coeffs, bad, unknown, hint, noPulls, noDef, k, o},
  liks = Replace[liksIn, LikelihoodObject[a_Association] :> a, {1}];
  (* a likelihood with a symbolic high scale: at the value "Fixed" gives it *)
  liks = scalePrep[fn, #, fixedRaw] & /@ liks;
  (* a model likelihood: its variables (each line goes through Chi2Slice or
     Chi2Function); its parameters without a default value are left out of
     All, and bounding one is an ERROR *)
  arrs = If[modelLikQ[#], <|"Variables" -> #["Arrays"]["Variables"]|>, accessorArrays[fn, #]] & /@ liks;
  noDef = Union @@ (If[modelLikQ[#], #["Arrays"]["NoDefault"], {}] & /@ liks);
  If[!(accessorRealQ[deltaIn] && N[deltaIn] > 0),
    Print["ERROR: ", fn, " -- \"DeltaChi2\" must be a positive real number; got ",
          ToString[deltaIn, InputForm], "."];
    Abort[]];
  If[!optionIsQ[region, {"SM", "Global"}],
    Print["ERROR: ", fn, " -- \"Region\" must be \"SM\" or \"Global\"; got ", ToString[region, InputForm], "."];
    Abort[]];
  If[!MatchQ[massRange, {lo_?accessorRealQ, hi_?accessorRealQ} /; 0 < N[lo] < N[hi] < Infinity],
    Print["ERROR: ", fn, " -- \"MassRange\" must be {lowest, highest}, two positive real numbers in increasing order ",
          "(the search range of a parameter of a model without a default value, in its units: GeV for a mass); got ",
          ToString[massRange, InputForm], "."];
    Abort[]];
  Do[If[!BooleanQ[o[[2]]],
      Print["ERROR: ", fn, " -- \"", o[[1]], "\" must be True or False; got ",
            ToString[o[[2]], InputForm], "."];
      Abort[]],
    {o, {{"ConstrainingObs", obsOpt}, {"AllowAbsent", allowAbsent}}}];
  fixed = Which[
    AssociationQ[fixedRaw], Normal[fixedRaw],
    ListQ[fixedRaw] && AllTrue[fixedRaw, MatchQ[#, _Rule | _RuleDelayed] &], fixedRaw,
    True,
      Print["ERROR: ", fn, " -- \"Fixed\" must be a list of rules variable -> real number; got ",
            ToString[Short[InputForm[fixedRaw], 3]], "."];
      Abort[]];
  bad = Select[fixed, !accessorRealQ[#[[2]]] &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- the values of \"Fixed\" must be real numbers; got ",
          ToString[bad, InputForm], "."];
    Abort[]];
  fixed = (#[[1]] -> Re[N[#[[2]]]]) & /@ fixed;
  fkeys = First /@ fixed;
  known = AssociationThread[
    (Union @@ MapThread[Union[#1["Variables"], Replace[Lookup[#2, "Variables", {}], Except[_List] -> {}]] &,
                        {arrs, liks}]) -> True];
  coeffs = If[coeffsIn === All,
    Select[DeleteDuplicates[Join @@ (#["Variables"] & /@ arrs)], !MemberQ[fkeys, #] && !MemberQ[noDef, #] &],
    DeleteDuplicates[coeffsIn]];
  bad = Select[Join[coeffs, fkeys], !(KeyExistsQ[known, #] || accessorAtomQ[#]) &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- not parameter atoms (a symbol, a symbol with integer indices, ",
          "or SMP[\"...\"]): ", ToString[bad, InputForm], "."];
    Abort[]];
  bad = Join[Intersection[coeffs, fkeys], Select[Tally[fkeys], #[[2]] > 1 &][[All, 1]]];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- both a coefficient to bound and in \"Fixed\", or twice in \"Fixed\": ",
          ToString[bad, InputForm], "."];
    Abort[]];
  unknown = Select[Join[coeffs, fkeys], !KeyExistsQ[known, #] &];
  If[unknown =!= {} && !allowAbsent,
    hint[v_] := absentHint[v, Keys[known]];
    Print["ERROR: ", fn, " -- not variables of ", If[Length[liks] === 1, "this likelihood", "any of these likelihoods"],
          ": ", StringRiffle[(ToString[#, InputForm] <> hint[#]) & /@ unknown, ", "],
          ". \"AllowAbsent\" -> True keeps them (status \"no dependence\")."];
    Abort[]];
  (* a parameter without a default value (a mass) is bounded by the rule of
     the SM at its infinite value (boundsMass); every OTHER one must be in
     "Fixed" *)
  With[{need = Union @@ Table[If[modelLikQ[liks[[k]]],
                 Union @@ (Complement[liks[[k]]["Arrays"]["NoDefault"], fkeys, {#}] & /@
                           Select[coeffs, MemberQ[arrs[[k]]["Variables"], #] &]), {}], {k, Length[liks]}]},
    If[need =!= {} && coeffs =!= {},
    Print["ERROR: ", fn, " -- ", ToString[need, InputForm], If[Length[need] === 1, " is a parameter", " are parameters"],
          " of a model without a default value (the rules cannot be evaluated with ", If[Length[need] === 1, "it", "them"],
          " at 0): give ", If[Length[need] === 1, "its value", "their values"], " in \"Fixed\"."];
    Abort[]]];
  noPulls = Flatten[Position[liks, _?(! boundsPullsQ[#] &), {1}, Heads -> False]];
  If[obsOpt && noPulls =!= {},
    Print["NOTE: ", fn, " -- no pull rows in ",
          StringRiffle[ToString[Lookup[liks[[#]], "Name", "likelihood " <> ToString[#]]] & /@ noPulls, ", "],
          " (built with \"BuildPullTable\" -> False): no observable is named there. ",
          "BuildPullTable[lik] adds the rows."]];
  <|"Liks" -> liks, "Arrays" -> arrs, "Coefficients" -> coeffs, "Fixed" -> fixed, "Delta" -> N[deltaIn],
    "Names" -> MapIndexed[ToString[Lookup[#1, "Name", "likelihood " <> ToString[First[#2]]]] &, liks],
    "Obs" -> Table[Which[!obsOpt, "NotRequested", MemberQ[noPulls, k], "NoPullRows", True, True],
                   {k, Length[liks]}], "Region" -> region, "MassRange" -> N[massRange]|>];

(* a polynomial chi2 on the line, coefficients cl (lowest power first):
   "NoDependence", "Failed", or <|"Status", "Minimum", "Chi2Min",
   "Intervals", "Lower", "Upper"|>; region "SM" or "Global" (see the
   head of this section) *)
boundsPolynomial[clIn_List, delta_, region_] := Module[
  {wp = With[{pr = Precision[clIn]}, If[NumericQ[pr] && 40 < pr < Infinity, Floor[pr], 40]], cl, z = \[FormalZ], p, deg, sols,
   sp, vals, pmin, zmin, roots, ints, lev, sNeg = -Infinity, sPos = Infinity, lo, up},
  (* 40 digits, or the precision of coefficients formed with more (boundsCertify) *)
  cl = SetPrecision[clIn, wp];
  While[Length[cl] > 1 && Last[cl] == 0, cl = Most[cl]];
  deg = Length[cl] - 1;
  If[deg === 0, Return["NoDependence"]];
  If[OddQ[deg] || Last[cl] < 0,
    Return[<|"Status" -> "unbounded", "Minimum" -> Missing["Unbounded"], "Chi2Min" -> Missing["Unbounded"],
             "Intervals" -> {{-Infinity, Infinity}}, "Lower" -> -Infinity, "Upper" -> Infinity|>]];
  p = cl . z^Range[0, deg];
  sols = Quiet[NSolve[D[p, z] == 0, z, Reals, WorkingPrecision -> wp]];
  If[!MatchQ[sols, {{_Rule} ..}], Return["Failed"]];
  sp = z /. sols; vals = (p /. z -> #) & /@ sp;
  pmin = Min[vals];
  (* of several equally deep minima, the one nearest 0 *)
  zmin = First[SortBy[Pick[sp, (# <= pmin + 10^-12 (1 + Abs[pmin])) & /@ vals], Abs]];
  (* "SM": the reference minimum is the lowest point of C0, the connected
     interval around 0 on which chi2 < chi2(0) + delta. Its lowest point
     is a stationary point (at the ends of C0 the chi2 is above chi2(0)),
     and the stationary points in C0 are those met walking out from 0
     before the first one at or above chi2(0) + delta (a barrier): sNeg,
     sPos = the positions of those two barriers. Between the end of C0
     and its barrier the chi2 stays at or above chi2(0) + delta, so an
     allowed interval below a level <= chi2(0) + delta is inside C0 if
     and only if it lies between sNeg and sPos. *)
  If[region === "SM",
    Module[{thr = cl[[1]] + SetPrecision[delta, wp], pts = Transpose[{sp, vals}], side, neg, pos, c0},
      (* per side, nearest 0 first: the stationary points before the barrier, and the barrier's position *)
      side[s_] := Module[{l = SortBy[Select[pts, s #[[1]] > 0 &], Abs[First[#]] &], k},
        k = LengthWhile[l, #[[2]] < thr &];
        {Take[l, k], If[k < Length[l], l[[k + 1, 1]], s Infinity]}];
      {neg, sNeg} = side[-1]; {pos, sPos} = side[1];
      c0 = Join[neg, Select[pts, #[[1]] == 0 &], pos];
      If[c0 === {}, pmin = None,
        pmin = Min[c0[[All, 2]]];
        zmin = First[SortBy[Select[c0, #[[2]] <= pmin + 10^-12 (1 + Abs[pmin]) &][[All, 1]], Abs]]]];
    If[pmin === None, Return["Failed"]]];
  (* the level with 40 digits too: with a machine number in the equation
     NSolve works with machine precision and can lose roots (the second
     allowed region of 1e16 (z - z^2)^2) *)
  lev = pmin + SetPrecision[delta, wp];
  sols = Quiet[NSolve[p - lev == 0, z, Reals, WorkingPrecision -> wp]];
  If[!MatchQ[sols, {{_Rule} ..}], Return["Failed"]];
  roots = Union[z /. sols, SameTest -> (Abs[#1 - #2] <= 10^-20 (Abs[#1] + Abs[#2]) &)];
  ints = Select[Partition[roots, 2, 1], ((p /. z -> Mean[#]) - lev) < 0 &];
  (* two allowed intervals that touch are one *)
  ints = Fold[If[#1 =!= {} && #1[[-1, 2]] == #2[[1]], Append[Most[#1], {#1[[-1, 1]], #2[[2]]}],
                 Append[#1, #2]] &, {}, ints];
  If[ints === {}, Return["Failed"]];
  (* every stationary point below the level must be in an allowed interval *)
  If[!AllTrue[Pick[sp, (# < lev) & /@ vals], Function[x, AnyTrue[ints, #[[1]] <= x <= #[[2]] &]]],
    Return["Failed"]];
  (* Is the point 0 on the level, to the rounding of the coefficients (a
     measurement exactly "DeltaChi2" from 0)? Then the edge next to 0 IS 0:
     otherwise an edge of 6e-17 would read as "zero excluded". Decided
     from the chi2 at 0 (cl[[1]]), within 64 units of rounding of the
     numbers that make the level; an edge that is small for another reason
     stays as it is (a residual 2 + 4e-13 away: 4e-13, "zero excluded"). *)
  If[Abs[cl[[1]] - lev] <= 2^-46 (Abs[cl[[1]]] + Abs[pmin] + Abs[delta]),
    With[{near = First[SortBy[Flatten[ints], Abs]]},
      If[Abs[near] <= 10^-6 Max[Abs[Flatten[ints]]], ints = ints /. near -> 0]]];
  (* the quoted edges: "Global" the outermost; "SM" the interval that
     contains 0, else the outermost edges of the intervals inside C0 *)
  {lo, up} = If[region === "SM",
    Module[{in0 = Select[ints, #[[1]] <= 0 <= #[[2]] &], inC0 = Select[ints, sNeg < #[[1]] && #[[2]] < sPos &]},
      Which[in0 =!= {}, First[in0], inC0 =!= {}, {inC0[[1, 1]], inC0[[-1, 2]]}, True, {None, None}]],
    {ints[[1, 1]], ints[[-1, 2]]}];
  If[lo === None, Return["Failed"]];
  ints = N[ints]; {lo, up} = N[{lo, up}];
  <|"Status" -> Which[Length[ints] > 1, "disjoint", lo > 0 || up < 0, "zero excluded", True, "ok"],
    "Minimum" -> N[zmin], "Chi2Min" -> N[pmin], "Intervals" -> ints,
    "Lower" -> lo, "Upper" -> up|>];

(* a chi2 on the line that is not a polynomial: the interval around the
   minimum nearest 0, from values of Chi2Function only. Same results as
   boundsPolynomial, with status "numerical". *)
boundsNumerical[lik_Association, c_, fx_List, delta_] := Module[
  {f, g, x, h = 10.^-3, g0, gp, gm, d1 = 0., d2 = 0., s = 1., x0 = 0., fm, zmin, pmin, lev, edge, lo, up, dom = {}},
  f = Chi2Function[lik, {c}, "Fixed" -> fx];
  (* a point where the chi2 is not a real number counts as outside *)
  g[y_?NumericQ] := Block[{Print},
    CheckAbort[With[{v = f[y]}, If[accessorRealQ[v], Re[N[v]], Infinity]], Infinity]];
  g0 = g[0.];
  If[!NumericQ[g0], Return["Failed"]];
  (* the width of the allowed interval, from second differences at a step
     that is adapted to it (wider while no curvature is seen) *)
  Do[
    gp = g[h]; gm = g[-h];
    If[!(NumericQ[gp] && NumericQ[gm]), h = h/10.; Continue[]];
    d1 = (gp - gm)/(2 h); d2 = (gp + gm - 2 g0)/h^2;
    s = If[d2 > 0, Sqrt[2 delta/d2], 100. h];
    x0 = If[d2 > 0 && Abs[d1/d2] < 10. s, -d1/d2, 0.];
    If[d2 > 0 && 0.02 < s/h < 50., Break[]];
    h = s/10.,
    {16}];
  If[TrueQ[gp == g0 == gm], Return["NoDependence"]];
  fm = Quiet[FindMinimum[g[x], {x, x0, x0 + s/10.}]];
  {pmin, zmin} = If[MatchQ[fm, {_?NumericQ, {_ -> _?NumericQ}}] && fm[[1]] <= Min[g0, g[x0]],
    {fm[[1]], fm[[2, 1, 2]]}, If[g[x0] < g0, {g[x0], x0}, {g0, 0.}]];
  lev = pmin + delta;
  (* 1. outward in steps growing by 1.5, each step checked at 16 points, to a first point b at or above the level;
     2. the scan of [zmin, b] at $boundsScanPoints points: at each local maximum of the samples the peak is refined by a
        golden-section search, so that an excluded band narrower than the grid step is still found; the first point at or
        above the level, sampled or refined, and the allowed point before it bracket the edge, which bisection finds.
     (For a mixing angle, chi2 = A Sin[theta]^4, the march alone can jump over the excluded bands to a later allowed
     interval, for A just above the level also with its 16 points.) An excluded band is missed only when it lies
     with other wiggles inside one grid step, or when the march finds no excluded point (then the side is unbounded). *)
  edge[dir_] := Module[{a = zmin, b = None, step = s/4., k = 0, q, i, ps, vs, j, brk = None},
    While[b === None && k < 80,
      Do[q = a + dir step i/16.; If[!(g[q] < lev), b = q; Break[]], {i, 16}];
      If[b === None, a = a + dir step; step *= 1.5; k++, a = q - dir step/16.]];
    If[b === None, Return[dir Infinity]];
    ps = zmin + (b - zmin) Range[0, $boundsScanPoints]/N[$boundsScanPoints];
    vs = g /@ ps;
    Do[
      If[!(vs[[j]] < lev), brk = {ps[[j - 1]], ps[[j]]}; Break[]];
      If[j < Length[ps] && vs[[j]] > vs[[j - 1]] && vs[[j]] >= vs[[j + 1]],
        Module[{lo = ps[[j - 1]], hi = ps[[j + 1]], r = (Sqrt[5.] - 1)/2, x1, x2, f1, f2, n},
          x1 = hi - r (hi - lo); x2 = lo + r (hi - lo); f1 = g[x1]; f2 = g[x2];
          Do[If[f1 < f2, lo = x1; x1 = x2; f1 = f2; x2 = lo + r (hi - lo); f2 = g[x2],
                         hi = x2; x2 = x1; f2 = f1; x1 = hi - r (hi - lo); f1 = g[x1]], {n, 40}];
          If[!(Max[f1, f2] < lev), brk = {ps[[j - 1]], If[f1 >= f2, x1, x2]}; Break[]]]],
      {j, 2, Length[ps]}];
    {a, b} = brk;
    Do[With[{m = (a + b)/2.}, If[g[m] < lev, a = m, b = m]], {60}];
    (* the chi2 stops being a real number there: the end of the domain of a rule, no crossing of the level. The edge is
       then the last point where it is real: the rounded middle can lie outside *)
    If[g[b] === Infinity, AppendTo[dom, If[dir < 0, "Lower", "Upper"]]; a, (a + b)/2.]];
  lo = edge[-1]; up = edge[1];
  <|"Status" -> If[dom === {}, "numerical", "domain edge"], "Minimum" -> zmin, "Chi2Min" -> pmin,
    "Intervals" -> {{lo, up}}, "Lower" -> lo, "Upper" -> up, "DomainEdges" -> dom|>];
(* the NOTE of the status "domain edge": sides = those of "Lower", "Upper" that are the end of the domain *)
boundsDomainNote[fn_String, name_, c_, sides_List, row_] := Print["NOTE: ", fn, " -- ", name, ": at the ",
  StringRiffle[Map[ToLowerCase[#] <> " edge " <> ToString[row[#]] &, sides], " and the "], " of ", ToString[c, InputForm],
  " the chi2 stops being a real number (the end of the domain of a rule or a prediction) before it reaches the level: ",
  If[Length[sides] === 1, "that edge is not a limit", "these edges are not limits"], " from the data (status \"domain edge\")."];

(* ---- the limit on a mass ----
   For a parameter p of a model without a default value (the rules or the
   scale cannot be evaluated with it at 0: a mass), the others given in
   "Fixed", the SM-side rule with "p is infinite" in place of "the
   coefficient is 0":
   1. chi2(SM) = the chi2 with every coefficient at 0 (the other variables
      at their values); the model must approach it at the top of the search
      range: if the chi2 there differs from it by more than 1e-3 "DeltaChi2"
      the model does not decouple there, an ERROR;
   2. C0 = the connected range, coming down from the top, on which
      chi2 < chi2(SM) + Delta;
   3. the reference minimum = the lowest chi2 in C0, the SM point (p =
      Infinity, chi2(SM)) included ("Minimum", "Chi2Min");
   4. "Intervals" = every range of the search range on which chi2 < that
      minimum + Delta (Infinity as the upper end of the range that reaches
      the top);
   5. "Lower" = the lower edge of the range that reaches the top, "Upper" =
      Infinity; none reaches the top (the data exclude the SM on this
      line): the outermost edges of the ranges inside C0, both finite,
      status "zero excluded"; more than one range: "disjoint";
   6. a range that reaches the bottom of the search range: "Lower" = the
      bottom, status "below range", with a NOTE;
   7. a quoted edge at which the chi2 stops being a real number before it
      reaches the level (Sqrt[1 - (1000/M)^2] below 1000): status "domain
      edge", with a NOTE.
   "Region" -> "Global": the global minimum over the search range (the SM
   point included) and the outermost edges. The search range: "MassRange"
   (default 250 GeV to 2.5e19 GeV), in the units of the parameter,
   intersected with the values at which the scale of the model stays in
   the range of the evolution data (found on the grid, its ends refined by
   bisection); scanned in ln p with 20 points per decade, each crossing
   refined by bisection (50 steps of the grid step, about 1e-16 in ln p),
   a minimum below chi2(SM) by golden-section search between the grid
   points around it. A dip narrower than the grid step can be missed.
   No "Scale" in TeV. The observables at the edges: ConstrainingObs at the
   edge against the SM point (every coefficient at 0). *)
(* localsCleared[{symbols}, body] -- body, then the symbols cleared on every exit: a normal one, Return (it passes
   through to the enclosing Module), Throw or an Abort. For the locals of a Module that the kernel would otherwise keep:
   local functions that refer to one another, a memoized one, or an abort caught inside one of them keep the whole web
   of locals alive (the code is in Global`: they stay as Global`name$nnn with their values). *)
SetAttributes[localsCleared, HoldAll];
localsCleared[syms_List, body_] := Internal`WithLocalSettings[Null, body, Clear @@ Unevaluated[syms]];
$boundsMassPerDecade = 20;
$boundsScanPoints = 1000;     (* the scan of the numerical route of a bound (boundsNumerical) *)
$boundsMassDecoupling = 10.^-3;      (* of "DeltaChi2" *)
(* the chi2 with every coefficient at 0 (the SM), the other variables at
   their values in fx, and the priors on symbols other than p *)
modelSMChi2[fn_String, lik_Association, p_, fx_List] := Module[
  {ma = lik["Arrays"], under, pass, fxA = Association[fx], ulik, fixU, f},
  under = ma["Under"]; pass = modelUnderVars[under][[ma["PCols"]]];
  ulik = <|lik, "Arrays" -> under, "Variables" -> under["Variables"]|>;
  fixU = Join[If[scaleArraysQ[under], {under["ScaleSymbol"] -> 1000.}, {}],
              Select[fx, MemberQ[pass, First[#]] &]];
  f = Chi2Function[ulik, {}, "Fixed" -> fixU];
  f[] + Total[((priorKeyValue[#[[1]], Lookup[fxA, Key[#], 0.] &] - #[[2, 1]])/#[[2, 2]])^2 & /@
               Select[ma["Priors"], !MemberQ[priorVars[First[#]], p] &]]];
(* the name of the observable at a point of a model likelihood against the
   SM point (every coefficient at 0; the parameters as at the point) *)
modelSMObs[fn_String, lik_Association, point_List] := Module[{at, uv, ma = lik["Arrays"]},
  at = modelAtPoint[fn, lik, point];
  uv = modelUnderVars[ma["Under"]];
  Replace[ConstrainingObs[at["Lik"], at["Point"], "Reference" -> Join[Thread[uv[[ma["XCols"]]] -> 0.], at["Point"]],
                          "AllowAbsent" -> True, "Bins" -> $boundsBins, "RankBy" -> $boundsRankBy],
    {{n_, _} :> n, _ -> Missing["Failed"]}]];
boundsMass[fn_String, lik_Association, name_String, c_, delta_, fx_List, obs_, edges_, region_, massRange_List] := Module[
  {ma = lik["Arrays"], f, g, gm, scaleQ, sc, okQ, bisect, loV = N[massRange[[1]]], hiV = N[massRange[[2]]], lo, hi, ngrid,
   ss, vq, iTop, iBot, chiSM, gtop, gv, lev0, kk, c0Start, cand, imin, pmin, zmin, smin, golden, lev, allowed, runs,
   edge, ints, domQ, dom, topRun, quoted, status, lower, upper, bottomQ, obsAt, row},
  (* The local functions refer to one another and to f (the function of the chi2: 0.04 to 1.2 GB with a scale function),
     and an evaluation of f can abort inside gm (caught there): the kernel then never frees these symbols, and every limit
     on a mass would keep its f. Every local is cleared on every exit (a normal one, Return, an ERROR's Abort):
     localsCleared. *)
  localsCleared[{ma, f, g, gm, scaleQ, sc, okQ, bisect, loV, hiV, lo, hi, ngrid, ss, vq, iTop, iBot, chiSM, gtop, gv, lev0, kk,
                 c0Start, cand, imin, pmin, zmin, smin, golden, lev, allowed, runs, edge, ints, domQ, dom, topRun, quoted, status, lower,
                 upper, bottomQ, obsAt, row},
  lo = Log[loV]; hi = Log[hiV];
  (* a prior on the bounded mass: an ERROR (the decoupling test below does not catch a prior centered at the top of the
     search range) *)
  If[MemberQ[priorAllVars[First /@ Lookup[ma, "Priors", {}]], c],
    Print["ERROR: ", fn, " -- ", name, ": a prior is on ", ToString[c, InputForm], ", the parameter being bounded; the ",
          "limit on a mass (the rule of the SM at its infinite value) is not defined with it. Bound it on a likelihood ",
          "without that prior, or bound another parameter."];
    Abort[]];
  f = Chi2Function[lik, {c}, "Fixed" -> fx];
  (* a point where the chi2 is not a real number counts as outside (as on the
     numerical route); gm at a value of p, g at its logarithm (the ends of the
     range at their values, not Exp[Log[...]]) *)
  gm[m_?NumericQ] := Block[{Print}, CheckAbort[With[{v = f[m]}, If[accessorRealQ[v], Re[N[v]], Infinity]], Infinity]];
  g[s_?NumericQ] := gm[Which[s === lo, loV, s === hi, hiV, True, Exp[s]]];
  (* x on the side where test is True, after n halvings of [a, b] (test[a] =!= test[b]) *)
  bisect[test_, a_, b_, n_] := Module[{l = a, r = b, m, ta = test[a]},
    Do[m = (l + r)/2; If[test[m] === ta, l = m, r = m], {n}]; If[ta, l, r]];
  ngrid[a_, b_] := Max[2, Ceiling[$boundsMassPerDecade (b - a)/Log[10.]]];
  (* 1. the search range, intersected with the values at which the scale stays in the range of the data *)
  scaleQ = modelScaleQ[ma] && MemberQ[likelihoodVariables[ma["Scale"]], c];
  If[scaleQ,
    sc = ma["Scale"] /. Dispatch[Join[Select[fx, MemberQ[ma["Parameters"], First[#]] &],
                                      Thread[DeleteCases[ma["Parameters"], c | Alternatives @@ (First /@ fx)] -> 0]]];
    okQ[s_] := modelScaleInRangeQ[Quiet[N[sc /. c -> Exp[s]]]];
    ss = Subdivide[lo, hi, ngrid[lo, hi]]; ss[[1]] = lo; ss[[-1]] = hi; vq = okQ /@ ss;
    If[NoneTrue[vq, TrueQ],
      Print["ERROR: ", fn, " -- ", name, ": the high scale of the model, ", ToString[ma["Scale"], InputForm],
            ", is outside the range of the evolution data, ", scaleRange[][[1]], " to ", scaleRange[][[2]], " GeV, for every ",
            ToString[c, InputForm], " in the search range ", ToString[N[massRange], InputForm], " (\"MassRange\")."];
      Abort[]];
    iTop = Last[Flatten[Position[vq, True]]]; iBot = iTop;
    While[iBot > 1 && vq[[iBot - 1]], iBot--];
    If[iTop < Length[ss], hi = bisect[okQ, ss[[iTop]], ss[[iTop + 1]], 60]; hiV = Exp[hi]];
    If[iBot > 1, lo = bisect[okQ, ss[[iBot]], ss[[iBot - 1]], 60]; loV = Exp[lo]]];
  (* 2. the grid, chi2(SM), the decoupling *)
  ss = Subdivide[lo, hi, ngrid[lo, hi]]; ss[[1]] = lo; ss[[-1]] = hi;
  chiSM = modelSMChi2[fn, lik, c, fx];
  gtop = f[hiV];                                (* (an ERROR of the function is not hidden here) *)
  If[!(accessorRealQ[gtop] && Abs[gtop - chiSM] <= $boundsMassDecoupling delta),
    Print["ERROR: ", fn, " -- ", name, ": at the top of the search range, ", ToString[c, InputForm], " = ", hiV,
          ", the chi2 is ", ToString[gtop, InputForm], ", not that of the SM (every coefficient at 0), ", chiSM,
          " (more than ", $boundsMassDecoupling, " \"DeltaChi2\" apart): the model does not decouple there, and the ",
          "limit on ", ToString[c, InputForm], " (the rule of the SM at its infinite value) is not defined. If the ",
          "top of the search range was set by hand, raise it (\"MassRange\" -> {lowest, highest}); otherwise check ",
          "that every rule vanishes as ", ToString[c, InputForm], " grows and that no prior is on ",
          ToString[c, InputForm], " itself, or bound another parameter."];
    Abort[]];
  gv = g /@ ss; gv[[-1]] = Re[N[gtop]];
  (* the same chi2 everywhere (the rules vanish on this line, y = 0): no dependence *)
  If[Max[Abs[gv - chiSM]] <= 10.^-12 (1 + Abs[chiSM]), Return["NoDependence", Module]];
  (* 3. C0, from the top down *)
  lev0 = chiSM + delta;
  kk = Length[ss]; While[kk >= 1 && gv[[kk]] < lev0, kk--];
  c0Start = kk + 1;                             (* the first grid point of C0 *)
  (* 4. the reference minimum: the lowest chi2 in C0 ("SM") or anywhere ("Global"), the SM point included *)
  cand = If[region === "SM", Range[c0Start, Length[ss]], Range[Length[ss]]];
  imin = cand[[First[Ordering[gv[[cand]], 1]]]];
  If[gv[[imin]] < chiSM - dcTieTol[chiSM],
    (* golden-section search between the grid points around it (inside C0 for "SM") *)
    golden[a0_, b0_] := Module[{a = a0, b = b0, r = (Sqrt[5.] - 1)/2, x1, x2, f1, f2},
      x1 = b - r (b - a); x2 = a + r (b - a); f1 = g[x1]; f2 = g[x2];
      Do[If[f1 < f2, b = x2; x2 = x1; f2 = f1; x1 = b - r (b - a); f1 = g[x1],
                     a = x1; x1 = x2; f1 = f2; x2 = a + r (b - a); f2 = g[x2]], {80}];
      If[f1 < f2, {x1, f1}, {x2, f2}]];
    {smin, pmin} = golden[ss[[Max[imin - 1, First[cand]]]], ss[[Min[imin + 1, Last[cand]]]]];
    If[gv[[imin]] < pmin, {smin, pmin} = {ss[[imin]], gv[[imin]]}];
    zmin = Exp[smin];
    (* the minimum joins the grid, so that a dip between two grid points is not lost *)
    With[{pos = LengthWhile[ss, # < smin &]},
      If[0 < pos < Length[ss] && ss[[pos + 1]] != smin,
        ss = Insert[ss, smin, pos + 1]; gv = Insert[gv, pmin, pos + 1]; If[c0Start > pos, c0Start++]]],
    pmin = chiSM; zmin = Infinity];
  (* 5. the allowed ranges at the level, each crossing refined *)
  lev = pmin + delta;
  allowed = (# < lev) & /@ gv;
  runs = Map[{First[#], Last[#]} &, Select[Split[Range[Length[ss]], allowed[[#1]] === allowed[[#2]] &], allowed[[First[#]]] &]];
  (* i allowed, j not: the edge, and whether the chi2 stops being a real number there (the end of the domain of a rule,
     no crossing of the level: status "domain edge") *)
  edge[i_, j_] := Module[{l = ss[[i]], r = ss[[j]], m},
    Do[m = (l + r)/2; If[g[m] < lev, l = m, r = m], {50}]; {Exp[l], g[r] === Infinity}];
  ints = Map[{If[#[[1]] === 1, {loV, False}, edge[#[[1]], #[[1]] - 1]],
              If[#[[2]] === Length[ss], {Infinity, False}, edge[#[[2]], #[[2]] + 1]]} &, runs];
  domQ = Map[#[[All, 2]] &, ints]; ints = Map[#[[All, 1]] &, ints];
  If[ints === {},
    Print["WARNING: ", fn, " -- no limit found for ", ToString[c, InputForm], " in ", name, " (status \"failed\")."];
    Return[<|"Status" -> "failed", Association[(# -> Missing["Failed"]) & /@ {"Minimum", "Chi2Min", "Lower", "Upper",
      "Scale", "ScaleLower", "ScaleUpper", "Observable", "ObservableLower", "ObservableUpper"}],
      "Intervals" -> {}, "SearchRange" -> {loV, hiV}|>, Module]];
  (* 6. the quoted edges *)
  topRun = Select[Range[Length[runs]], runs[[#, 2]] === Length[ss] &];
  quoted = If[region === "SM",
    Which[topRun =!= {}, topRun,
          True, Select[Range[Length[runs]], runs[[#, 1]] >= c0Start &]],
    Range[Length[runs]]];
  If[quoted === {}, quoted = Range[Length[runs]]];
  lower = ints[[First[quoted], 1]]; upper = ints[[Last[quoted], 2]];
  bottomQ = runs[[First[quoted], 1]] === 1;
  dom = Pick[{"Lower", "Upper"}, {domQ[[First[quoted], 1]], domQ[[Last[quoted], 2]]}];
  If[dom =!= {}, boundsDomainNote[fn, name, c, dom, <|"Lower" -> lower, "Upper" -> upper|>]];
  status = Which[bottomQ, "below range", dom =!= {}, "domain edge", Length[ints] > 1, "disjoint", upper =!= Infinity, "zero excluded", True, "ok"];
  If[bottomQ,
    Print["NOTE: ", fn, " -- ", name, ": the allowed range of ", ToString[c, InputForm], " reaches the bottom of the ",
          "search range, ", loV, ": the limit is below it, and \"Lower\" is that bottom (status \"below range\"). ",
          "\"MassRange\" -> {lowest, highest} widens the search."]];
  (* the observables at the edges, against the SM point *)
  obsAt[x_, side_] := Which[obs =!= True, Missing[obs], edges =!= All && side =!= "Lower", Missing["NotComputed"],
    !NumericQ[x] || x === Infinity, Missing["NoBound"], True, modelSMObs[fn, lik, Join[{c -> x}, fx]]];
  row = <|"Status" -> status, "Minimum" -> zmin, "Chi2Min" -> pmin, "Intervals" -> ints, "Lower" -> lower,
    "Upper" -> upper, "Scale" -> Missing["NotAWilsonCoefficient"], "ScaleLower" -> Missing["NotAWilsonCoefficient"],
    "ScaleUpper" -> Missing["NotAWilsonCoefficient"],
    "ObservableLower" -> obsAt[lower, "Lower"], "ObservableUpper" -> obsAt[upper, "Upper"], "SearchRange" -> {loV, hiV}|>;
  <|row, "Observable" -> row["ObservableLower"]|>]];

(* ---- all lines of one likelihood at once ----
   On the line of coefficient p (the others at 0 or fixed) the residual
   of every bin is r0 - a_p z - b_p z^2, as long as no remainder depends
   on p. boundsLineData takes r0 (bins), a and b (bins x coefficients)
   from the arrays restricted to the listed coefficients, once:
     "R0", "A", "B"; "Col" = per listed coefficient its column (0: not a
     coordinate); "OK" = per column, whether the line is of that form (no
     remainder depends on the coefficient, and every remainder is a real
     number at the point); "R" = the restricted arrays.
   The chi2 on the line is then the quartic of boundsQuartics, and the
   pull rows at any point of any line follow from the same three arrays
   (boundsObsNames). Before, each coefficient took one symbolic slice
   (14 ms) and four evaluations of all residuals for the two observables
   (20 ms): 24 s for 705 coefficients. *)
boundsLineData[fn_String, lik_Association, arr_Association, coeffs_List, fx_List] := Module[
  {cols, cfix, others, present, R, nb, kp, remV, ok, globalOK = True, col, b},
  {cols, cfix, others} = accessorResolve[fn, lik, arr, coeffs, fx, True];
  present = Flatten[Position[cols, _?Positive, {1}, Heads -> False]];
  R = arraysRestrict[arr, cols[[present]], cfix, others, 0, fn];
  nb = Length[R["R0"]]; kp = R["N"];
  (* the remainders with every listed coefficient at 0 (exact, as on a slice) *)
  remV = ConstantArray[0., nb]; ok = ConstantArray[True, kp];
  Scan[Function[e, With[{v = Quiet[e["Value"] /. Thread[e["Vars"] -> 0]]},
    If[accessorRealQ[v], remV[[e["Bin"]]] = Re[N[v]], globalOK = False];
    ok[[e["Idx"]]] = False]], R["Rem"]];
  col = ConstantArray[0, Length[coeffs]]; col[[present]] = Range[kp];
  b = If[R["Slots"] === {} || kp === 0 || nb === 0, ConstantArray[0., {nb, kp}],
    Normal[R["Seg"] . (R["U"] (R["Q"] . R["U"]))]];
  <|"R" -> R, "R0" -> R["R0"] - remV, "A" -> If[kp === 0 || nb === 0, ConstantArray[0., {nb, kp}], Normal[R["A"]]],
    "B" -> b, "Col" -> col, "OK" -> If[globalOK, ok, ConstantArray[False, kp]]|>];

(* the coefficients {c0, c1, c2, c3, c4} of the chi2 on each line (one
   row per column of the line data), or None for a column whose line is
   not of the form above or whose coefficients are not real numbers.
   Block by block, as sums of squares: with W = F^T F (arraysBlockFactor,
   as in the symbolic chi2), s0 = F r0, sa = F a, sb = F b,
     c0 = s0.s0, c1 = -2 s0.sa, c2 = sa.sa - 2 s0.sb, c3 = 2 sa.sb, c4 = sb.sb.
   Contracting W itself loses the digits that a strongly correlated block
   cancels (correlation 1 - 1e-15: an edge off by 6%). A block whose factor
   is not accepted is contracted with
   W itself. Everything is done with 40 digits (the stored numbers are
   exact binary values) and the coefficients are returned with them:
   where a line has a second minimum far out its terms cancel, and in
   machine precision the quartic would be wrong there (HL-LHC Higgs data,
   CHe[2,2]: terms of 1e10 at c = -59,000 against a chi2 of order one,
   chi2min -1e-5 instead of 0, edges near 0 off by 1e-6, the region around
   0 lost at a level of 1e-6). Only the columns that a block's bins contain
   are contracted. *)
boundsQuartics[L_Association] := Module[
  {R = L["R"], r0 = L["R0"], a = L["A"], b = L["B"], nb, kp, c0, c1, c2, c3, c4, cl, hp = SetPrecision[#, 40] &,
   pMu, pSig},
  nb = Length[r0]; kp = R["N"];
  If[kp === 0, Return[{}]];
  pMu = hp[R["PriorMu"]]; pSig = hp[R["PriorSig"]];
  c0 = hp[R["PriorConst"]] + Total[(pMu/pSig)^2];
  c1 = c2 = c3 = c4 = ConstantArray[0, kp];
  If[nb > 0,
    Scan[Function[blk, Module[{idx = arraysBlockBins[blk], w = blk["W"], f, act, s0, sa, sb, wr, wa, wb},
      (* the coefficients that the block's bins contain *)
      act = Flatten[Position[Unitize[Total[Abs[a[[idx]]] + Abs[b[[idx]]]]], 1, {1}, Heads -> False]];
      s0 = hp[r0[[idx]]]; sa = hp[a[[idx, act]]]; sb = hp[b[[idx, act]]];
      (* one bin: W itself (nothing cancels); otherwise the factor, if accepted *)
      f = If[Length[idx] === 1, $Failed, blockFactor[blk]];
      If[f =!= $Failed,
        f = hp[f]; s0 = f . s0;
        c0 += s0 . s0;
        If[act =!= {},
          sa = f . sa; sb = f . sb;
          c1[[act]] += -2 (s0 . sa); c2[[act]] += Total[sa^2] - 2 (s0 . sb);
          c3[[act]] += 2 Total[sa sb]; c4[[act]] += Total[sb^2]],
        (* one bin, or no factor: W itself (its two halves added with the 40 digits) *)
        w = With[{wp = hp[w]}, (wp + Transpose[wp])/2];
        wr = w . s0; c0 += s0 . wr;
        If[act =!= {},
          wa = w . sa; wb = w . sb;
          c1[[act]] += -2 (wr . sa); c2[[act]] += Total[sa wa] - 2 (wr . sb);
          c3[[act]] += 2 Total[sa wb]; c4[[act]] += Total[sb wb]]]]], R["Blocks"]]];
  MapThread[(c1[[#1]] += -2 #2/#3^2; c2[[#1]] += 1/#3^2) &, {R["PriorIdx"], pMu, pSig}];
  (* a prior on a combination: on the line of coordinate k its value is P[[., k]] x + offset *)
  With[{cmb = Lookup[R, "PriorCombo", None]}, If[AssociationQ[cmb] && Length[cmb["Mu"]] > 0,
    With[{d = hp[(cmb["Off"] - cmb["Mu"])], sg = hp[cmb["Sig"]], pn = hp[Normal[cmb["P"]]]},
      c0 += Total[(d/sg)^2]; c1 += 2 Transpose[pn] . (d/sg^2); c2 += Transpose[pn^2] . (1/sg^2)]]];
  cl = Transpose[{ConstantArray[c0, kp], c1, c2, c3, c4}];
  MapThread[If[#2 && VectorQ[#1, accessorRealQ], Re[#1], None] &, {cl, L["OK"]}]];

(* boundsObsNames[fn, lik, L, coeffs, fx, pts] -- ConstrainingObs at many
   points at once: pts = {{k, x}, ...}, the point with coefficient
   coeffs[[k]] at x, against the point with it at 0 (the others fixed or
   0 in both). The name of the row that $boundsRankBy ranks first, chosen
   as EvalPullTable and ConstrainingObs choose it (exact values; a row
   whose rounding allows another choice: Missing["Ambiguous"]). The pull
   rows are evaluated for all points in one product. $Failed when that
   is not possible (rows only in symbolic form, rows that share a bin,
   a line that is not of the form of boundsLineData, values that are not
   real): the caller then asks ConstrainingObs point by point. *)
boundsObsNames[fn_String, lik_Association, L0_Association, coeffs_List, fx_List, pts_List] := Module[
  {pa = Lookup[lik, "PullArrays", Missing["NotBuilt"]], src = pullSource[lik], L, rows, obsIdx, priIdx,
   bins, nb, wp, seg, r0, ks, xs, cs, rm, ra, v, vR, eV, eR, eps = $MachineEpsilon, fac,
   fxA = Association[fx], pv, i, vS, eS, dr},
  If[pts === {}, Return[{}]];
  If[!(AssociationQ[pa] && AssociationQ[src]), Return[$Failed]];
  L = If[pa["Source"] === Automatic, L0, boundsLineData[fn, lik, src, coeffs,
         Select[fx, MemberQ[src["Variables"], #[[1]]] &]]];
  ks = pts[[All, 1]]; xs = N[pts[[All, 2]]];
  cs = L["Col"][[ks]];
  If[AnyTrue[cs, # > 0 && !L["OK"][[#]] &] || MemberQ[L["OK"], False] && MemberQ[cs, 0], Return[$Failed]];
  rows = pa["Rows"];
  obsIdx = Flatten[Position[rows, _?(KeyExistsQ[#, "Bins"] &), {1}, Heads -> False]];
  priIdx = Complement[Range[Length[rows]], obsIdx];
  r0 = L["R0"]; nb = Length[r0];
  bins = rows[[obsIdx]][[All, "Bins"]];
  If[Length[Union @@ bins] =!= Total[Length /@ bins], Return[$Failed]];
  v = ConstantArray[0., {Length[rows], Length[pts]}]; vR = ConstantArray[0., Length[rows]];
  eV = v; eR = vR; vS = v; eS = v;
  If[obsIdx =!= {},
    wp = SparseArray[(Join @@ (Tuples[#, 2] & /@ bins)) -> (Join @@ (Flatten[N[#["W"]]] & /@ rows[[obsIdx]])),
                     {nb, nb}, 0.];
    seg = SparseArray[(Join @@ MapIndexed[Thread[{First[#2], #1}] &, bins]) -> 1., {Length[obsIdx], nb}, 0.];
    (* the residuals at the points: a row per point, then a column per point *)
    rm = ConstantArray[r0, Length[pts]];
    With[{on = Flatten[Position[cs, _?Positive, {1}, Heads -> False]]},
      If[on =!= {},
        rm[[on]] = rm[[on]] - xs[[on]] Transpose[L["A"]][[cs[[on]]]] - xs[[on]]^2 Transpose[L["B"]][[cs[[on]]]]]];
    (* ra: the sum of the absolute values of the terms of each residual *)
    ra = ConstantArray[Abs[r0], Length[pts]];
    With[{on = Flatten[Position[cs, _?Positive, {1}, Heads -> False]]},
      If[on =!= {},
        ra[[on]] = ra[[on]] + Abs[xs[[on]]] Abs[Transpose[L["A"]][[cs[[on]]]]] +
                   xs[[on]]^2 Abs[Transpose[L["B"]][[cs[[on]]]]]]];
    rm = Transpose[rm]; ra = Transpose[ra];
    v[[obsIdx]] = Normal[seg . (rm (wp . rm))];
    vR[[obsIdx]] = Normal[seg . (r0 (wp . r0))];
    (* a bound of the difference to any other machine evaluation of the
       same row: the form with absolute values, times 16 (bins + 1) units
       of rounding for the contraction, plus the rounding of the residuals
       themselves (8 units of the sum of their terms) *)
    fac = 16. eps (Length /@ bins + 1);
    With[{wa = Abs[wp]},
      eV[[obsIdx]] = fac Normal[seg . (Abs[rm] (wa . Abs[rm]))] + 16. eps Normal[seg . (ra (wa . Abs[rm]))];
      eR[[obsIdx]] = fac Normal[seg . (Abs[r0] (wa . Abs[r0]))] + 16. eps Normal[seg . (Abs[r0] (wa . Abs[r0]))];
      (* "RankBy" -> "Shift": the squared move of the residuals from the reference, d.W.d, and its error *)
      dr = rm - r0;
      vS[[obsIdx]] = Normal[seg . (dr (wp . dr))];
      eS[[obsIdx]] = fac Normal[seg . (Abs[dr] (wa . Abs[dr]))] + 16. eps Normal[seg . ((ra + Abs[r0]) (wa . Abs[dr]))]]];
  (* the prior rows: the symbol at x, at its fixed value, or at 0 *)
  Do[With[{pr = rows[[i]]["Prior"]}, If[!priorComboQ[pr[[1]]],
      pv = Lookup[fxA, Key[pr[[1]]], 0.];
      vR[[i]] = ((pv - pr[[2, 1]])/pr[[2, 2]])^2;
      (* at the points on the line of this symbol its value is x *)
      With[{on = Flatten[Position[coeffs[[ks]], pr[[1]], {1}, Heads -> False]]},
        pv = ConstantArray[N[pv], Length[pts]]; pv[[on]] = xs[[on]];
        v[[i]] = ((pv - pr[[2, 1]])/pr[[2, 2]])^2;
        vS[[i]] = ((pv - Lookup[fxA, Key[pr[[1]]], 0.])/pr[[2, 2]])^2],
      (* a combination: its value at the fixed values, and on the line of one of its variables that variable at x *)
      With[{base = N[priorKeyValue[pr[[1]], Lookup[fxA, Key[#], 0.] &]]},
        vR[[i]] = ((base - pr[[2, 1]])/pr[[2, 2]])^2;
        pv = ConstantArray[base, Length[pts]];
        Scan[Function[t, With[{on = Flatten[Position[coeffs[[ks]], t[[1]], {1}, Heads -> False]]},
            pv[[on]] += N[t[[2]]] (xs[[on]] - Lookup[fxA, Key[t[[1]]], 0.])]], priorTerms[pr[[1]]]];
        v[[i]] = ((pv - pr[[2, 1]])/pr[[2, 2]])^2;
        vS[[i]] = ((pv - base)/pr[[2, 2]])^2]];
      eV[[i]] = 16. eps Abs[v[[i]]]; eR[[i]] = 16. eps Abs[vR[[i]]]; eS[[i]] = 16. eps Abs[vS[[i]]]], {i, priIdx}];
  v = N[v]; vR = N[vR];
  If[!(MatrixQ[v, accessorRealQ] && VectorQ[vR, accessorRealQ]), Return[$Failed]];
  v = Re[v]; vR = Re[vR];
  If[rows === {} || !(MatrixQ[eV, accessorRealQ] && VectorQ[eR, accessorRealQ]), Return[$Failed]];
  With[{sgOf = Function[j, Quiet[Check[Sqrt[Diagonal[Inverse[N[rows[[j]]["W"]]]]], $Failed]]],
         rmT = If[obsIdx =!= {}, Re[N[rm]], None], raT = If[obsIdx =!= {}, Re[N[ra]], None]},
    MapIndexed[boundsBinLabel[rows, pullRowIds[src, rows], #1, First[#2], rmT, raT, Re[N[r0]], eps, sgOf] &,
      boundsTopRow[Transpose[v], Transpose[Re[N[eV]]], vR, Re[N[eR]], Transpose[Re[N[vS]]], Transpose[Re[N[eS]]]]]]];

(* The index of the row that $boundsRankBy ranks first at each point (its label: boundsBinLabel), chosen as
   EvalPullTable and ConstrainingObs choose it: "DeltaChi2" value - reference value, "DeltaPull" Sqrt[value] -
   Sqrt[reference value], "Shift" the squared move of the residuals vs. ve, ee = per point the values of the rows and a bound of their
   rounding error; vR, eR the same at the reference; vs, es the moves. The values here and those of
   EvalPullTable come from different arithmetic, so a row is named only if its value exceeds that of every
   other row over the whole range value +- error; otherwise the point is Missing["Ambiguous"] and the caller
   asks ConstrainingObs. *)
boundsTopRow[ve_List, ee_List, vR_List, eR_List, vs_List, es_List] := With[
  {sRlo = Sqrt[Clip[vR - eR, {0., Infinity}]], sRhi = Sqrt[vR + eR], rule = $boundsRankBy},
  MapThread[Function[{vals, err, sv, se}, Module[{lo, hi, cand},
    Switch[rule,
      "DeltaChi2", lo = vals - err - (vR + eR); hi = vals + err - (vR - eR),
      "DeltaPull", lo = Sqrt[Clip[vals - err, {0., Infinity}]] - sRhi; hi = Sqrt[vals + err] - sRlo,
      _, lo = sv - se; hi = sv + se];
    cand = Flatten[Position[UnitStep[hi - Max[lo]], 1, {1}, Heads -> False]];
    If[Length[cand] === 1, First[cand], Missing["Ambiguous"]]]],
    {ve, ee, vs, es}]];

(* boundsBinLabel[rows, ids, i, p, rm, ra, r0, eps, sgOf] -- the label of row i at point p under
   $boundsBins (observable labels; ids from pullRowIds): for a row of several bins whose label
   needs the bin, the bin that $boundsRankBy ranks first (as pullTopBin, by the exact value), Missing["Ambiguous"]
   when the rounding of this arithmetic could make another choice *)
boundsBinLabel[rows_List, ids_List, i_, p_Integer, rm_, ra_, r0_, eps_, sgOf_] := Module[
  {row, id, obs, bins, nb, sg, a, b, ea, eb, s0, es0, lo, hi, pad, cand},
  If[MissingQ[i], Return[i]];
  row = rows[[i]]; id = ids[[i]];
  If[!ListQ[id], Return[rowNameLabel[row]]];
  obs = id[[1]]; bins = row["Bins"]; nb = obsLabelData[obs]["NBins"];
  If[!obsLabelNeedsBin[obs, nb, $boundsBins], Return[obsLabelString[obs, None, $boundsBins]]];
  If[Length[bins] === 1, Return[obsLabelString[obs, id[[2]], $boundsBins]]];
  If[rm === None, Return[Missing["Ambiguous"]]];
  sg = sgOf[i];
  If[!VectorQ[sg, Positive], Return[Missing["Ambiguous"]]];
  a = Abs[rm[[bins, p]]]/sg; ea = 16. eps ra[[bins, p]]/sg;
  b = Abs[r0[[bins]]]/sg; eb = 16. eps Abs[r0[[bins]]]/sg;
  Switch[$boundsRankBy,
    "DeltaChi2", lo = Clip[a - ea, {0., Infinity}]^2 - (b + eb)^2; hi = (a + ea)^2 - Clip[b - eb, {0., Infinity}]^2,
    "DeltaPull", lo = a - ea - (b + eb); hi = a + ea - (b - eb),
    _, s0 = Abs[rm[[bins, p]] - r0[[bins]]]/sg; es0 = ea + eb; lo = s0 - es0; hi = s0 + es0];
  pad = 10.^-12 (Abs[lo] + Abs[hi]); lo = lo - pad; hi = hi + pad;
  cand = Flatten[Position[UnitStep[hi - Max[lo]], 1, {1}, Heads -> False]];
  If[Length[cand] =!= 1, Return[Missing["Ambiguous"]]];
  obsLabelString[obs, First[cand], $boundsBins]];

(* the bound on one line: {result, flat}. cl = the coefficients of the
   chi2 on the line from boundsQuartics, or None: then the symbolic slice
   decides (a polynomial of any degree, or the numerical search). *)
boundsLine[lik_Association, c_, delta_, fx_List, cl_, region_] := Module[{z, chi, clx, res, flat = False, ab = {},
   mq = modelLikQ[lik]},
  If[ListQ[cl], Return[{boundsPolynomial[cl, delta, region], False}]];
  (* a parameter (with a default value) that enters the high scale of a
     model: no slice, the numerical route *)
  If[modelScaleLikQ[lik] && MemberQ[likelihoodVariables[lik["Arrays"]["Scale"]], c],
    Return[{boundsNumerical[lik, c, fx, delta], False}]];
  (* a model likelihood: the polynomial in z from numbers (arraysChi2Poly) where it can be formed, the symbolic slice
     otherwise (with ~200 one-loop rules and the quadratic truncation the symbolic slice took 140 s);
     with the bound on its rounding (ab) *)
  {chi, ab} = If[mq,
    Reap[Expand[Block[{$arraysPolyVar = z, $arraysPolyAbs = True}, Chi2Slice[lik, Join[{c -> z}, fx]]]], "arraysPolyAbs"],
    {Expand[Chi2Slice[lik, Join[{c -> z}, fx]]], {}}];
  ab = Flatten[ab, 1];
  res = If[PolynomialQ[chi, z] && VectorQ[clx = CoefficientList[chi, z], accessorRealQ],
    boundsPolynomial[Re[N[clx]], delta, region],
    boundsNumerical[lik, c, fx, delta]];
  (* the expanded polynomial of a model parameter can lose the chi2 where its terms cancel (a rule z^2 - z^4/(16 Pi^2):
     terms of 6e16 at z = 4 Pi, where the chi2 is 0, give 4, and two allowed wells would be missed): certified against
     the bound on its rounding, else formed again with more digits *)
  If[mq && ab =!= {} && AssociationQ[res] && !MemberQ[{"numerical", "domain edge"}, res["Status"]],
    res = boundsCertify[lik, c, delta, fx, region, z, Re[N[clx]], Total[PadRight[#, Max[Length /@ ab]] & /@ ab], res]];
  (* the numerical search reports no dependence when the chi2 is the same
     at the points it tries near 0. That is no proof if the chi2 does
     contain the coefficient (a narrow minimum elsewhere): no bound then. *)
  If[res === "NoDependence" && !FreeQ[chi, z], flat = True; res = "Failed"];
  {res, flat}];

(* boundsCertify[lik, c, delta, fx, region, z, cl, ab, res] -- the bound of a model parameter (res, from the machine
   polynomial cl) when boundsCertifiedQ accepts it with the rounding bound $boundsCertKappa 2^-53 ab; otherwise the
   polynomial formed again with 40, 80, 160 digits (arraysChi2PolyP) until it is accepted (the last result is kept) *)
$boundsCertKappa = 16;
boundsCertify[lik_Association, c_, delta_, fx_List, region_, z_, cl_List, ab_List, res0_Association] := Module[
  {res = res0, chiP, clP, prec},
  If[boundsCertifiedQ[cl, $boundsCertKappa 2.^-53 ab, res, delta, region], Return[res, Module]];
  Do[
    chiP = Quiet[Expand[Block[{$arraysPolyVar = z, $arraysPolyPrec = prec}, Chi2Slice[lik, Join[{c -> z}, fx]]]]];
    If[!PolynomialQ[chiP, z] || !VectorQ[clP = CoefficientList[chiP, z], accessorRealQ] || Precision[clP] < prec - 1,
      Return[res, Module]];
    res = boundsPolynomial[Re[clP], delta, region];
    If[!AssociationQ[res] || boundsCertifiedQ[clP, $boundsCertKappa 10.^-prec ab, res, delta, region], Return[res, Module]],
    {prec, {40, 80, 160}}];
  res];
(* boundsCertifiedQ[cl, eb, res, delta, region] -- with |rounding of p| <= E(z) = Sum eb_k |z|^k: does every point with
   |p(z) - level| <= E(z) + E(zmin) lie within 1e-6 of its interval's width of an edge of res, and (region "SM") is no
   stationary point within its bound of the barrier chi2(0) + delta? An unbounded line: is its leading coefficient above
   its bound? *)
boundsCertifiedQ[cl_List, eb_List, res_Association, delta_, region_] := Module[
  {n = Max[Length[cl], Length[eb]], wp, cf, ef, z = \[FormalZ], p, ev, rr, lev, eMin, ints, edges, tolOf, ok = True,
   sp, thr, e0, s, k},
  wp = Max[40, Floor[Precision[cl] /. Infinity -> 40]];
  cf = SetPrecision[PadRight[cl, n], wp];
  ef = SetPrecision[PadRight[eb, n], wp];
  If[res["Status"] === "unbounded",
    Return[Module[{k = n}, While[k > 1 && cf[[k]] == 0, k--]; Abs[cf[[k]]] > ef[[k]]], Module]];
  If[!NumericQ[res["Chi2Min"]] || !NumericQ[res["Minimum"]], Return[True, Module]];
  p[x_] := Fold[#1 x + #2 &, 0, Reverse[cf]];
  ev[x_] := Fold[#1 Abs[x] + #2 &, 0, Reverse[ef]];
  (* the real roots of the polynomial with coefficients q; $Failed when they cannot be found *)
  rr[q_] := If[AllTrue[Rest[q], # == 0 &], {},
    With[{sol = Quiet[NSolve[q . z^Range[0, Length[q] - 1] == 0, z, Reals, WorkingPrecision -> wp]]},
      If[MatchQ[sol, {{_Rule} ...}], z /. sol, $Failed]]];
  (* the level from the polynomial at the reported minimum: "Chi2Min" is a machine number, whose rounding exceeds the
     tolerance of the edges when the minimum is large (4.6e14 with a prior of mean 1e8: a pass with more digits never
     certified) *)
  lev = p[SetPrecision[res["Minimum"], wp]] + SetPrecision[delta, wp];
  eMin = ev[SetPrecision[res["Minimum"], wp]];
  ints = Select[res["Intervals"], VectorQ[#, NumericQ] &];
  edges = Flatten[ints];
  (* the tolerance of an edge: 1e-6 of the width of its interval (1e-12 of the edge for an interval of zero width) *)
  tolOf[e_] := Max[Cases[ints, {a_, b_} /; a == e || b == e :> If[b > a, 10.^-6 (b - a), 10.^-12 Max[1, Abs[e]]]]];
  Do[
    Module[{es = ef s^Range[0, n - 1], rts, br, pieces},
      rts = {rr[cf - es - UnitVector[n, 1] (lev + eMin)], rr[cf + es - UnitVector[n, 1] (lev - eMin)]};
      If[MemberQ[rts, $Failed], ok = False,
        br = SortBy[Union[Select[Join[{0}, Flatten[rts], edges], NumericQ[#] && s # >= 0 &]], s # &];
        pieces = Append[Partition[br, 2, 1], {Last[br], s (2 Abs[Last[br]] + 1)}];
        Do[
          With[{m = If[k === Length[pieces], pieces[[k, 2]], Mean[pieces[[k]]]], pc = pieces[[k]]},
            (* an uncertain piece (|p - level| within the bound) must lie next to an edge, within that edge's tolerance *)
            If[!TrueQ[Abs[p[m] - lev] > ev[m] + eMin] &&
               (k === Length[pieces] || NoneTrue[edges, TrueQ[Abs[pc[[1]] - #] <= tolOf[#] && Abs[pc[[2]] - #] <= tolOf[#]] &]),
              ok = False]],
          {k, Length[pieces]}]]],
    {s, {1, -1}}];
  If[!ok, Return[False, Module]];
  If[region === "SM",
    thr = cf[[1]] + SetPrecision[delta, wp]; e0 = ef[[1]];
    sp = rr[Rest[cf] Range[n - 1]];
    If[sp === $Failed || AnyTrue[sp, !TrueQ[Abs[p[#] - thr] > ev[#] + e0] &], Return[False, Module]]];
  True];

(* the rows of one likelihood, one per coefficient. obs: True, or the
   reason why no observable is named; edges: All, or "Weaker" (name the
   observable at the weaker edge only) *)
boundsLik[fn_String, lik_Association, arr_Association, name_String, coeffs_List, delta_, fixed_List,
          obs_, edges_, region_, massRange_ : {250., 2.5*^19}] := Module[
  {none = Missing["NoDependence"], fx, L, cls, base, rows, want, names, fxRef, modelQ = modelLikQ[lik]},
  base[c_] := <|"Coefficient" -> c, "Likelihood" -> name, "Status" -> "no dependence", "DeltaChi2" -> delta,
          "Minimum" -> none, "Chi2Min" -> none, "Intervals" -> {}, "Lower" -> none, "Upper" -> none,
          "Scale" -> none, "ScaleLower" -> none, "ScaleUpper" -> none,
          "Observable" -> none, "ObservableLower" -> none, "ObservableUpper" -> none|>;
  fx = Select[fixed, MemberQ[arr["Variables"], #[[1]]] &];
  (* a model likelihood: every line through Chi2Slice (exact when it is a
     polynomial) or Chi2Function (the numerical route), the observables point
     by point *)
  L = If[modelQ, None, boundsLineData[fn, lik, arr, coeffs, fx]];
  cls = If[modelQ, None, boundsQuartics[L]];
  (* first the bounds; "Edges" = the sides at which an observable is to be named *)
  rows = MapIndexed[Function[{c, ix}, Module[{k = First[ix], col, res, flat, lo, up, wcQ, sc, weak, row, side},
    col = If[modelQ, If[MemberQ[arr["Variables"], c], 1, 0], L["Col"][[k]]];
    If[col === 0, Return[<|base[c], "Edges" -> {}|>, Module]];
    (* a parameter of a model without a default value (a mass): the limit
       with the SM at its infinite value, observables included *)
    If[modelQ && MemberQ[lik["Arrays"]["NoDefault"], c],
      Return[With[{r = boundsMass[fn, lik, name, c, delta, fx, obs, edges, region, massRange]},
        If[r === "NoDependence", <|base[c], "Edges" -> {}|>, <|base[c], r, "Edges" -> {}|>]], Module]];
    {res, flat} = boundsLine[lik, c, delta, fx, If[modelQ, None, cls[[col]]], region];
    If[res === "NoDependence", Return[<|base[c], "Edges" -> {}|>, Module]];
    If[!AssociationQ[res],
      Print["WARNING: ", fn, " -- no bound found for ", ToString[c, InputForm], " in ", name,
            If[flat, ": the chi2 is not a polynomial in it and is the same at every point tried near 0", ""],
            " (status \"failed\")."];
      Return[<|base[c], "Status" -> "failed", Association[(# -> Missing["Failed"]) & /@
        {"Minimum", "Chi2Min", "Lower", "Upper", "Scale", "ScaleLower", "ScaleUpper",
         "Observable", "ObservableLower", "ObservableUpper"}], "Edges" -> {}|>, Module]];
    If[Lookup[res, "DomainEdges", {}] =!= {}, boundsDomainNote[fn, name, c, res["DomainEdges"], res]];
    res = KeyDrop[res, "DomainEdges"];
    {lo, up} = {res["Lower"], res["Upper"]};
    (* has the units of a Wilson coefficient (no variable of a model likelihood has) *)
    wcQ = !modelQ && (isWCQ[c] || flavorInvariantQ[c]);
    sc[x_] := Which[!wcQ, Missing["NotAWilsonCoefficient"], x == 0, Infinity, True, Abs[x]^(-1/2)];
    weak = If[Abs[up] >= Abs[lo], "Upper", "Lower"];
    row = <|base[c], res,
      "Scale" -> sc[Max[Abs[lo], Abs[up]]],
      "ScaleLower" -> If[lo < 0, sc[lo], If[wcQ, Missing["NoBound"], sc[lo]]],
      "ScaleUpper" -> If[up > 0, sc[up], If[wcQ, Missing["NoBound"], sc[up]]]|>;
    Do[row["Observable" <> side[[1]]] = Which[
        obs =!= True, Missing[obs],
        edges =!= All && side[[1]] =!= weak, Missing["NotComputed"],
        !NumericQ[side[[2]]], Missing["NoBound"],
        True, "Wanted"], {side, {{"Lower", lo}, {"Upper", up}}}];
    <|row, "Weak" -> weak,
      "Edges" -> Select[{{"Lower", k, lo}, {"Upper", k, up}}, row["Observable" <> #[[1]]] === "Wanted" &]|>]],
    coeffs];
  (* then the observables, for all edges of all coefficients at once *)
  want = Join @@ (#["Edges"] & /@ rows);
  If[want =!= {},
    names = If[modelQ, $Failed, boundsObsNames[fn, lik, L, coeffs, fx, want[[All, {2, 3}]]]];
    (* point by point where that was not possible, or not clear *)
    fxRef = If[fx === {}, Automatic, fx];
    If[names === $Failed, names = ConstantArray[Missing["Ambiguous"], Length[want]]];
    names = MapThread[If[#2 =!= Missing["Ambiguous"], #2,
        (* a model: the reference is the point of the line with the parameter at 0, the others as given (Automatic, every
           coefficient underneath at 0, would lose a constant term of the rules) *)
        Replace[ConstrainingObs[lik, Join[{coeffs[[#1[[2]]]] -> #1[[3]]}, fx],
                                "Reference" -> If[modelQ, Join[{coeffs[[#1[[2]]]] -> 0.}, fx], fxRef], "AllowAbsent" -> True,
                                "Bins" -> $boundsBins, "RankBy" -> $boundsRankBy],
                {{n_, _} :> n, _ -> Missing["Failed"]}]] &, {want, names}];
    MapThread[(rows[[#1[[2]], "Observable" <> #1[[1]]]] = #2) &, {want, names}]];
  Map[If[KeyExistsQ[#, "Weak"],
      KeyDrop[Append[#, "Observable" -> #["Observable" <> #["Weak"]]], {"Weak", "Edges"}],
      KeyDrop[#, "Edges"]] &, rows]];

(* rows: the coefficients in the order given, per coefficient the likelihoods in theirs *)
boundsRows[fn_String, s_Association, edges_] := Flatten[Transpose[Module[{k}, Table[
  boundsLik[fn, s["Liks"][[k]], s["Arrays"][[k]], s["Names"][[k]], s["Coefficients"], s["Delta"],
            s["Fixed"], s["Obs"][[k]], edges, s["Region"], s["MassRange"]],
  {k, Length[s["Liks"]]}]]]];

SingleOperatorBounds[lik_?boundsLikQ, rest___] := Block[{$boundsSingle = True}, SingleOperatorBounds[{lik}, rest]];
SingleOperatorBounds[liks : {__?boundsLikQ}, coeffs_?boundsCoeffsQ, opts : OptionsPattern[]] /;
  checkOptionNames[SingleOperatorBounds, Hold[{opts}], Keys[Options[SingleOperatorBounds]]] :=
  (binsModeCheck["SingleOperatorBounds", OptionValue["Bins"]];
   checkBooleanOptions["SingleOperatorBounds", {"Details" -> OptionValue["Details"]}];
   rankByCheck["SingleOperatorBounds", OptionValue["RankBy"]];
   Block[{$boundsBins = OptionValue["Bins"], $boundsRankBy = OptionValue["RankBy"]},
    boundsOutput[boundsRows["SingleOperatorBounds",
      boundsSetup["SingleOperatorBounds", liks, coeffs, OptionValue["DeltaChi2"], OptionValue["Fixed"],
                  OptionValue["ConstrainingObs"], OptionValue["AllowAbsent"], OptionValue["Region"],
                  OptionValue["MassRange"]], All], Length[liks], OptionValue["Details"]]]);
SingleOperatorBounds[liks : {__?boundsLikQ}, opts : OptionsPattern[]] :=
  SingleOperatorBounds[liks, All, opts];
SingleOperatorBounds[args___] := (
  Print["ERROR: SingleOperatorBounds -- expected SingleOperatorBounds[lik or {liks}, {coefficients}, opts] ",
        "(the coefficients may be left out); got arguments with heads ",
        ToString[Head /@ {args}, InputForm], "."];
  Abort[]);

BoundTable[lik_?boundsLikQ, rest___] := BoundTable[{lik}, rest];
BoundTable[liks : {__?boundsLikQ}, coeffs_?boundsCoeffsQ, opts : OptionsPattern[]] /;
  checkOptionNames[BoundTable, Hold[{opts}], Keys[Options[BoundTable]]] := Module[
  {sides = OptionValue["Sides"], quantity = OptionValue["Quantity"], s, rows, nl, obsQ, sideList,
   val, obsOf, show, strength, perC, best, order, valHead, header, body, notes, noteQ, name, side,
   bestQ = OptionValue["Best"], cell, k, sortK},
  If[!optionIsQ[sides, {"Weaker", "Both"}],
    Print["ERROR: BoundTable -- \"Sides\" must be \"Weaker\" or \"Both\"; got ", ToString[sides, InputForm], "."];
    Abort[]];
  If[!optionIsQ[quantity, {"EffScale", "Coefficient"}],
    Print["ERROR: BoundTable -- \"Quantity\" must be \"EffScale\" or \"Coefficient\"; got ",
          ToString[quantity, InputForm], "."];
    Abort[]];
  (* the internal rows keep the key "Scale" *)
  If[quantity === "EffScale", quantity = "Scale"];
  If[!(IntegerQ[OptionValue["Digits"]] && OptionValue["Digits"] > 0),
    Print["ERROR: BoundTable -- \"Digits\" must be a positive integer (significant figures); got ",
          ToString[OptionValue["Digits"], InputForm], "."];
    Abort[]];
  binsModeCheck["BoundTable", OptionValue["Bins"]]; rankByCheck["BoundTable", OptionValue["RankBy"]];
  If[!BooleanQ[bestQ] || !BooleanQ[OptionValue["Notes"]],
    Print["ERROR: BoundTable -- \"Best\" and \"Notes\" must be True or False; got ",
          ToString[{bestQ, OptionValue["Notes"]}, InputForm], "."];
    Abort[]];
  s = boundsSetup["BoundTable", liks, coeffs, OptionValue["DeltaChi2"], OptionValue["Fixed"],
                  OptionValue["ConstrainingObs"], OptionValue["AllowAbsent"], OptionValue["Region"],
                  OptionValue["MassRange"]];
  sortK = boundTableSortKey[OptionValue["SortBy"], s["Names"]];
  rows = Block[{$boundsBins = OptionValue["Bins"], $boundsRankBy = OptionValue["RankBy"]},
    boundsRows["BoundTable", s, If[sides === "Both", All, "Weaker"]]];
  nl = Length[s["Liks"]]; obsQ = TrueQ[OptionValue["ConstrainingObs"]];
  perC = Partition[rows, nl];
  sideList = If[sides === "Both", {"Lower", "Upper"}, {"Weaker"}];
  val[r_, side_] := If[quantity === "Scale",
    r[If[side === "Weaker", "Scale", "Scale" <> side]],
    If[side === "Weaker",
      (* the limit on a mass is its "Lower" *)
      If[KeyExistsQ[r, "SearchRange"], r["Lower"],
      If[NumericQ[r["Lower"]] || NumericQ[r["Upper"]] || r["Status"] === "unbounded",
         Max[Abs[r["Lower"]], Abs[r["Upper"]]], r["Lower"]]],
      r[side]]];
  obsOf[r_, side_] := r[If[side === "Weaker", "Observable", "Observable" <> side]];
  cell[r_, x_] := boundCell[r, x, OptionValue["Digits"]];
  show[x_] := If[MissingQ[x], "--", labelShow[x]];
  (* the strength of a bound: 1/max(|Lower|, |Upper|), the order of the scale *)
  strength[r_] := If[KeyExistsQ[r, "SearchRange"],
    (* a limit on a mass: its "Lower" (the upper end is Infinity: with it all such rows would tie at 0) *)
    If[NumericQ[r["Lower"]], N[r["Lower"]], -1.],
    With[{m = Max[Abs[r["Lower"]], Abs[r["Upper"]]]},
      Which[MissingQ[r["Lower"]], -1., !NumericQ[m], 0., m == 0, $MaxMachineNumber, True, 1./m]]];
  (* (of the limits on a mass, the highest "Lower" is the best) *)
  best = If[AnyTrue[#, KeyExistsQ[#, "SearchRange"] &],
      First[Ordering[-(If[KeyExistsQ[#, "SearchRange"] && NumericQ[#["Lower"]], N[#["Lower"]], -1.] & /@ #), 1]],
      First[Ordering[-(strength /@ #), 1]]] & /@ perC;
  (* the rows ("SortBy"): Automatic = the strongest best bound first, or without the best columns
     the first likelihood's bound, ties (coefficients it does not bound) by the next one's, and so on; "Best" = by
     the best bound whatever "Best" shows; a position k = by likelihood k's bound, ties by the others in list order;
     None = the coefficients in the order given. The strength is that of the weaker side, also with "Sides" -> "Both" *)
  order = Which[
    sortK === None, Range[Length[perC]],
    sortK === "Best" || (sortK === Automatic && (bestQ || nl === 1)),
      SortBy[Range[Length[perC]], {-strength[perC[[#, best[[#]]]]] &, # &}],
    True, With[{ks = If[IntegerQ[sortK], Prepend[Delete[Range[nl], sortK], sortK], Range[nl]]},
      SortBy[Range[Length[perC]], Append[Table[With[{k = k}, -strength[perC[[#, k]]] &], {k, ks}], # &]]]];
  valHead[side_] := Which[
    quantity === "Scale", Row[{Subscript["\[CapitalLambda]",
        Switch[side, "Weaker", "bound", "Lower", "-", _, "+"]], " [TeV]"}],
    side === "Weaker", Subscript["|c|", "bound"],
    side === "Lower", Subscript["c", "min"], True, Subscript["c", "max"]];
  noteQ = TrueQ[OptionValue["Notes"]] && AnyTrue[rows, !boundPlainQ[#] &];
  header = Join[{"#", "Wilson Coef."},
    Flatten[Table[
      Join[If[obsQ, {"Obs" <> Switch[side, "Weaker", "", "Lower", "-", _, "+"] <> " " <> name}, {}],
           (* without the observable column, the value column names the likelihood *)
           {If[obsQ || nl === 1, valHead[side], Row[{valHead[side], " ", name}]]}],
      {name, s["Names"]}, {side, sideList}]],
    If[nl > 1 && bestQ, Join[{"Best Dataset"}, If[obsQ, {"Best Obs"}, {}],
       {If[quantity === "Scale", Row[{Subscript["\[CapitalLambda]", "best"], " [TeV]"}],
           Subscript["|c|", "best"]]}], {}],
    If[noteQ, {"Notes"}, {}]];
  body = MapIndexed[Function[{i, pos}, Module[{rs = perC[[i]], b, some, r, side},
      b = rs[[best[[i]]]]; some = b["Status"] =!= "no dependence";
      notes = StringRiffle[(#["Likelihood"] <> ": " <> #["Status"]) & /@
        Select[rs, !MemberQ[{"ok", "no dependence"}, #["Status"]] &], ", "];
      Join[{First[pos], rs[[1]]["Coefficient"]},
        Flatten[Table[
          Join[If[obsQ, {show[obsOf[r, side]]}, {}], {cell[r, val[r, side]]}], {r, rs}, {side, sideList}]],
        If[nl > 1 && bestQ, Join[{If[some, b["Likelihood"], "--"]}, If[obsQ, {show[b["Observable"]]}, {}],
           {cell[b, val[b, "Weaker"]]}], {}],
        If[noteQ, {notes}, {}]]]], order];
  Grid[Prepend[body, header], Frame -> All]];
BoundTable[liks : {__?boundsLikQ}, opts : OptionsPattern[]] := BoundTable[liks, All, opts];
(* a cell of BoundTable: x to d significant figures, "--" when missing; a bound that is not plain ("disjoint",
   "zero excluded", "numerical", ...) has an asterisk on its numbers, and "Notes" -> True says what *)
boundPlainQ[r_] := MemberQ[{"ok", "no dependence"}, r["Status"]];
boundCell[r_, x_, d_] := Which[MissingQ[x], "--", !NumericQ[x], x,
  True, sigString[N[x], d] <> If[boundPlainQ[r], "", "*"]];
(* the value of "SortBy" of BoundTable: Automatic, None, "Best", the position of a likelihood (an
   integer from 1 to their number) or its name (unique among the names; a name that is not one is an ERROR with
   "did you mean"; "Best" is the keyword even when a likelihood has that name) *)
boundTableSortKey[v_, names_List] := Module[{n = Length[names], hits},
  Which[
    v === Automatic || v === None || v === "Best", v,
    IntegerQ[v] && 1 <= v <= n, v,
    StringQ[v] && (hits = Flatten[Position[names, v, {1}, Heads -> False]]) =!= {},
      If[Length[hits] === 1, First[hits],
        Print["ERROR: BoundTable -- \"SortBy\" -> \"", v, "\" names likelihoods ", StringRiffle[ToString /@ hits, ", "],
              "; give the position of one instead."];
        Abort[]],
    StringQ[v],
      Print["ERROR: BoundTable -- \"SortBy\" -> \"", v, "\" is not the name of a likelihood here",
            If[n > 0, " (did you mean \"" <> First[Nearest[names, v,
               DistanceFunction -> (EditDistance[ToLowerCase[#1], ToLowerCase[#2]] &)]] <> "\"?)", ""],
            ". Names: ", StringRiffle[("\"" <> # <> "\"") & /@ names, ", "], "."];
      Abort[],
    True,
      Print["ERROR: BoundTable -- \"SortBy\" must be Automatic, None, \"Best\", the name of a likelihood or its ",
            "position (1 to ", n, "); got ", ToString[v, InputForm], "."];
      Abort[]]];
BoundTable[args___] := (
  Print["ERROR: BoundTable -- expected BoundTable[lik or {liks}, {coefficients}, opts] ",
        "(the coefficients may be left out); got arguments with heads ",
        ToString[Head /@ {args}, InputForm], "."];
  Abort[]);


(* ============================================================
   DeltaChi2 and DeltaChi2Plot -- PUBLIC. The chi^2 above its minimum
   in a plane of two parameters, and the figure of the allowed regions.

   DeltaChi2Plot[lik | {liks}, {v1, min, max}, {v2, min, max}, opts]
   DeltaChi2Plot[lik | {liks}, {v1, v2}, opts]        (ranges chosen)
   DeltaChi2[lik | {liks}, same arguments, opts]

   The plane is either two coordinates of the likelihoods (Wilson
   coefficients, SM input shifts), every other coordinate at 0 or at
   its "Fixed" value, or -- with "Model" -> {C -> expression, ...} --
   two model parameters on which the listed coordinates depend, or two
   variables of likelihoods built with "Model" (see "planes of a model
   likelihood" below; ranges required; the option "Model" is then an
   ERROR).

   One region = one likelihood: where chi2 - chi2min < "DeltaChi2"
   (default 5.99, 95% CL for two parameters; a list gives nested
   regions). "Combine" -> True adds the region of the summed chi2.

   The minimum ("Minimum" -> Automatic):
   - a polynomial in the plane: the lowest of the real stationary points
     that are minima (all of them are found, with 40 digits, so there is
     no starting point and no iteration); with at most quadratic
     dependence one linear solve, in coordinates scaled by the
     curvatures. A plane with a flat direction has no isolated
     stationary point: exact steps along the axes then give the value
     (status "flat direction"). A chi2 without a minimum in the plane
     (it keeps decreasing towards infinity, or its stationary points
     are saddles) is recognized: the minimum in the ranges given is
     then used, with a NOTE, and without ranges it is an ERROR;
   - a model: the map is a polynomial in one of the two parameters (the
     coupling), so at a fixed value of the other (the mass) the chi2 is
     a polynomial in it and its minimum on the allowed interval is
     exact; the remaining function of the mass is sampled at 25 points
     and refined. A mass at which the map is not real is outside the
     model. The point with all coefficients at 0 (the decoupling limit)
     is always a candidate. "MinimumRegion" (default: the plotted
     rectangle) is where the minimum is searched;
   - a likelihood built with "Model", or a plane with the symbolic high
     scale of a likelihood as a parameter: exact in one
     parameter at 25 sampled values of the other (the running at each
     sampled scale), else a grid with local searches (see "planes of a
     model likelihood" below);
   - otherwise a search on a grid, refined locally (status "numerical").
     For Asimov data (chi2 = 0 to 1e-8 with all coefficients at 0) a
     model or a plane that is not a polynomial needs no search: that
     point is the minimum, since chi2 >= 0.
   "Minimum" -> "SM" measures from the point with all coefficients at
   0; a number is taken as the minimum.

   The figure is a Graphics. Each region is ONE filled shape made of
   its closed contour lines (not the mesh of ContourPlot, which shows
   in a PDF); a region that leaves the frame is closed along it.
   "Filling": "Allowed" fills the allowed region; "Excluded" fills the
   plotted rectangle with the allowed region cut out (the same lines and
   the frame in one even-odd shape per likelihood and level; no outline
   along the frame), so that white is allowed by every likelihood shown;
   Automatic (= True; also a number, which is the opacity) is "Excluded"
   for likelihoods built with "Model" and "Allowed" otherwise; False
   draws the outlines only. The checks below are made on the allowed
   region whatever is filled. Points
   known to be allowed (the local minima below the level, the parts of
   the frame below it) must lie inside the drawn shape: a piece that
   the first trace misses is traced again in a box of its own, and one
   that still cannot be drawn is named in a NOTE.
   Graphics options pass through and replace the default style;
   PlotStyle, PlotLegends, PlotPoints, MaxRecursion and
   ScalingFunctions -> {"Log" | None, "Log" | None} are understood.
   On a log axis the plot coordinate is Log10 of the value.
   Labels: "TeX" -> Automatic sets them with pdflatex when it is found
   (and Ghostscript, which Mathematica before 12.2 needs), otherwise
   with Mathematica's own typesetting.
   ============================================================ *)

$DeltaChi2PlotStyle = {Frame -> True, PlotRangePadding -> None, PlotRangeClipping -> True,
  FrameStyle -> Directive[Black, Thickness[0.003]],
  FrameTicksStyle -> Directive[Black, 16, Thickness[0.003], FontFamily -> "CMU Serif"],
  LabelStyle -> {Black, FontFamily -> "CMU Serif", FontSize -> 16},
  AspectRatio -> 0.8, ImageSize -> 420};

(* the font of the default style: CMU Serif, the letters of LaTeX's labels, when it is installed (Maeli has the files, in
   fonts/, but Mathematica uses installed fonts only), otherwise Times: for a font it does not find, Mathematica takes one
   without serifs. Only a front end knows the fonts: without one (a script) the name CMU Serif is kept. *)
dcFontNames[] := If[Head[$FrontEnd] =!= FrontEndObject, {},
  Cases[Quiet[Check[TimeConstrained[
      MathLink`CallFrontEnd[FrontEnd`Value[FEPrivate`GetPopupList["MenuListFonts"]]], 5], {}]],
    (Rule | RuleDelayed)[n_String, _] :> n]];
dcFont[] := Module[{names = dcFontNames[], font},
  font = If[names === {}, "CMU Serif",
    First[Select[{"CMU Serif", "Times", "Times New Roman"}, MemberQ[names, #] &], "Times"]];
  If[Head[$FrontEnd] === FrontEndObject, dcFont[] = font, font]];

(* "Region" and "DeltaChi2" of DeltaChi2: where the level of a plane of coefficients is
   counted from ("SM": the lowest chi2 in the part around the SM point of the region below chi2(SM) + the
   largest "DeltaChi2"; "Global": the global minimum). DeltaChi2 has "DeltaChi2" for that
   reason only (the levels are drawn by DeltaChi2Plot). *)
Options[DeltaChi2] = {"Fixed" -> {}, "Model" -> None, "Minimum" -> Automatic,
                      "MinimumRegion" -> Automatic, "Combine" -> False, "Region" -> "SM", "DeltaChi2" -> 5.99,
                      "Profile" -> None};
Options[DeltaChi2Plot] = Join[Options[DeltaChi2],
  {"Filling" -> Automatic, "BestFit" -> False, "SMPoint" -> True, "TeX" -> Automatic,
   "Logo" -> False, PlotStyle -> Automatic, PlotLegends -> Automatic, PlotPoints -> 40, MaxRecursion -> 2,
   ScalingFunctions -> None}];

(* the option "Logo": the Maeli logo (code/MaeliLogo.m, vector graphics, read once) in a corner of the frame, a fifth of
   its width; True is the lower right corner, Scaled[{x, y}] the position of the lower left corner of the logo *)
With[{file = FileNameJoin[{DirectoryName[$InputFileName], "MaeliLogo.m"}]},
  dcLogoGraphics[] := dcLogoGraphics[] = If[FileExistsQ[file], Quiet[Check[Get[file], $Failed]], $Failed]];
dcLogo[fn_String, spec_] := Module[{corner = If[spec === True, {Right, Bottom}, spec], x, y},
  If[spec === False, Return[{}, Module]];
  If[!MatchQ[corner, {Left | Right, Bottom | Top} | Scaled[{_?accessorRealQ, _?accessorRealQ}]],
    Print["ERROR: ", fn, " -- \"Logo\" must be False, True, a corner {Left | Right, Bottom | Top} or a position ",
          "Scaled[{x, y}]; got ", ToString[spec, InputForm], "."];
    Abort[]];
  If[Head[dcLogoGraphics[]] =!= Graphics,
    Print["ERROR: ", fn, " -- \"Logo\": the file code/MaeliLogo.m of this copy of Maeli is missing or cannot be read."];
    Abort[]];
  If[Head[corner] === Scaled, Return[{Inset[dcLogoGraphics[], corner, Scaled[{0, 0}], Scaled[{0.2, 0.2}]]}, Module]];
  {x, y} = {If[corner[[1]] === Right, 1, 0], If[corner[[2]] === Top, 1, 0]};
  {Inset[dcLogoGraphics[], Scaled[{0.03 + 0.94 x, 0.0375 + 0.925 y}], Scaled[{x, y}], Scaled[{0.2, 0.2}]]}];

(* ---------- labels ---------- *)

(* the full path of a program, or None *)
dcProgram[name_String] := Module[{dirs},
  dirs = Join[
    StringSplit[Replace[Environment["PATH"], Except[_String] -> ""],
                If[$OperatingSystem === "Windows", ";", ":"]],
    {"/Library/TeX/texbin", "/usr/local/bin", "/opt/homebrew/bin", "/opt/local/bin", "/usr/bin", "/usr/texbin"}];
  First[Select[FileNameJoin[{#, If[$OperatingSystem === "Windows", name <> ".exe", name]}] & /@ dirs, FileExistsQ], None]];
dcPdflatex[] := dcPdflatex[] = dcProgram["pdflatex"];
(* Ghostscript, or None; the option -dNoOutputFonts exists from version 9.15 on *)
dcGhostscript[] := dcGhostscript[] = Module[{gs = dcProgram[If[$OperatingSystem === "Windows", "gswin64c", "gs"]], v},
  v = If[gs === None, "", Quiet[TimeConstrained[RunProcess[{gs, "--version"}, "StandardOutput"], 10, ""]]];
  v = If[StringQ[v], StringCases[v, StartOfString ~~ a : DigitCharacter .. ~~ "." ~~ b : DigitCharacter .. :>
                                      FromDigits /@ {a, b}], {}];
  If[v === {} || !OrderedQ[{{9, 15}, First[v]}], None, gs]];

(* why no label can be set by LaTeX, or None. The importer of PDF files of Mathematica before 12.2 leaves out Greek
   letters and symbols of LaTeX's fonts without a message, so it is used only on files without fonts (from Ghostscript). *)
dcOldImporterQ[] := $VersionNumber < 12.2;
dcTeXMissing[] := Which[
  dcPdflatex[] === None, "pdflatex was not found",
  dcGhostscript[] === None && dcOldImporterQ[],
    "Ghostscript (gs) was not found, and LaTeX labels need it in Mathematica before 12.2",
  True, None];

(* run a program in a folder, at most 20 seconds: True when it ends without an error. It never outlives the call *)
dcRunProgram[cmd_List, dir_String] := Module[{proc = StartProcess[cmd, ProcessDirectory -> dir], t0 = AbsoluteTime[]},
  Internal`WithLocalSettings[Null,
    While[ProcessStatus[proc] === "Running" && AbsoluteTime[] - t0 < 20, Pause[0.02]];
    ProcessStatus[proc] =!= "Running" && ProcessInformation[proc, "ExitCode"] === 0,
    If[ProcessStatus[proc] === "Running", KillProcess[proc]]]];

(* a formula set by pdflatex and read back as outlines: a Graphics, or
   $Failed. Ghostscript, when it is there, first turns the letters into
   outlines: Import misplaces some letters of LaTeX's fonts slightly and
   leaves out others without a message (sums, roots, integrals, large
   brackets, "fi", wide accents). So without Ghostscript outlines are only
   for the formulas Maeli makes itself, which are complete (checked for
   every coefficient); any other (anyQ) is shown as an image of the page,
   600 dots per inch. Each label is made once and kept in the
   temporary folder; a file there that cannot be read is made again.
   pdflatex runs on a file of its own (so that two kernels do not write
   the same one), with -no-shell-escape. The string is LaTeX source and
   is run as such: give only your own. *)
$dcTeXCache = <||>;
$dcTeXJob = 0;
dcTeX[s_String, size_, anyQ_: False] := Module[{key = {s, size}, exe = dcPdflatex[], gs, dir, final, job, src, read, make, gr, imageQ},
  If[dcTeXMissing[] =!= None, Return[$Failed]];
  gs = dcGhostscript[];
  imageQ = anyQ && gs === None;
  If[KeyExistsQ[$dcTeXCache, {key, imageQ}], Return[$dcTeXCache[{key, imageQ}]]];
  (* the pages as graphics: the element is "PageGraphics" from Mathematica 12.2 on, "Pages" before *)
  read[file_] := If[imageQ, dcPageImage[file], Module[{g = Quiet[Check[Import[file, "PageGraphics"], $Failed]]},
    If[!MatchQ[g, {_Graphics, ___}] && gs =!= None, g = Quiet[Check[Import[file, "Pages"], $Failed]]];
    If[MatchQ[g, {_Graphics, ___}] && !FreeQ[First[g], _FilledCurve] && FreeQ[First[g], _Text], First[g], $Failed]]];
  make[] := Module[{okQ, out},
    (* the programs run in the folder and get the names only: "%" in a path means something to both *)
    job = "job_" <> IntegerString[$ProcessID] <> "_" <> IntegerString[Round[1000 AbsoluteTime[]]] <> "_" <> IntegerString[++$dcTeXJob];
    src = StringJoin[
      "\\RequirePackage{fix-cm}\n\\documentclass{article}\n\\usepackage{amsmath,amssymb}\n",
      "\\pagestyle{empty}\n\\begin{document}\n",
      "\\fontsize{", ToString[size], "}{", ToString[Round[1.2 size]], "}\\selectfont\n",
      "\\setbox0\\hbox{$", s, "$}\n",
      "\\pdfpagewidth=\\dimexpr\\wd0+2pt\\relax\n",
      "\\pdfpageheight=\\dimexpr\\ht0+\\dp0+2pt\\relax\n",
      "\\pdfhorigin=1pt \\pdfvorigin=1pt\n\\shipout\\box0\n\\end{document}\n"];
    Export[FileNameJoin[{dir, job <> ".tex"}], src, "Text"];
    out = job <> ".pdf";
    okQ = dcRunProgram[{exe, "-no-shell-escape", "-interaction=nonstopmode", "-halt-on-error", job <> ".tex"}, dir];
    (* a character that LaTeX's fonts do not have (a typed "\[Micro]" or "\[Times]") is left out with a line in the log only *)
    okQ = okQ && With[{log = Quiet[Import[FileNameJoin[{dir, job <> ".log"}], "Text", CharacterEncoding -> "ISO8859-1"]]},
      StringQ[log] && StringFreeQ[log, "Missing character"]];
    If[okQ && gs =!= None,
      out = job <> "_outlines.pdf";
      okQ = dcRunProgram[{gs, "-q", "-dNoOutputFonts", "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.4", "-o", out,
                          job <> ".pdf"}, dir]];
    (* publish the finished file under its final name (another kernel may have just done so) *)
    out = FileNameJoin[{dir, out}];
    If[okQ && FileExistsQ[out] && !FileExistsQ[final], Quiet[RenameFile[out, final]]];
    Quiet[DeleteFile /@ Select[FileNameJoin[{dir, job <> #}] & /@ {".tex", ".aux", ".log", ".pdf", "_outlines.pdf"}, FileExistsQ]]];
  gr = Quiet[Check[TimeConstrained[
      dir = FileNameJoin[{$TemporaryDirectory, "maeli_labels"}];
      If[!DirectoryQ[dir], Quiet[CreateDirectory[dir]]];
      final = FileNameJoin[{dir, If[gs === None, "label_", "outlines_"] <> IntegerString[Hash[key, "SHA256"], 36] <> ".pdf"}];
      gr = If[FileExistsQ[final], read[final], $Failed];
      If[gr === $Failed,
        If[FileExistsQ[final], DeleteFile[final]];
        make[];
        gr = If[FileExistsQ[final], read[final], $Failed]];
      gr, 40, $Failed], $Failed]];
  (* only a label is kept: after a failure the next call tries again *)
  If[MatchQ[gr, _Graphics], $dcTeXCache[{key, imageQ}] = gr, $Failed]];
(* the first page of a PDF file as a Graphics that holds an image, in the size of the page; $Failed when it cannot be read *)
dcPageImage[file_] := Module[{im = Quiet[Check[Import[file, {"PageImages", 1}, ImageResolution -> 600], $Failed]], size},
  If[!ImageQ[im], Return[$Failed]];
  size = ImageDimensions[im] 72./600;
  Graphics[Inset[im, {0, 0}, {0, 0}, size], PlotRange -> Transpose[{{0, 0}, size}], PlotRangePadding -> None, ImageSize -> size]];

(* the parts of a coefficient's name: {letter, subscript, superscript}
   as lists of pieces, a piece = a string or {"tilde", letter} or "box";
   None for anything that is not named like a coefficient *)
dcNameParts[c_] := Module[{head, idx, n, body, num = "", pieces},
  {head, idx} = If[Head[c] === Symbol, {c, {}}, {Head[c], List @@ c}];
  (* a flavor-symmetric parameter: its index pattern is the superscript ("i3j1|[ij]" -> i3j1 [ij]) *)
  If[flavorInvariantQ[c], idx = {StringReplace[First[idx], "|" -> " "]}];
  If[Head[head] =!= Symbol || !AllTrue[idx, IntegerQ[#] || StringQ[#] &] || (AnyTrue[idx, StringQ] && !flavorInvariantQ[c]), Return[None]];
  n = SymbolName[head];
  If[!StringMatchQ[n, "C" ~~ LetterCharacter ~~ ___], Return[None]];
  body = StringDrop[n, 1];
  If[StringMatchQ[body, __ ~~ DigitCharacter], num = StringTake[body, -1]; body = StringDrop[body, -1]];
  If[!StringMatchQ[body, LetterCharacter ..], Return[None]];
  pieces = StringSplit[body, {"box" -> "box", (x : LetterCharacter) ~~ "tilde" :> {"tilde", x}}];
  pieces = DeleteCases[pieces, ""];
  {StringTake[n, 1], pieces,
   DeleteCases[{If[num === "", "", "(" <> num <> ")"], StringJoin[ToString /@ idx]}, ""]}];

$dcInputLabels = <|"dMZ" -> {"m", "Z"}, "dmt" -> {"m", "t"}, "dMH" -> {"m", "H"},
                   "dalphas" -> {"\\alpha", "s"}, "dalphaMZ" -> {"\\alpha", ""}|>;

(* a parameter as a TeX formula *)
dcTeXString[c_] := Module[{p = dcNameParts[c], sub},
  Which[
    MatchQ[c, SMP[_String]] && KeyExistsQ[$dcInputLabels, First[c]],
      With[{q = $dcInputLabels[First[c]]},
        With[{x = q[[1]] <> If[q[[2]] === "", "", "_" <> q[[2]]]}, "\\delta " <> x <> "/" <> x]],
    MatchQ[c, SMP[_String]], "\\mathrm{" <> First[c] <> "}",
    p === None, ToString[TeXForm[c]],
    True,
      sub = StringJoin[Replace[p[[2]], {"box" -> "\\Box ", {"tilde", x_} :>
              If[dcGhostscript[] === None, "\\tilde{", "\\widetilde{"] <> x <> "}"}, {1}]];
      p[[1]] <> "_{" <> sub <> "}" <> If[p[[3]] === {}, "", "^{" <> StringReplace[StringRiffle[p[[3]], "\\,"], " " -> "\\,"] <> "}"]]];

(* the same with Mathematica's own typesetting *)
dcNativeLabel[c_] := Module[{p = dcNameParts[c], sub, it},
  it[x_] := Style[x, Italic];
  Which[
    MatchQ[c, SMP[_String]] && KeyExistsQ[$dcInputLabels, First[c]],
      With[{q = $dcInputLabels[First[c]] /. "\\alpha" -> "\[Alpha]"},
        With[{x = If[q[[2]] === "", it[q[[1]]], Subscript[it[q[[1]]], it[q[[2]]]]]},
          Row[{"\[Delta]", x, "/", x}]]],
    MatchQ[c, SMP[_String]], First[c],
    p === None, If[Head[c] === Symbol, it[SymbolName[c]], c],
    True,
      sub = Row[Replace[p[[2]], {"box" -> "\[EmptySquare]", {"tilde", x_} :> OverTilde[it[x]], x_String :> it[x]}, {1}]];
      If[p[[3]] === {}, Subscript[it[p[[1]]], sub], Subsuperscript[it[p[[1]]], sub, Row[p[[3]]]]]]];

(* the formulas whose outlines are complete without Ghostscript (dcTeX), checked one by one: the names of coefficients and of the
   SM inputs, and one letter. The TeX form of any other symbol can hold anything: the user may have given it a format *)
$dcGreek = {"alpha", "beta", "gamma", "delta", "epsilon", "varepsilon", "zeta", "eta", "theta", "vartheta", "iota", "kappa",
  "lambda", "mu", "nu", "xi", "pi", "varpi", "rho", "varrho", "sigma", "varsigma", "tau", "upsilon", "phi", "varphi", "chi",
  "psi", "omega", "Gamma", "Delta", "Theta", "Lambda", "Xi", "Pi", "Sigma", "Upsilon", "Phi", "Psi", "Omega"};
dcPlainQ[c_, str_] := dcNameParts[c] =!= None || (MatchQ[c, SMP[_String]] && KeyExistsQ[$dcInputLabels, First[c]]) ||
  StringMatchQ[str, LetterCharacter | ("\\" ~~ Alternatives @@ $dcGreek)];

(* a frame label: a parameter, a TeX string, or anything else as given *)
dcLabel[x_, texQ_, size_] := Module[{str, gr},
  str = Which[StringQ[x], x, accessorAtomQ[x] || Head[x] === Symbol, dcTeXString[x], True, None];
  gr = If[texQ && str =!= None, dcTeX[str, size, StringQ[x] || !dcPlainQ[x, str]], $Failed];
  Which[
    gr =!= $Failed, gr,
    StringQ[x], Style[x, FontSize -> size],
    str =!= None, Style[dcNativeLabel[x], FontSize -> size],
    True, x]];

(* ---------- polynomials ---------- *)

dcNearReal[z_] := Abs[Im[z]] <= 10^-10 (1 + Abs[z]);

(* a polynomial in one variable (coefficients lowest power first)
   minimised on [a, b] (either may be infinite): {value, position};
   {Infinity, Missing[...]} when there is no minimum *)
dcUniMin[clIn_List, {a_, b_}] := Module[{cl = SetPrecision[clIn, 40], z = \[FormalZ], p, deg, cand, sols},
  While[Length[cl] > 1 && Last[cl] == 0, cl = Most[cl]];
  deg = Length[cl] - 1;
  p = cl . z^Range[0, deg];
  If[deg === 0, Return[{N[First[cl]], Missing["NoDependence"]}]];
  If[(a === -Infinity || b === Infinity) && (OddQ[deg] || Last[cl] < 0),
    Return[{Infinity, Missing["Unbounded"]}]];
  cand = Select[{a, b}, NumericQ];
  sols = Quiet[NSolve[D[p, z] == 0, z, WorkingPrecision -> 40]];
  If[MatchQ[sols, {{_Rule} ..}],
    cand = Join[cand, Select[Re /@ Select[z /. sols, dcNearReal], a <= # <= b &]]];
  If[cand === {}, Return[{Infinity, Missing["NotFound"]}]];
  First[SortBy[{N[p /. z -> #], N[#]} & /@ cand, First]]];

(* the kind of a stationary point from its Hessian {{a, b}, {b, c}}:
   "minimum", "degenerate" (no negative curvature, one of them zero) or
   "saddle" (a negative curvature; a maximum counts as one). Decided by
   the determinant relative to its two terms, (a c - b^2)/(|a c| + b^2),
   which does not change when a coordinate is rescaled: below -1e-13 a
   saddle, within 1e-13 of zero degenerate (the coefficients are machine
   numbers, so an exactly flat direction shows at about 1e-16), above it
   definite. A weak curvature is therefore not taken for a flat
   direction unless it is weaker than the rounding of the coefficients. *)
dcKind[h_] := Module[{a = h[[1, 1]], b = h[[1, 2]], c = h[[2, 2]], den, r},
  den = Abs[a c] + b^2;
  r = If[den == 0, 0, (a c - b^2)/den];
  Which[
    r < -10^-13, "saddle",
    r <= 10^-13, If[a + c < 0, "saddle", "degenerate"],
    a > 0, "minimum",
    True, "saddle"]];

(* a polynomial in {X, Y} minimised over the plane (box === None) or
   over a box {{a, b}, {c, d}}:
   <|"Value", "Position" ({x, y}, an entry Missing along a flat
   direction), "Status" ("ok", "flat direction", "edge", "numerical",
   "no dependence", "no minimum"), "Method", "LocalMinima" (the isolated
   local minima found in the plane), "Isolated" (False when the
   stationary points are not isolated or were not all found)|>.
   "no minimum" (plane only): no minimum was found -- the polynomial is
   unbounded below, the stationary points found are saddles and the
   search does not end at a minimum, or the polynomial is lower far out
   than at any of them. (Whether a polynomial attains its infimum is not
   decided in general: a decrease that shows only beyond a box 1000
   times larger than everything found, or by less than 1e-9, is not
   seen.) *)
dcPolyMin[polyIn_, {X_, Y_}, box_] := Module[
  {p = SetPrecision[polyIn, 40], dx, dy, deg, lim, descend, leave, val, hs, hess, res, cl, fm, bq, sc, fs, bs,
   at, sols, stat = {}, mins = {}, isolated = True, flatQ = False, noMin = False, cand, desc, descOK, best,
   edges, inQ, big, vB, status = "ok", method = "stationary points", out, xe, ye},
  dx = !FreeQ[p, X]; dy = !FreeQ[p, Y];
  lim = If[box === None, {{-Infinity, Infinity}, {-Infinity, Infinity}}, box];
  val[{x_, y_}] := N[p /. {X -> x, Y -> y}];
  out[v_, pos_, st_, me_] := <|"Value" -> v, "Position" -> pos, "Status" -> st, "Method" -> me,
                               "LocalMinima" -> N[mins], "Isolated" -> isolated|>;
  If[!dx && !dy,
    isolated = False;
    Return[out[N[p], {Missing["NoDependence"], Missing["NoDependence"]}, "no dependence", "constant"]]];
  If[!dx || !dy,
    isolated = False;
    res = If[dx, dcUniMin[CoefficientList[p, X], lim[[1]]], dcUniMin[CoefficientList[p, Y], lim[[2]]]];
    Return[If[NumericQ[res[[1]]],
      out[res[[1]], If[dx, {res[[2]], Missing["Flat"]}, {Missing["Flat"], res[[2]]}], "flat direction",
          "stationary points on a line"],
      out[Missing["NoMinimum"], {Missing["NoMinimum"], Missing["NoMinimum"]}, "no minimum",
          "stationary points on a line"]]]];
  hs = {{D[p, {X, 2}], D[D[p, X], Y]}, {D[D[p, X], Y], D[p, {Y, 2}]}};
  hess[{x_, y_}] := hs /. {X -> x, Y -> y};
  cl = CoefficientList[p, {X, Y}];
  deg = Max[Total[# - 1] & /@ Position[cl, _?(# != 0 &), {2}, Heads -> False]];
  If[deg <= 2,
    (* one linear solve, in coordinates scaled by the curvatures *)
    method = "linear solve";
    fm = hs/2;
    bq = {D[p, X], D[p, Y]} /. {X -> 0, Y -> 0};
    sc = If[# == 0, 1, 1/Sqrt[Abs[#]]] & /@ Diagonal[fm];
    fs = Outer[Times, sc, sc] fm; bs = sc bq;
    Switch[dcKind[fm],
      "saddle", noMin = True,
      "degenerate",
        (* a flat direction: a minimum only if there is no slope along it *)
        at = -PseudoInverse[fs, Tolerance -> 10^-11] . bs/2;
        If[Norm[bs + 2 fs . at] > 10^-9 Norm[bs], noMin = True, stat = {sc at}; flatQ = True];
        isolated = False,
      _, stat = {-sc LinearSolve[fs, bs]/2}; mins = stat],
    sols = Quiet[NSolve[{D[p, X] == 0, D[p, Y] == 0}, {X, Y}, WorkingPrecision -> 40]];
    If[MatchQ[sols, {{_Rule, _Rule} ...}],
      stat = If[sols === {}, {}, Re /@ Select[{X, Y} /. sols, AllTrue[#, dcNearReal] &]];
      mins = Select[stat, dcKind[hess[#]] =!= "saddle" &],
      isolated = False]];
  If[box =!= None,
    (* on a box: the stationary points inside, and the four edges, each a
       polynomial in one variable *)
    inQ[{x_, y_}] := lim[[1, 1]] <= x <= lim[[1, 2]] && lim[[2, 1]] <= y <= lim[[2, 2]];
    edges = Join[
      Table[With[{r = dcUniMin[CoefficientList[p /. X -> xe, Y], lim[[2]]]},
              If[NumericQ[r[[2]]], {xe, r[[2]]}, {xe, lim[[2, 1]]}]], {xe, lim[[1]]}],
      Table[With[{r = dcUniMin[CoefficientList[p /. Y -> ye, X], lim[[1]]]},
              If[NumericQ[r[[2]]], {r[[2]], ye}, {lim[[1, 1]], ye}]], {ye, lim[[2]]}]];
    cand = Join[Select[stat, inQ], edges];
    best = First[SortBy[cand, val]];
    status = Which[
      AnyTrue[Flatten[{best[[1]] - lim[[1]], best[[2]] - lim[[2]]}], # == 0 &], "edge",
      flatQ || dcKind[hess[best]] === "degenerate", "flat direction",
      True, "ok"];
    Return[out[val[best], N[best], status, method]]];
  If[noMin,
    Return[out[Missing["NoMinimum"], {Missing["NoMinimum"], Missing["NoMinimum"]}, "no minimum", method]]];
  If[deg <= 2,
    best = First[stat];
    Return[out[val[best], N[best], If[flatQ, "flat direction", "ok"], method]]];
  (* quartic: a search that does not rest on the stationary points --
     exact steps along the two axes in turn, from the origin. It gives
     the value in a flat valley, and catches a root lost to rounding.
     Where it stops at a saddle, it leaves along the direction of
     negative curvature (the exact minimum on that line) and goes on. *)
  descend[start_] := Module[{pt = start, v0 = Infinity, v1, r},
    Do[
      r = dcUniMin[CoefficientList[p /. Y -> pt[[2]], X], lim[[1]]];
      If[NumericQ[r[[2]]], pt = {r[[2]], pt[[2]]}];
      r = dcUniMin[CoefficientList[p /. X -> pt[[1]], Y], lim[[2]]];
      If[NumericQ[r[[2]]], pt = {pt[[1]], r[[2]]}];
      v1 = val[pt];
      If[v0 - v1 <= 10^-13 (1 + Abs[v1]), Break[]];
      v0 = v1, {60}];
    pt];
  leave[pt_] := Module[{es = Eigensystem[hess[pt]], dir, tv, r},
    dir = es[[2, First[Ordering[Re[es[[1]]], 1]]]];
    r = dcUniMin[CoefficientList[p /. Thread[{X, Y} -> pt + tv dir], tv], {-Infinity, Infinity}];
    If[NumericQ[r[[2]]] && r[[1]] < val[pt], pt + r[[2]] dir, pt]];
  desc = descend[{0, 0}];
  Do[
    If[dcKind[hess[desc]] =!= "saddle", Break[]];
    With[{next = leave[desc]}, If[next === desc, Break[]]; desc = descend[next]], {6}];
  (* where it stops is a minimum only if no curvature is negative there *)
  descOK = dcKind[hess[desc]] =!= "saddle";
  cand = Join[mins, If[descOK, {desc}, {}]];
  If[cand === {},
    Return[out[Missing["NoMinimum"], {Missing["NoMinimum"], Missing["NoMinimum"]}, "no minimum", method]]];
  best = First[SortBy[cand, val]];
  (* is the polynomial lower far out? Its exact minimum on the sides of a
     box a thousand times larger than everything found *)
  big = 10^3 Max[1, #] & /@ Transpose[Abs[Join[stat, {desc}]]];
  vB = Min[Join[
    Table[First[dcUniMin[CoefficientList[p /. X -> xe, Y], {-big[[2]], big[[2]]}]], {xe, {-big[[1]], big[[1]]}}],
    Table[First[dcUniMin[CoefficientList[p /. Y -> ye, X], {-big[[1]], big[[1]]}]], {ye, {-big[[2]], big[[2]]}}]]];
  If[vB < val[best] - 10^-9 (1 + Abs[val[best]]),
    Return[out[Missing["NoMinimum"], {Missing["NoMinimum"], Missing["NoMinimum"]}, "no minimum", method]]];
  status = Which[
    mins === {}, method = "local search"; If[dcKind[hess[best]] === "degenerate", "flat direction", "numerical"],
    descOK && val[desc] < Min[val /@ mins] - 10^-9 (1 + Abs[val[desc]]), method = "local search"; "numerical",
    dcKind[hess[best]] === "degenerate", "flat direction",
    True, "ok"];
  out[val[best], N[best], status, method]];

(* the bounding box of {d < level} for a polynomial d in {X, Y}:
   {{xlo, xhi} | None, {ylo, yhi} | None}; None = not found (the region
   is unbounded in that variable, or the polynomial does not depend on
   the other one in a way that closes it) *)
dcBBox[dIn_, {X_, Y_}, level_] := Module[{d = SetPrecision[dIn, 40] - SetPrecision[level, 40], ext, one},
  one[v_] := Module[{s = Quiet[NSolve[d == 0, v, WorkingPrecision -> 40]], r},
    r = If[MatchQ[s, {{_Rule} ..}], Re /@ Select[v /. s, dcNearReal], {}];
    If[Length[r] >= 2, N[{Min[r], Max[r]}], None]];
  ext[v_, w_] := Module[{s = Quiet[NSolve[{d == 0, D[d, w] == 0}, {v, w}, WorkingPrecision -> 40]], r},
    r = If[MatchQ[s, {{_Rule, _Rule} ..}], Re[First[#]] & /@ Select[{v, w} /. s, AllTrue[#, dcNearReal] &], {}];
    If[Length[r] >= 2, N[{Min[r], Max[r]}], None]];
  Which[
    FreeQ[d, X] && FreeQ[d, Y], {None, None},
    FreeQ[d, Y], {one[X], None},
    FreeQ[d, X], {None, one[Y]},
    True, {ext[X, Y], ext[Y, X]}]];

(* ---------- the reference on the SM side ("Region" -> "SM") ----------
   The level of a plane of coefficients whose chi2 is a polynomial of degree 3 or more is counted from
   the lowest chi2 in C0: the connected part, around the SM point (the two coordinates of the plane at
   0, the others at their "Fixed" values), of the region where chi2 < chi2(SM) + Delta, Delta the
   largest level of the call ("DeltaChi2"). The rule of the bounds on a line ("Region" of
   SingleOperatorBounds), in two dimensions. What is drawn is every allowed patch in the panel; only
   the level depends on "Region".

   How C0 is found (dcSMRegion2D):
   - the chi2 of the plane as a polynomial formed from the stored arrays (dcPlane40, as boundsQuartics
     forms the quartic of a line) with $dcRefWP = 150 digits and made exact (the coefficients of exact
     arithmetic to 1e-150 relative; the stored numbers are binary fractions), evaluated exactly at exact
     points. Its valleys can reach far out (|c| ~ 1e6 to 1e18 on the planes of the Higgs signal
     strengths), where the expanded polynomial in machine numbers, and the arrays in machine numbers,
     cancel to nothing. Where the arrays do not give a polynomial (a remainder that depends on the
     plane), the expanded polynomial of dcPlane, made exact;
   - its stationary points (NSolve, 200 digits: with 60 the far roots of planes with a direction 1e-34
     times flatter than the other come out wrong), classified by the Hessian (dcKind);
   - C0 is built from connections that are each a path below the threshold L = chi2(SM) + Delta
     (strictly: below L - 1e-9 (1 + |L|); a saddle at the level, to that tolerance, joins nothing):
     the path of a descent (dcDescend: steps to the FIRST local minimum along a direction, so that the
     chi2 falls along every step) joins its start and its end; a saddle below L joins the ends of the
     two paths that leave it along its direction of negative curvature; a straight segment on which
     the chi2 stays below L (its exact maximum, dcSegMax) joins its two ends. A saddle that is not
     found leaves C0 smaller, never larger; every minimum of NSolve below L is the start of a descent
     (its position polished), so a minimum is joined to C0 only through such paths;
   - the reference = the lowest chi2 of the minima in C0 (of equally deep ones a stationary point of
     NSolve, then the one nearest the SM point); a NOTE when the expanded polynomial in machine
     numbers (from which the regions are traced, and which "Function" and "DeltaChi2" return)
     differs from it by more than 1e-9 (1 + |value|) there;
   - Asimov data (chi2(SM) = 0 to 1e-8 and the SM point stationary): the SM point, chi2(SM);
   - a descent from the SM point (or inside C0, ending below the minima found) that does not end
     within the escape radius (|c| < 1e25, or a million times the farthest stationary point when that is
     farther: dcEscapeRadius): the chi2 keeps decreasing for ever, status "no minimum" and the ERROR / NOTE
     of "Global"; stationary points that are not isolated: what the descents give (status "flat
     direction" where the chi2 is flat at the reference, "numerical" with a NOTE otherwise).
   A chi2 of degree 2 or less has one stationary point and convex level sets: there "SM" and "Global"
   coincide, and the calculation of "Global" is used. Where "Global" gives the same reference
   (dcSameRef), its result is returned unchanged (dcMinimum). A plane on which the chi2 depends on one
   parameter only: the rule of the bounds on that line (dcSMRegion1D). *)

$dcRefWP = 150;

(* a number or a point rounded to $dcRefWP digits and made exact. The points of the analysis are exact
   rationals, and so are the values, slopes and comparisons of the exact polynomial at them: with numbers
   of 150 digits, the precision Mathematica tracks fell to 90 digits at |c| ~ 1e17, and a step that
   lowered the chi2 by 1e-32 was not seen *)
dcEx[x_] := SetPrecision[SetPrecision[x, $dcRefWP], Infinity];
(* an exact number, or a list of them, in machine numbers; below 1e-300 in size 0. (N of an exact number below the
   machine range gives General::munfl: the chi2 and the coordinates of an exact minimum of Asimov data, 1e-600) *)
dcN[x_List] := dcN /@ x;
dcN[x_] := If[NumericQ[x] && Abs[x] < 10^-300, 0., N[x]];
(* the total degree of a polynomial in {X, Y} *)
dcTotalDegree[p_, {X_, Y_}] := Max[0, Total /@ (First /@ CoefficientRules[p, {X, Y}])];
dcPVal[p_, {X_, Y_}, {x_, y_}] := p /. {X -> x, Y -> y};
dcHessAt[pd_List, {X_, Y_}, {x_, y_}] := {{pd[[4]], pd[[5]]}, {pd[[5]], pd[[6]]}} /. {X -> x, Y -> y};
(* p at a point, exactly (the point made exact) *)
dcVal[p_, XY_List, pt_List] := dcPVal[p, XY, dcEx[pt]];
(* a polynomial with coefficients cl (lowest power first) at t (no 0^0) *)
dcHorner[cl_List, t_] := Fold[#1 t + #2 &, 0, Reverse[cl]];
(* the coefficients, lowest power first, of p on the line pt + t dir (t = the symbol \[FormalT]) *)
dcLineCL[p_, {X_, Y_}, pt_List, dir_List] :=
  CoefficientList[Expand[p /. {X -> pt[[1]] + \[FormalT] dir[[1]], Y -> pt[[2]] + \[FormalT] dir[[2]]}], \[FormalT]];
(* the real roots of the polynomial with coefficients cl, isolated exactly (the coefficients made exact:
   with numbers, NSolve hung on polynomials whose coefficients span hundreds of orders of magnitude, those
   of a line between two points 1e-60 apart), 60 digits *)
dcRealRoots[clIn_List] := Module[{z = \[FormalZ], cl = SetPrecision[clIn, Infinity], sol},
  While[Length[cl] > 1 && Last[cl] == 0, cl = Most[cl]];
  If[Length[cl] <= 1, Return[{}, Module]];
  sol = Quiet[NSolve[cl . z^Range[0, Length[cl] - 1] == 0, z, Reals, WorkingPrecision -> 60]];
  If[MatchQ[sol, {{_Rule} ..}], Sort[z /. sol], {}]];

(* the stationary points of a polynomial on a line, cl its (exact) coefficients: {d, pts}, d the coefficients of
   its derivative, pts the distinct real roots of d in increasing order, exact. A root at t = 0 exactly (the start
   stationary along the line) is taken out of d before the roots are isolated and put back as the exact 0; every
   other root is kept, however near 0 (no cutoff on t: with a cutoff t > 1e-25 the first minimum along a line of
   length 1e25 would be skipped, and the path would cross a barrier). Equal
   roots count once; the copies of a multiple root that differ in their last digits stay apart, and the sign of d
   between them is that of d there (exact), so no tolerance decides what a root is *)
dcLineCrit[cl0_List] := Module[{cl = SetPrecision[cl0, Infinity], d, m = 0, pts},
  While[Length[cl] > 1 && Last[cl] == 0, cl = Most[cl]];
  If[Length[cl] <= 1, Return[{{0}, {}}, Module]];
  d = Rest[cl] Range[Length[cl] - 1];
  While[m < Length[d] - 1 && d[[m + 1]] == 0, m++];
  pts = Sort[Join[dcEx /@ dcRealRoots[Drop[d, m]], If[m > 0, {0}, {}]]];
  {d, DeleteDuplicates[pts]}];
(* the sign of d on the intervals (-Infinity, p1), (p1, p2), ..., (pn, Infinity) between the points pts (element
   k + 1 for the k-th), exactly *)
dcLineSigns[d_List, pts_List] := Module[{n = Length[pts], k},
  If[n === 0, {Sign[dcHorner[d, 0]]},
    Table[Sign[dcHorner[d, Which[k === 0, pts[[1]] - 1 - Abs[pts[[1]]], k === n, pts[[n]] + 1 + Abs[pts[[n]]],
                                  True, (pts[[k]] + pts[[k + 1]])/2]]], {k, 0, n}]]];
(* from the interval a, along increasing t: the first local minimum (a point of pts), None when the polynomial
   decreases for ever, "rise" when it does not decrease on interval a *)
dcScanRight[sg_List, pts_List, a_Integer] := Module[{b},
  If[sg[[a + 1]] >= 0, Return["rise", Module]];
  b = SelectFirst[Range[a + 1, Length[pts]], sg[[# + 1]] > 0 &, None];
  If[b === None, None, pts[[b]]]];
(* the same along decreasing t *)
dcScanLeft[sg_List, pts_List, a_Integer] := Module[{b},
  If[sg[[a + 1]] <= 0, Return["rise", Module]];
  b = SelectFirst[Range[a - 1, 0, -1], sg[[# + 1]] < 0 &, None];
  If[b === None, None, pts[[b + 1]]]];

(* the first local minimum for t > 0 of the polynomial with (exact) coefficients cl: its t (exact);
   0 when it does not decrease from t = 0; None when it decreases for ever *)
dcFirstMin[cl0_List] := Module[{d, pts, r},
  {d, pts} = dcLineCrit[cl0];
  (* from the interval to the right of 0 (of the point 0 when it is one) *)
  r = dcScanRight[dcLineSigns[d, pts], pts, Count[pts, q_ /; q <= 0]];
  Which[r === "rise", 0, r === None, None, True, r]];

(* the two descents from a saddle s along its direction of negative curvature e, cl the (exact) coefficients of p
   on the line s + t e: <|1 -> t, -1 -> t|> (t < 0 on the side -1), each the first local minimum on that side, None
   when p falls for ever there, or Missing when there is no descent on that side. s is a saddle to 150 digits (or
   the end of a descent), so p need not be stationary at t = 0 along the line: it rises from 0 to the line's
   maximum tm next to it (the saddle on the line), and falls from tm on both sides. The side away from tm is
   followed from 0, the side through tm only when p(tm) < L - tol: the path rises from p(s) to p(tm) and is below
   the level only then. No cutoff on t: the roots are exact to 60 digits whatever the length of e *)
dcSaddleSplit[cl0_List, L_, tol_] := Module[{d, pts, sg, k, a, s0, b, rt, lf},
  {d, pts} = dcLineCrit[cl0];
  sg = dcLineSigns[d, pts];
  k = FirstPosition[pts, 0, None, {1}, Heads -> False];
  {rt, lf} = Which[
    (* stationary at t = 0 exactly: both sides from the point 0 *)
    k =!= None, {dcScanRight[sg, pts, First[k]], dcScanLeft[sg, pts, First[k] - 1]},
    a = Count[pts, q_ /; q < 0]; s0 = sg[[a + 1]]; s0 > 0,
      (* p rises along +e: the left side from 0; the right side over the maximum tm *)
      b = SelectFirst[Range[a + 1, Length[pts]], sg[[# + 1]] < 0 &, None];
      {If[b === None || !(dcHorner[SetPrecision[cl0, Infinity], pts[[b]]] < L - tol), "rise", dcScanRight[sg, pts, b]],
       dcScanLeft[sg, pts, a]},
    s0 < 0,
      b = SelectFirst[Range[a - 1, 0, -1], sg[[# + 1]] > 0 &, None];
      {dcScanRight[sg, pts, a],
       If[b === None || !(dcHorner[SetPrecision[cl0, Infinity], pts[[b + 1]]] < L - tol), "rise", dcScanLeft[sg, pts, b]]},
    True, {"rise", "rise"}];
  <|1 -> If[rt === "rise", Missing["NoDescent"], rt], -1 -> If[lf === "rise", Missing["NoDescent"], lf]|>];

(* the maximum of p on the segment from a to b (exact: the polynomial on the line, its stationary points).
   Any two distinct points are a segment, however close: a tolerance would join the wells of a plane whose
   coordinates are 1e-42 apart across a barrier *)
dcSegMax[p_, XY_List, a0_List, b0_List] := Module[{a = dcEx[a0], b = dcEx[b0], cl, d},
  If[a == b, Return[dcPVal[p, XY, a], Module]];
  cl = dcLineCL[p, XY, a, b - a];
  While[Length[cl] > 1 && Last[cl] == 0, cl = Most[cl]];
  (* p constant on the line (CoefficientList of 0 is {}) *)
  If[Length[cl] <= 1, Return[If[cl === {}, 0, First[cl]], Module]];
  d = Rest[cl] Range[Length[cl] - 1];
  Max[dcHorner[cl, #] & /@ Join[{0, 1}, dcEx /@ Select[dcRealRoots[d], 0 < # < 1 &]]]];

(* the Newton decrement with the absolute values of the curvatures, g.|H|^-1.g/2 (what a step of
   Newton's method would gain; 0 at a stationary point) *)
dcDecrement[g_List, h_List] := Module[{lam, vec, mu, a},
  {lam, vec} = Eigensystem[h];
  vec = Normalize /@ vec;
  mu = 10^-60 Max[Max[Abs[lam]], 10^-300];
  a = Max[#, mu] & /@ Abs[lam];
  Total[(vec . g)^2/a]/2];

(* the radius at which a descent is an escape: 1e25, or a million times the largest coordinate of a stationary
   point of NSolve when that is farther (the plane's own scale). A fixed 1e25 would take the descent to a well at
   x = 2e30 for an escape. On the planes of the registry's data the radius is 1e25 but for a few planes such as
   {CHe[3,3], CHl1[3,3]} of the Higgs data (a stationary point at 2.1e19: 2.1e25) *)
dcEscapeRadius[stat_List] := Max[10^25, 10^6 Max[0, Abs[Flatten[{stat}]]]];
(* a line from pt along dir on which p falls for ever (dcFirstMin None): its point where it leaves the square
   |c| < rad (the radius at which a descent is an escape) and p there, exactly. An escape is then compared with
   the minima of C0 by that value, not by the value where it starts (from a saddle at 1.25 below the level,
   1 + x^2 - x^4 + y^2 falls for ever, yet the start is above the minimum 1) *)
dcRayEnd[p_, XY_List, pt_List, dir_List, rad_ : 10^25] := Module[{ts, e, i},
  ts = Table[If[dir[[i]] == 0, Infinity, (Sign[dir[[i]]] rad - pt[[i]])/dir[[i]]], {i, 2}];
  e = dcEx[pt + Max[0, Min[ts]] dir];
  {e, dcPVal[p, XY, e]}];

(* a descent on the (exact) polynomial pd[[1]] (pd = {p, p_X, p_Y, p_XX, p_XY, p_YY}) from start, on
   exact points. Each step: the direction of Newton's method with the absolute values of the curvatures
   (a descent direction also where a curvature is negative; from slopes and curvatures with $dcRefWP
   digits), followed to the FIRST local minimum on that line, so that p falls along the whole step.
   <|"End", "Value" (exact), "Kind" ("minimum": no gain left (Newton decrement below 1e-60 (1 + |p|)),
   no negative curvature; "saddle": no gain left and a negative curvature; "escape": beyond |c| = rad
   (dcEscapeRadius; or decreasing for ever along a line); "stuck": nmax steps, or a step that no longer lowers p
   while the decrement is not small), "Path" (start and the end of every step)|> *)
dcDescend[pd_List, XY_List, start_List, rad_ : 10^25, nmax_Integer : 200] := Module[
  {p = pd[[1]], pt, v, path, g, h, lam, vec, mu, a, dir, t, ptN, vN, kind = "stuck", negQ, i},
  pt = dcEx[start]; v = dcPVal[p, XY, pt]; path = {pt};
  Do[
    g = N[{pd[[2]], pd[[3]]} /. Thread[XY -> pt], $dcRefWP];
    h = N[dcHessAt[pd, XY, pt], $dcRefWP];
    {lam, vec} = Eigensystem[h];
    vec = Normalize /@ vec;
    negQ = Min[lam] < -10^-60 Max[Abs[lam]];
    mu = 10^-60 Max[Max[Abs[lam]], 10^-300];
    a = Max[#, mu] & /@ Abs[lam];
    (* converged: the decrement with the curvatures as they are (bounded below at 1e-140 of the largest only):
       the bound of the step direction would let a valley 1e-96 times flatter than across look converged *)
    If[Total[(vec . g)^2/(Max[#, 10^-140 Max[Abs[lam]], 10^-300] & /@ Abs[lam])]/2 <= 10^-60 (1 + Abs[v]),
      kind = If[negQ, "saddle", "minimum"]; Break[]];
    dir = dcEx[-Total[((vec . g)/a) vec]];
    t = dcFirstMin[dcLineCL[p, XY, pt, dir]];
    (* p falls for ever along this line: the escape ends where the line leaves |c| < 1e25, with p there *)
    If[t === None, kind = "escape"; {pt, v} = dcRayEnd[p, XY, pt, dir, rad]; AppendTo[path, pt]; Break[]];
    ptN = dcEx[pt + t dir]; vN = dcPVal[p, XY, ptN];
    (* no decrease although the Newton decrement is not small: not a minimum (the end of what the working
       precision resolves on a valley that goes on) *)
    If[!(vN < v), kind = "stuck"; Break[]];
    pt = ptN; v = vN; AppendTo[path, pt];
    If[Max[Abs[pt]] > rad, kind = "escape"; Break[]],
    {i, nmax}];
  <|"End" -> pt, "Value" -> v, "Kind" -> kind, "Path" -> path|>];

(* a stationary point (a saddle of NSolve) made more precise: Newton's method on the gradient *)
dcPolish[pd_List, XY_List, start_List] := Module[{pt = dcEx[start], g, h, i},
  Do[g = N[{pd[[2]], pd[[3]]} /. Thread[XY -> pt], $dcRefWP]; h = N[dcHessAt[pd, XY, pt], $dcRefWP];
    If[Det[h] == 0, Break[]];
    pt = dcEx[pt - LinearSolve[h, g]], {i, 8}];
  pt];

(* two classes of a union of nodes joined: the labels of b's class become a's *)
dcJoin[cls_List, a_Integer, b_Integer] := With[{ca = cls[[a]], cb = cls[[b]]}, Replace[cls, cb -> ca, {1}]];

(* the chi2 of a plane of coefficients as a polynomial in {X, Y}, formed from the stored arrays (with
   prec Infinity: exactly; the stored numbers are binary fractions), as boundsQuartics forms the
   quartic of a line: the residual of each bin as a polynomial in the plane (six coefficients: 1, X,
   Y, X^2, X Y, Y^2), contracted block by block with W. pres: the plane's coordinates in these
   arrays; sub: coordinate -> X | Y; fx: the fixed values. $Failed when the arrays are not of that
   form (a fixed value or a remainder that is not a number). The quadratic parts are restricted to the
   slots the plane reaches. *)
dcPlane40Quad[qd_, idx_List, c0_List, ex_List, ey_List, prec_ : 40] := If[qd === None, ConstantArray[0, 6],
  Module[{un = qd["U"][[All, idx]], u0m, uxm, uym, sp, u, q, u0, ux, uy, q0, qx, qy},
    u0m = Normal[un . N[c0]]; uxm = Normal[un . ex]; uym = Normal[un . ey];
    sp = Flatten[Position[Unitize[Abs[u0m] + Abs[uxm] + Abs[uym]], 1, {1}, Heads -> False]];
    If[sp === {}, Return[ConstantArray[0, 6], Module]];
    u = SetPrecision[Normal[un[[sp]]], prec]; q = SetPrecision[Normal[qd["q"]][[sp, sp]], prec]; q = (q + Transpose[q])/2;
    u0 = u . c0; ux = u . ex; uy = u . ey;
    (* q symmetric: three products with q (two when nothing is fixed) instead of six *)
    {qx, qy} = {q . ux, q . uy};
    q0 = If[AllTrue[u0, # == 0 &], 0 u0, q . u0];
    {u0 . q0, 2 ux . q0, 2 uy . q0, ux . qx, 2 ux . qy, uy . qy}]];
dcPlane40[arr_Association, pres_List, sub_List, fx_List, {X_, Y_}, prec_ : 40] := Module[
  {vars = arr["Variables"], pos, c0, ex, ey, idx, rem, nB, Ac, l0, lx, ly, qd, M, mono, tot = 0, val, pri,
   blk, b, mb, w},
  mono = {1, X, Y, X^2, X Y, Y^2};
  If[!AllTrue[Join[pres, First /@ fx], MemberQ[vars, #] &] || IntersectingQ[pres, First /@ fx] ||
     !AllTrue[fx[[All, 2]], accessorRealQ], Return[$Failed, Module]];
  pos = AssociationThread[vars -> Range[Length[vars]]];
  c0 = ConstantArray[0, Length[vars]]; ex = c0; ey = c0;
  Scan[(c0[[pos[#[[1]]]]] = SetPrecision[Re[N[#[[2]]]], prec]) &, fx];
  Scan[If[(# /. sub) === X, ex[[pos[#]]] = 1, ey[[pos[#]]] = 1] &, pres];
  nB = Length[arr["R0"]];
  val = c0 + X ex + Y ey;
  If[nB > 0,
    rem = arr["Remainder"] /. Thread[vars -> val];
    If[!FreeQ[rem, X | Y], Return[$Failed, Module]];
    rem = N[rem];
    If[!VectorQ[rem, accessorRealQ], Return[$Failed, Module]];
    idx = Flatten[Position[Unitize[Abs[N[c0]] + ex + ey], 1, {1}, Heads -> False]];
    Ac = SetPrecision[Normal[arr["A"][[All, idx]]], prec];
    {l0, lx, ly} = {Ac . c0[[idx]], Ac . ex[[idx]], Ac . ey[[idx]]};
    qd = Map[dcPlane40Quad[#, idx, c0[[idx]], ex[[idx]], ey[[idx]], prec] &, arr["Quad"]];
    M = Transpose[{SetPrecision[Re[N[arr["R0"]]], prec] - l0 - SetPrecision[Re[rem], prec], -lx, -ly,
                   ConstantArray[0, nB], ConstantArray[0, nB], ConstantArray[0, nB]}] - qd;
    Do[b = arraysBlockBins[blk]; mb = M[[b]];
      w = blockWeight[blk, prec];
      tot += If[AllTrue[Flatten[mb[[All, 2 ;;]]], # == 0 &],
        With[{c = mb[[All, 1]]}, c . w . c],
        mono . (Transpose[mb] . w . mb) . mono],
      {blk, arr["Blocks"]}]];
  pri = Total[Which[
      priorComboQ[#[[1]]],
        ((Total[(SetPrecision[#[[2]], prec] If[KeyExistsQ[pos, #[[1]]], val[[pos[#[[1]]]]], 0]) & /@ priorTerms[#[[1]]]] -
          SetPrecision[#[[2, 1]], prec])/SetPrecision[#[[2, 2]], prec])^2,
      KeyExistsQ[pos, #[[1]]], ((val[[pos[#[[1]]]]] - SetPrecision[#[[2, 1]], prec])/SetPrecision[#[[2, 2]], prec])^2,
      True, (SetPrecision[#[[2, 1]], prec]/SetPrecision[#[[2, 2]], prec])^2] & /@ arr["Priors"]];
  Expand[tot + pri]];
(* dcPlane40QuadP -- the quadratic response of one bin to the profiled variables of a plane:
   with c = c0 + X ex + Y ey + sum_j p_j e_j the cross terms of the fixed values c0 and p_j are linear in p_j,
   2 (U e_j).q.(U c0) each, and go into the column of p_j (as arraysRestrict does for Chi2Function). A term of p_j
   with X, Y or another profiled variable is not of that form: $Failed (the profile check refuses such terms; the
   plane then takes the numerical route). *)
dcPlane40QuadP[qd_, c0_List, ex_List, ey_List, pidx_List, prec_] := If[qd === None || pidx === {}, ConstantArray[0, Length[pidx]],
  Module[{un = qd["U"], q, up, u0, ux, uy, aq, bad},
    up = Normal[un[[All, pidx]]];
    If[AllTrue[Flatten[up], # == 0 &], Return[ConstantArray[0, Length[pidx]], Module]];
    q = SetPrecision[Normal[qd["q"]], prec]; q = (q + Transpose[q])/2;
    up = SetPrecision[up, prec];
    u0 = SetPrecision[Normal[un . N[c0]], prec]; ux = Normal[un . ex]; uy = Normal[un . ey];
    aq = Abs[N[q]];
    bad = Max[Flatten[{Abs[N[Transpose[up] . q . ux]] - 1.*^-12 Transpose[Abs[N[up]]] . aq . Abs[ux],
                       Abs[N[Transpose[up] . q . uy]] - 1.*^-12 Transpose[Abs[N[up]]] . aq . Abs[uy],
                       Abs[N[Transpose[up] . q . up]] - 1.*^-12 Transpose[Abs[N[up]]] . aq . Abs[N[up]], {0.}}]];
    If[bad > 0, Return[$Failed, Module]];
    2 Transpose[up] . q . u0]];
(* dcPlane40G -- the Gram matrix of a plane of coefficients with profiled variables:
   the residual of arr (and a row per prior) as a matrix over the basis {1, X, Y, X^2, X Y, Y^2} and the
   profiled variables ps, with prec digits (Infinity: exact); G = sum of M^T W M per block and of the prior rows'
   products. {G, ps}, or $Failed as dcPlane40 (a remainder that depends on X or Y, a variable that is not a
   coordinate). The chi2 is basis.G.basis; dcPlane40TotalProfiled eliminates ps exactly (a Schur complement). *)
dcPlane40G[arr_Association, pres_List, sub_List, fx_List, {X_, Y_}, ps_List, prec_] := Module[
  {vars = arr["Variables"], pos, np = Length[ps], nbas, c0, ex, ey, crow, idx, idxQ, rem, nB, Ac, M, G, qd, qp, b, mb, w,
   val, prow, blk},
  nbas = 6 + np;
  If[!AllTrue[Join[pres, First /@ fx, ps], MemberQ[vars, #] &] || IntersectingQ[pres, First /@ fx] ||
     IntersectingQ[ps, Join[pres, First /@ fx]] || !AllTrue[fx[[All, 2]], accessorRealQ], Return[$Failed, Module]];
  pos = AssociationThread[vars -> Range[Length[vars]]];
  c0 = ConstantArray[0, Length[vars]]; ex = c0; ey = c0;
  Scan[(c0[[pos[#[[1]]]]] = SetPrecision[Re[N[#[[2]]]], prec]) &, fx];
  Scan[If[(# /. sub) === X, ex[[pos[#]]] = 1, ey[[pos[#]]] = 1] &, pres];
  (* the row of a coordinate over the basis *)
  crow[i_] := Join[{c0[[i]], ex[[i]], ey[[i]], 0, 0, 0}, Boole[# === vars[[i]]] & /@ ps];
  nB = Length[arr["R0"]];
  G = ConstantArray[0, {nbas, nbas}];
  If[nB > 0,
    val = c0 + X ex + Y ey;
    rem = arr["Remainder"] /. Thread[vars -> val];
    If[!FreeQ[rem, X | Y], Return[$Failed, Module]];
    rem = N[rem];
    If[!VectorQ[rem, accessorRealQ], Return[$Failed, Module]];
    idxQ = Flatten[Position[Unitize[Abs[N[c0]] + ex + ey], 1, {1}, Heads -> False]];
    idx = Union[idxQ, pos /@ ps];
    (* no coordinate on the plane, fixed or profiled: the residual is the constant R0 - rem (a likelihood of a
       combination may have none of them; its chi2 still counts) *)
    M = If[idx === {}, ConstantArray[0, {nB, nbas}],
      -SetPrecision[Normal[arr["A"][[All, idx]]], prec] . (crow /@ idx)];
    M[[All, 1]] += SetPrecision[Re[N[arr["R0"]]], prec] - SetPrecision[Re[rem], prec];
    qd = Map[dcPlane40Quad[#, idxQ, c0[[idxQ]], ex[[idxQ]], ey[[idxQ]], prec] &, arr["Quad"]];
    M[[All, 1 ;; 6]] -= qd;
    (* the cross terms of the fixed values and the profiled variables *)
    If[np > 0,
      qp = Map[dcPlane40QuadP[#, c0, ex, ey, pos /@ ps, prec] &, arr["Quad"]];
      If[MemberQ[qp, $Failed], Return[$Failed, Module]];
      M[[All, 7 ;; 6 + np]] -= qp];
    Do[b = arraysBlockBins[blk]; mb = M[[b]];
      w = blockWeight[blk, prec];
      G += Transpose[mb] . w . mb, {blk, arr["Blocks"]}]];
  prow[t_] := If[KeyExistsQ[pos, t], crow[pos[t]], ConstantArray[0, nbas]];
  Scan[Function[pr, With[{mu = SetPrecision[pr[[2, 1]], prec], sg = SetPrecision[pr[[2, 2]], prec]},
      With[{row = (If[priorComboQ[pr[[1]]], Total[(SetPrecision[#[[2]], prec] prow[#[[1]]]) & /@ priorTerms[pr[[1]]]],
                     prow[pr[[1]]]] - mu UnitVector[nbas, 1])/sg},
        G += Outer[Times, row, row]]]], arr["Priors"]];
  {G, ps}];
(* summed over the likelihoods idx (each with its profiled variables s["Profile"][[k]]), the union of the profiled
   variables eliminated: the polynomial in X, Y with prec digits; None when one part gives no polynomial *)
dcPlane40TotalProfiled[s_Association, idx_List, {X_, Y_}, prec_] := Module[{parts, psU, nU, G, k, gpp, gmp, gs, mono},
  parts = Table[With[{arr = s["Arrays"][[k]]},
      dcPlane40G[arr, Select[s["Vars"], MemberQ[arr["Variables"], #] &], Thread[s["Vars"] -> {X, Y}],
        Select[s["Fixed"], MemberQ[arr["Variables"], #[[1]]] &], {X, Y}, s["Profile"][[k]], prec]], {k, idx}];
  If[MemberQ[parts, $Failed], Return[None, Module]];
  psU = DeleteDuplicates[Join @@ parts[[All, 2]]]; nU = Length[psU];
  G = ConstantArray[0, {6 + nU, 6 + nU}];
  Scan[Function[pt, With[{ix = Join[Range[6], 6 + Flatten[Position[psU, #, {1}, Heads -> False] & /@ pt[[2]]]]},
      G[[ix, ix]] += pt[[1]]]], parts];
  gs = If[nU === 0, G,
    gpp = G[[7 ;;, 7 ;;]]; gmp = G[[1 ;; 6, 7 ;;]];
    G[[1 ;; 6, 1 ;; 6]] - gmp . LinearSolve[gpp, Transpose[gmp]]];
  mono = {1, X, Y, X^2, X Y, Y^2};
  Expand[mono . ((gs + Transpose[gs])/2) . mono]];
(* summed over the likelihoods idx of the plane; None when one of them does not give a polynomial. The parts
   are kept in $dcPartCache during one call of DeltaChi2 / DeltaChi2Plot (dcRegions), so that a combination
   does not form them again *)
$dcPartCache = None;
dcPlane40Total[s_Association, idx_List, XY_List, prec_ : Infinity] := Module[{parts, k},
  parts = Table[With[{arr = s["Arrays"][[k]]},
      If[AssociationQ[$dcPartCache] && KeyExistsQ[$dcPartCache, {k, prec}], $dcPartCache[{k, prec}],
        With[{pk = dcPlane40[arr, Select[s["Vars"], MemberQ[arr["Variables"], #] &], Thread[s["Vars"] -> XY],
                Select[s["Fixed"], MemberQ[arr["Variables"], #[[1]]] &], XY, prec]},
          If[AssociationQ[$dcPartCache], $dcPartCache[{k, prec}] = pk]; pk]]], {k, idx}];
  If[MemberQ[parts, $Failed], None, Expand[Total[parts]]]];

(* the reference of a plane of coefficients on the SM side: as dcPolyMin, <|"Value", "Position",
   "Status", "Method", "LocalMinima", "Isolated"|>, and "Notes" (to print), "OtherMinima" (the local
   minima found outside C0 whose chi2 is below the reference plus Delta: allowed patches that are not
   on the SM side; NSolve may miss some far out), "C0Data" (for the ranges of DeltaChi2Plot) *)
dcSMRegion[fn_String, s_Association, P_Association, name_String] :=
  If[And @@ P["Depends"], dcSMRegion2D[fn, s, P, name], dcSMRegion1D[fn, s, P, name, If[P["Depends"][[1]], 1, 2]]];

(* the polynomial of the analysis: from the arrays, formed with $dcRefWP digits and made exact (its
   coefficients equal those of exact arithmetic to 1e-150 relative, at a quarter of the time on likelihoods
   with running, whose arrays are dense), else the expanded one made exact *)
dcRefPoly[s_Association, P_Association] := If[KeyExistsQ[P, "PolyExact"], {P["PolyExact"], "arrays"},
  With[{pe = dcPlane40Total[s, P["Idx"], P["XY"], $dcRefWP]},
    If[pe === None, {SetPrecision[Expand[P["Poly"]], Infinity], "expanded"}, {SetPrecision[pe, Infinity], "arrays"}]]];

(* a number, or a list of them, on one line with 6 digits (3.3989e6); a number given with more digits than
   machine numbers (a position that needs them, dcReportPos) with all of them *)
dcFmt[x_?NumericQ] := ToString[NumberForm[If[InexactNumberQ[x] && Precision[x] =!= MachinePrecision, x, N[x]],
  If[InexactNumberQ[x] && Precision[x] =!= MachinePrecision, Floor[Precision[x]], 6],
  NumberFormat -> (If[#3 === "", #1, Row[{#1, "e", #3}]] &)]];
dcFmt[l_List] := "{" <> StringRiffle[dcFmt /@ l, ", "] <> "}";
dcFmt[x_] := ToString[x, InputForm];
(* the real points among the solutions of NSolve with 200 digits: the imaginary parts below 1e-60 of the size
   of the point plus that of the largest solution (a third of the digits of the solve: a triple root comes with
   a third of them), each point once (two within that tolerance are one). dcNearReal (1e-10 (1 + |z|)) would take
   the complex roots x = +-1e-12 i of the gradient of 1 + (x^2 + 1e-24)^2 + y^2 for three copies of x = 0 *)
dcRealSols[pts_List] := Module[{sc = Max[Append[Abs[N[Flatten[pts], 30]], 0]]},
  DeleteDuplicates[
    dcEx[Re[#]] & /@ Select[pts, Function[q, With[{t = 10^-60 (Norm[N[q, 30]] + sc)}, AllTrue[q, Abs[Im[#]] <= t &]]]],
    Function[{a, b}, Norm[N[a - b, 30]] <= 10^-60 (Norm[N[a, 30]] + Norm[N[b, 30]] + sc)]]];

(* the position to report for an exact point pt whose chi2 (val: the exact chi2 of the analysis at an exact
   point) is ref: machine numbers when val there equals ref to 1e-9 (1 + |ref|); else the fewest
   digits, from 17 up, that do (at |c| ~ 3e18 machine numbers are 512 apart, and the chi2 at the rounded
   point can be 398.8 instead of 64.0). The position with d digits is the point
   rounded to d significant digits (dcRoundDigits) as a number of precision d; it is tested at that decimal and
   at the binary values the number holds (SetPrecision[x, Infinity], dcEx: the digits beyond d that Mathematica
   keeps depend on what was computed before), so that the reference holds however it is read.
   {position, digits (None: machine)} *)
dcRoundDigits[x_, d_Integer] := If[x == 0, 0, With[{k = Floor[Log10[Abs[x]]] - d + 1}, Round[x/10^k] 10^k]];
dcReportPos[val_, pt_List, ref_] := Module[
  {ok = Function[e, Abs[val[e] - ref] <= 10^-9 (1 + Abs[ref])], okD, d},
  If[ok[dcEx[dcN[pt]]], Return[{dcN[pt], None}, Module]];
  okD = Function[dd, With[{rd = dcRoundDigits[#, dd] & /@ pt}, With[{xd = N[rd, dd]},
    ok[rd] && ok[SetPrecision[xd, Infinity]] && ok[dcEx[xd]]]]];
  d = SelectFirst[Range[17, $dcRefWP], okD, $dcRefWP];
  {N[dcRoundDigits[#, d] & /@ pt, d], d}];
(* a position in machine numbers (for the mark and the tracing of a figure); unchanged unless it holds numbers
   with more digits (dcReportPos) *)
dcMachinePos[p_] := If[FreeQ[p, x_Real /; Precision[x] =!= MachinePrecision], p, SetPrecision[p, MachinePrecision]];
(* the NOTE when a position needs more digits than machine numbers ("Minimum" and/or entries of "OtherMinima") *)
dcPrecisionNote[refD_, refPos_, nOther_Integer] := Which[
  refD === None && nOther === 0, {},
  refD =!= None,
    {"the reference minimum lies where machine numbers cannot hold its position to the precision the chi2 needs (rounded " <>
     "to machine numbers, the chi2 of the stored arrays there moves by more than 1e-9 (1 + |chi2|)): \"Minimum\" gives it with " <>
     ToString[refD] <> " digits, " <> dcFmt[refPos] <>
     If[nOther > 0, ", and \"OtherMinima\" gives " <> ToString[nOther] <> If[nOther === 1, " minimum", " minima"] <> " with more digits too", ""] <>
     ". Chi2Function and the other accessors work in machine numbers and do not reproduce the chi2 there."},
  True,
    {ToString[nOther] <> If[nOther === 1, " minimum", " minima"] <> " of \"OtherMinima\" lie where machine numbers cannot hold the " <>
     "position to the precision the chi2 needs: they are given with more digits. Chi2Function and the other accessors work in " <>
     "machine numbers and do not reproduce the chi2 there."}];

(* the NOTE when the expanded polynomial in machine numbers differs from the reference value *)
dcExpandedNote[P_Association, ref_, pos_List] := Module[{pm = Quiet[P["Fun"] @@ N[pos]]},
  If[NumericQ[pm] && Abs[pm - ref] <= 10.^-9 (1 + Abs[ref]), {},
    {"at the reference minimum (chi2 = " <> dcFmt[ref] <> " at " <> dcFmt[pos] <> ") the polynomial of " <>
     "the plane in machine numbers gives " <> If[NumericQ[pm], dcFmt[pm], ToString[pm, InputForm]] <> ": the reference is the chi2 of the stored arrays " <>
     "(the polynomial formed with " <> ToString[$dcRefWP] <> " digits, evaluated exactly); the regions, \"Function\" and \"DeltaChi2\" use the polynomial " <>
     "in machine numbers, which is not reliable there."}]];

dcSMRegion2D[fn_String, s_Association, P_Association, name_String] := Module[
  {XY = P["XY"], delta = s["RefDelta"], pE, src, pd, v0, L, tol, sols, isolated, stat = {}, kinds = {}, nsMins,
   nodes, cls, esc = {}, stack, item, dr, e, t1, lam, vec, cand, c0, mins, vals, best, ref, refE, pos, posR, refD, status,
   method, notes = {}, other, nPrec, cd, tie, sgn, hp, asimov, kk, rad, i, m, allMins},
  hp = dcEx;
  {pE, src} = dcRefPoly[s, P];
  pd = {pE, D[pE, XY[[1]]], D[pE, XY[[2]]], D[pE, {XY[[1]], 2}], D[pE, XY[[1]], XY[[2]]], D[pE, {XY[[2]], 2}]};
  v0 = dcPVal[pE, XY, {0, 0}];
  L = v0 + SetPrecision[delta, Infinity]; tol = 10^-9 (1 + Abs[L]);
  (* the stationary points *)
  sols = Quiet[NSolve[{pd[[2]] == 0, pd[[3]] == 0}, XY, WorkingPrecision -> 200]];
  isolated = MatchQ[sols, {{_Rule, _Rule} ...}];
  If[isolated,
    stat = If[sols === {}, {}, dcRealSols[XY /. sols]];
    kinds = dcKind[dcHessAt[pd, XY, #]] & /@ stat];
  nsMins = Pick[stat, (# =!= "saddle") & /@ kinds];
  rad = dcEscapeRadius[stat];
  cd = <|"Dim" -> 2, "PD" -> pd, "XY" -> XY, "L" -> L, "Tol" -> tol, "Radius" -> rad|>;
  (* Asimov data (chi2(SM) = 0 to 1e-8 and the SM point stationary): the reference is the SM point, chi2(SM).
     The analysis below still runs, for C0 and the minima outside it ("OtherMinima", the ranges of a figure) *)
  asimov = Abs[v0] <= 10^-8 &&
    dcDecrement[N[{pd[[2]], pd[[3]]} /. Thread[XY -> {0, 0}], 60], N[dcHessAt[pd, XY, {0, 0}], 60]] <= 10^-12;
  (* the nodes: the SM point; the minima of NSolve below L (polished by a descent: "seed"); the saddles
     below L (polished by Newton's method). stack: {start, node, depth, split}: descend from start, or
     (split) leave the saddle at start along its direction of negative curvature, on both sides *)
  nodes = {<|"Pos" -> hp[{0, 0}], "Kind" -> "point", "NS" -> False|>};
  stack = {{hp[{0, 0}], 1, 0, False}};
  Do[With[{q = If[kinds[[i]] === "saddle", dcPolish[pd, XY, stat[[i]]], stat[[i]]]},
      If[dcVal[pE, XY, q] < L - tol,
        AppendTo[nodes, <|"Pos" -> q, "Kind" -> If[kinds[[i]] === "saddle", "saddle", "seed"], "NS" -> True|>];
        AppendTo[stack, {q, Length[nodes], 0, kinds[[i]] === "saddle"}]]], {i, Length[stat]}];
  cls = Range[Length[nodes]];
  While[stack =!= {},
    item = Last[stack]; stack = Most[stack];
    dr = If[item[[4]], <|"End" -> item[[1]], "Kind" -> "saddle"|>, dcDescend[pd, XY, item[[1]], rad]];
    (* a descent that did not end within 200 steps, when every stationary point is known: it ends at a minimum of
       NSolve below its last value if a straight segment below L joins them; otherwise it is on its way to infinity
       (a descent that stays in a bounded region ends at a stationary point): an escape (the valley of
       (x y - 1)^2 + x^2 towards x -> 0, y -> infinity, along which the chi2 falls for ever) *)
    If[dr["Kind"] === "stuck" && isolated,
      cand = Select[Range[Length[nodes]], nodes[[#]]["Kind"] === "seed" && dcVal[pE, XY, nodes[[#]]["Pos"]] < dr["Value"] + tol &&
                    dcSegMax[pE, XY, dr["End"], nodes[[#]]["Pos"]] < L - tol &];
      If[cand =!= {}, cls = dcJoin[cls, item[[2]], First[cand]]; Continue[]];
      dr = Append[dr, "Kind" -> "escape"]];
    Which[
      dr["Kind"] === "escape", AppendTo[esc, {item[[2]], dr["Value"]}],
      dr["Kind"] === "saddle",
        (* away along the direction of negative curvature, on both sides, to the first minimum on that line:
           the chi2 falls on the way *)
        If[item[[3]] < 3,
          {lam, vec} = Eigensystem[N[dcHessAt[pd, XY, dr["End"]], $dcRefWP]];
          kk = First[Ordering[lam, 1]];
          (* the direction of negative curvature, of length sqrt((1 + |p|)/|lambda|) (the first minima along it lie at
             t of order 1; nothing depends on this length: dcSaddleSplit has no cutoff on t) *)
          e = dcEx[Normalize[vec[[kk]]] If[lam[[kk]] < 0, Sqrt[(1 + Abs[N[dcVal[pE, XY, dr["End"]], 30]])/Abs[lam[[kk]]]], 1]];
          t1 = dcSaddleSplit[dcLineCL[pE, XY, dr["End"], e], L, tol];
          Do[Which[
              t1[sgn] === None, AppendTo[esc, {item[[2]], Last[dcRayEnd[pE, XY, dr["End"], sgn e, rad]]}],
              NumericQ[t1[sgn]], AppendTo[stack, {hp[dr["End"] + t1[sgn] e], item[[2]], item[[3]] + 1, False}]],
            {sgn, {1, -1}}]],
      True,
        (* a minimum (or the last point of a descent that did not end): a node, joined with the start's *)
        AppendTo[nodes, <|"Pos" -> dr["End"], "Kind" -> If[dr["Kind"] === "minimum", "min", "stuck"],
                          "NS" -> item[[2]] > 1 && nodes[[item[[2]]]]["Kind"] === "seed"|>];
        AppendTo[cls, Length[nodes]];
        cls = dcJoin[cls, item[[2]], Length[nodes]];
        (* the same minimum as one found before: the nearest minimum, joined by a straight segment below L. The
           distances as numbers: Ordering sorts exact square roots canonically, not by size, and a descent that ends
           at a known minimum would be tested against another *)
        cand = Select[Range[Length[nodes] - 1], MemberQ[{"min", "stuck"}, nodes[[#]]["Kind"]] &];
        If[cand =!= {},
          cand = cand[[First[Ordering[N[Norm[(dr["End"] - nodes[[#]]["Pos"])/(1 + Abs[nodes[[#]]["Pos"]])], 30] & /@ cand, 1]]]];
          If[dcSegMax[pE, XY, dr["End"], nodes[[cand]]["Pos"]] < L - tol, cls = dcJoin[cls, cand, Length[nodes]]]]]];
  c0 = cls[[1]];
  (* every minimum found, in C0 or not, with its exact value (for "Global") *)
  allMins = {dcVal[pE, XY, #["Pos"]], #["Pos"], #["Kind"]} & /@ Select[nodes, MemberQ[{"min", "stuck"}, #["Kind"]] &];
  mins = Select[Range[Length[nodes]], cls[[#]] === c0 && MemberQ[{"min", "stuck"}, nodes[[#]]["Kind"]] &];
  vals = dcVal[pE, XY, nodes[[#]]["Pos"]] & /@ mins;
  If[asimov,
    (* Asimov data: the SM point, chi2(SM); the status of a flat direction is kept (a degenerate Hessian there) *)
    ref = P["SM"]; posR = {0., 0.}; refD = None;
    status = If[dcKind[N[dcHessAt[pd, XY, {0, 0}]]] === "degenerate", "flat direction", "ok"];
    method = "SM point (chi2 = 0 there to 1e-8)",
    (* no minimum in C0, or a path inside C0 along which the chi2 keeps decreasing below the minima found *)
    If[mins === {} || AnyTrue[esc, cls[[#[[1]]]] === c0 && #[[2]] < Min[vals] - tol &],
      Return[<|"Value" -> Missing["NoMinimum"], "Position" -> {Missing["NoMinimum"], Missing["NoMinimum"]},
               "Status" -> "no minimum", "Method" -> "local search from the SM point", "LocalMinima" -> dcN[nsMins],
               "Isolated" -> isolated, "Notes" -> {}, "OtherMinima" -> Missing["NotApplicable"], "C0Data" -> None,
               "Source" -> src, "Minima" -> allMins|>, Module]];
    (* the lowest; of equally deep ones a stationary point of NSolve, then the one nearest the SM point *)
    m = Min[vals];
    tie = Select[Range[Length[mins]], vals[[#]] <= m + 10^-12 (1 + Abs[m]) &];
    best = First[SortBy[tie, {If[nodes[[mins[[#]]]]["NS"], 0, 1] &, N[Norm[nodes[[mins[[#]]]]["Pos"]]] &}]];
    refE = vals[[best]]; ref = dcN[refE]; pos = nodes[[mins[[best]]]]["Pos"];
    (* the position in machine numbers, or with the digits it needs *)
    {posR, refD} = dcReportPos[Function[q, dcPVal[pE, XY, q]], pos, refE];
    status = Which[
      nodes[[mins[[best]]]]["Kind"] === "stuck",
        AppendTo[notes, "a descent from the SM point did not end within 200 steps; the chi2 at its last point, " <>
          dcFmt[ref] <> " at " <> dcFmt[posR] <> ", is the reference."]; "numerical",
      dcKind[dcHessAt[pd, XY, pos]] === "degenerate", "flat direction",
      !isolated,
        AppendTo[notes, "the stationary points of the chi2 in this plane are not isolated (or were not found): the " <>
          "reference is the end of the descents from the SM point (chi2 = " <> dcFmt[ref] <> " at " <> dcFmt[posR] <> ")."];
        "numerical",
      True, "ok"];
    method = If[nodes[[mins[[best]]]]["NS"], "stationary points", "local search"];
    notes = Join[notes, dcExpandedNote[P, ref, posR]]];
  (* the minima outside C0 below the reference plus Delta, lowest first; two within 1e-8 of their size are one
     (relative only: a plane whose coordinates are 1e-42 apart keeps its distinct minima) *)
  other = {dcVal[pE, XY, nodes[[#]]["Pos"]], nodes[[#]]["Pos"]} & /@
    Select[Range[Length[nodes]], cls[[#]] =!= c0 && nodes[[#]]["Kind"] === "min" &];
  other = DeleteDuplicates[SortBy[Select[other, #[[1]] < ref + delta &], First],
                           Norm[N[#1[[2]] - #2[[2]], 30]] <= 10^-8 Max[Norm[N[#1[[2]], 30]], Norm[N[#2[[2]], 30]]] &];
  other = {dcN[#[[1]]], dcReportPos[Function[q, dcPVal[pE, XY, q]], #[[2]], #[[1]]]} & /@ other;
  nPrec = Count[other, {_, {_, _Integer}}];
  other = {#[[1]], #[[2, 1]]} & /@ other;
  notes = Join[notes, dcPrecisionNote[refD, posR, nPrec]];
  <|"Value" -> ref, "Position" -> posR, "Status" -> status, "Method" -> method, "LocalMinima" -> dcN[nsMins],
    "Isolated" -> isolated, "Notes" -> notes, "OtherMinima" -> other,
    "C0Data" -> Append[cd, "C0Mins" -> Join[{nodes[[1]]["Pos"]}, nodes[[#]]["Pos"] & /@ mins]], "Source" -> src, "Minima" -> allMins|>];

(* a plane on which the chi2 depends on its j-th parameter only: the rule of the bounds on that line
   (boundsPolynomial): C0 = the interval around 0 up to the first stationary point on each side at or
   above chi2(SM) + Delta *)
dcSMRegion1D[fn_String, s_Association, P_Association, name_String, j_Integer] := Module[
  {XY = P["XY"], delta = s["RefDelta"], z = \[FormalZ], pE, src, q, cl, deg, lead, q0, thr, sp, vals, pts,
   neg, posS, sNeg, sPos, c0, pmin, zmin, zR, refD, ref, at, unb, other, nPrec, flat, sg, kk, l, asim, notes, method, val, allMins},
  {pE, src} = dcRefPoly[s, P];
  q = Expand[pE /. {XY[[3 - j]] -> 0, XY[[j]] -> z}];
  cl = CoefficientList[q, z];
  While[Length[cl] > 1 && Last[cl] == 0, cl = Most[cl]];
  deg = Length[cl] - 1; lead = Last[cl]; q0 = First[cl];
  flat = If[j === 1, {#, Missing["Flat"]} &, {Missing["Flat"], #} &];
  val = Function[w, dcHorner[cl, w[[1]]]];
  If[deg < 2,
    Return[Join[dcPolyMin[P["Poly"], XY, None], <|"Notes" -> {}, "OtherMinima" -> Missing["NotApplicable"],
      "C0Data" -> None, "Source" -> src|>], Module]];
  (* Asimov data: the reference is the SM point, chi2(SM); the barriers and the minima beyond them are
     found as on other data (with the barriers at infinity the ranges of a figure would take in the band of every
     other well below the level) *)
  asim = Abs[q0] <= 10^-8 && If[cl[[3]] == 0, cl[[2]] == 0, cl[[2]]^2/(2 Abs[cl[[3]]]) <= 10^-12];
  thr = q0 + SetPrecision[delta, Infinity];
  sp = dcEx /@ dcRealRoots[Rest[cl] Range[deg]];
  vals = dcHorner[cl, #] & /@ sp;
  pts = Transpose[{sp, vals}];
  (* every stationary point of the line, with its exact value (for "Global", which takes the lowest: chi2 is bounded below, so
     that one is a minimum) *)
  allMins = {#[[2]], If[j === 1, {#[[1]], 0}, {0, #[[1]]}], "min"} & /@ pts;
  (* per side, nearest 0 first: the stationary points before the first one at or above the threshold, and
     its position (as boundsPolynomial) *)
  {{neg, sNeg}, {posS, sPos}} = Table[
    l = SortBy[Select[pts, sg #[[1]] > 0 &], Abs[First[#]] &];
    kk = LengthWhile[l, #[[2]] < thr &];
    {Take[l, kk], If[kk < Length[l], l[[kk + 1, 1]], sg Infinity]}, {sg, {-1, 1}}];
  (* a side without a barrier on which the polynomial falls for ever *)
  unb = (sNeg === -Infinity && (OddQ[deg] && lead > 0 || EvenQ[deg] && lead < 0)) || (sPos === Infinity && lead < 0);
  c0 = Join[neg, Select[pts, #[[1]] == 0 &], posS];
  If[!asim && (unb || c0 === {}),
    Return[<|"Value" -> Missing["NoMinimum"], "Position" -> {Missing["NoMinimum"], Missing["NoMinimum"]},
             "Status" -> "no minimum", "Method" -> "stationary points on a line", "LocalMinima" -> {}, "Isolated" -> False,
             "Notes" -> {}, "OtherMinima" -> Missing["NotApplicable"], "C0Data" -> None, "Source" -> src, "Minima" -> allMins|>, Module]];
  If[asim,
    pmin = q0; ref = P["SM"]; zR = 0.; refD = None; notes = {}; method = "SM point (chi2 = 0 there to 1e-8)",
    pmin = Min[c0[[All, 2]]];
    zmin = First[SortBy[Select[c0, #[[2]] <= pmin + 10^-12 (1 + Abs[pmin]) &][[All, 1]], Abs]];
    ref = dcN[pmin];
    (* the position in machine numbers, or with the digits it needs *)
    {zR, refD} = dcReportPos[val, {zmin}, pmin]; zR = First[zR];
    at = If[j === 1, {zR, 0}, {0, zR}];
    notes = dcExpandedNote[P, ref, at]; method = "stationary points on a line"];
  (* the minima outside C0 below the reference plus Delta *)
  other = Select[pts, !(sNeg < #[[1]] < sPos) && dcHorner[Rest[Rest[cl]] Range[2, deg] Range[1, deg - 1], #[[1]]] > 0 &&
                      #[[2]] < pmin + SetPrecision[delta, Infinity] &];
  other = {dcN[#[[2]]], dcReportPos[val, {#[[1]]}, #[[2]]]} & /@ SortBy[other, #[[2]] &];
  nPrec = Count[other, {_, {_, _Integer}}];
  other = {#[[1]], flat[First[#[[2, 1]]]]} & /@ other;
  notes = Join[notes, dcPrecisionNote[refD, flat[zR], nPrec]];
  <|"Value" -> ref, "Position" -> flat[zR], "Status" -> "flat direction", "Method" -> method,
    "LocalMinima" -> {}, "Isolated" -> False, "Notes" -> notes, "OtherMinima" -> other,
    "C0Data" -> <|"Dim" -> 1, "J" -> j, "Q" -> q, "Barriers" -> {sNeg, sPos}|>, "Source" -> src, "Minima" -> allMins|>];

(* does a curve of stationary points of the exact polynomial p pass through pt (one observable: chi2 = 0 along a curve)? The two
   derivatives then have a common factor that vanishes at pt; the second derivatives there do not show it when the curve
   runs along an axis *)
dcStationaryCurveQ[p_, XY_List, pt_List] := Module[{f = PolynomialGCD[D[p, XY[[1]]], D[p, XY[[2]]]], v = dcEx[pt], big},
  If[FreeQ[f, XY[[1]]] && FreeQ[f, XY[[2]]], Return[False, Module]];
  big = FromCoefficientRules[#[[1]] -> Abs[#[[2]]] & /@ CoefficientRules[f, XY], XY];
  Abs[dcPVal[f, XY, v]] <= 10^-13 dcPVal[big, XY, Abs[v]]];

(* the global minimum of a plane of coefficients whose chi2 is a polynomial of degree 3 or more ("Region" -> "Global"): the
   lowest exact value of all minima that the analysis of the SM side finds (dcSMRegion, "Minima": in C0 and outside it, from
   the exact polynomial of the stored arrays, which holds far out along directions that the data hardly constrain, where the
   polynomial in machine numbers can lie below every true value or hide a deeper minimum). It counts only when the exact
   minimum on the sides of a box a thousand times larger than all of them is not lower, else "no minimum". Of equally deep ones
   the SM point (on Asimov data chi2 = 0 there exactly), else the one nearest to it. r, the result of dcPolyMin in machine
   numbers, is used only when the line has no polynomial of its own (dcSMRegion1D, degree below 2) *)
dcGlobalMin[fn_String, s_Association, P_Association, name_String, r_Association] := Module[
  {XY = P["XY"], two = And @@ P["Depends"], j, g, none, all, m, tol, best, pE, pd, val, v0, ref, pos, digits, far, big, sideMin, low, notes, flat, status},
  none = <|"Value" -> Missing["NoMinimum"], "Position" -> {Missing["NoMinimum"], Missing["NoMinimum"]}, "Status" -> "no minimum",
           "Method" -> "stationary points", "LocalMinima" -> {}, "Isolated" -> False|>;
  g = dcSMRegion[fn, s, P, name];
  If[!KeyExistsQ[g, "Minima"], Return[r, Module]];
  all = g["Minima"];
  If[all === {}, Return[none, Module]];
  pE = First[dcRefPoly[s, P]]; val = Function[p, dcPVal[pE, XY, p]];
  m = Min[all[[All, 1]]];
  (* equal: to the rounding of the exact analysis, far below that of machine numbers *)
  tol = 10^-30 (1 + Abs[m]);
  best = First[SortBy[Select[all, #[[1]] <= m + tol &], N[Norm[#[[2]]], 30] &]];
  (* the exact minimum of the polynomial on the sides of the box (the coefficients c of a side, lowest power first) *)
  far = Append[all[[All, 2]], {0, 0}];
  big = 10^3 Max[1, Ceiling[Max[Abs[#]]]] & /@ Transpose[far];
  sideMin[c_List, b_] := Min[dcHorner[c, #] & /@
    Join[{-b, b}, If[Length[c] > 2, dcEx /@ Select[dcRealRoots[Rest[c] Range[Length[c] - 1]], -b < # < b &], {}]]];
  low = Min[Join[
    sideMin[CoefficientList[pE /. XY[[1]] -> #, XY[[2]]], big[[2]]] & /@ {-big[[1]], big[[1]]},
    sideMin[CoefficientList[pE /. XY[[2]] -> #, XY[[1]]], big[[1]]] & /@ {-big[[2]], big[[2]]}]];
  If[low < m - 10^-9 (1 + Abs[m]), Return[none, Module]];
  (* the SM point when it is as low (Asimov data), else the position in machine numbers or with the digits it needs *)
  v0 = val[{0, 0}];
  If[v0 <= m + tol,
    best = {v0, {0, 0}, "min"}; ref = P["SM"]; {pos, digits} = {{0., 0.}, None},
    ref = dcN[best[[1]]]; {pos, digits} = dcReportPos[val, best[[2]], best[[1]]]];
  notes = dcExpandedNote[P, ref, pos];
  If[fn === "DeltaChi2Plot" && s["Ranges"] === None && notes =!= {},
    Print["ERROR: ", fn, " -- ", name, ": the global minimum (chi2 = ", dcFmt[ref], " at ", dcFmt[pos],
          ") lies where the polynomial of the plane in machine numbers is not reliable (the data do not constrain a direction ",
          "of this plane), so the ranges of a figure cannot be chosen: give the ranges of the two parameters."];
    Abort[]];
  pd = {pE, 0, 0, D[pE, {XY[[1]], 2}], D[pE, XY[[1]], XY[[2]]], D[pE, {XY[[2]], 2}]};
  status = Which[!two || dcKind[dcHessAt[pd, XY, best[[2]]]] === "degenerate" || dcStationaryCurveQ[pE, XY, best[[2]]], "flat direction",
    best[[3]] === "stuck", "numerical", True, "ok"];
  (* one coefficient only: no position along the other *)
  j = If[P["Depends"][[1]], 1, 2];
  flat = If[two, pos, ReplacePart[pos, 3 - j -> Missing["Flat"]]];
  Scan[Print["NOTE: ", fn, " -- ", name, ": ", #] &, Join[notes, dcPrecisionNote[digits, flat, 0]]];
  <|"Value" -> ref, "Position" -> flat, "Status" -> status, "Method" -> If[two, "stationary points", "stationary points on a line"],
    "LocalMinima" -> g["LocalMinima"], "Isolated" -> g["Isolated"]|>];

(* the tolerance within which two candidate minima of chi2 count as equal: 1e-9 (1 + |value|) up to |value| = 1e4
   (every chi2 of the registry); above it 1e-5 plus 1e-12 of the value, far above its rounding (with a large common
   offset of the chi2, e.g. 1e12, the first form would be as coarse as 1000, and a better point 9 below would not be
   taken) *)
dcTieTol[v_?NumericQ] := Min[10.^-9 (1 + Abs[v]), 10.^-5 + 10.^-12 Abs[v]];

(* the global minimum (dcPolyMin) is also the reference on the SM side: the same value to
   1e-9 (1 + |value|), and its position in C0 (2D: a straight segment below the level to the SM-side
   minimum or to one of the (at most five nearest) minima of C0; 1D: between the barriers; on Asimov data
   the same number). A position that is not a number (a flat valley) is not tested *)
dcSameRef[r0_Association, g_Association] := Module[{cd = r0["C0Data"], pg = g["Position"], v = r0["Value"], qs},
  NumericQ[g["Value"]] && NumericQ[v] && Abs[g["Value"] - v] <= dcTieTol[v] && AssociationQ[cd] &&
  (* on Asimov data only the same number: the reference is chi2(SM) exactly *)
  (!StringQ[r0["Method"]] || !StringStartsQ[r0["Method"], "SM point"] || g["Value"] === v) &&
  If[cd["Dim"] === 2,
    !VectorQ[pg, NumericQ] ||
      (qs = Join[If[VectorQ[r0["Position"], NumericQ], {r0["Position"]}, {}],
                 Take[SortBy[N[Lookup[cd, "C0Mins", {}]], Norm[# - pg] &], UpTo[5]]];
       AnyTrue[qs, dcSegMax[cd["PD"][[1]], cd["XY"], pg, #] < cd["L"] - cd["Tol"] &]),
    !NumericQ[pg[[cd["J"]]]] || cd["Barriers"][[1]] < pg[[cd["J"]]] < cd["Barriers"][[2]]]];

(* the bounding box, as dcBBox, of the allowed patches that lie in C0 (Region -> "SM"), at the level
   ref + lmax: the extreme points of the level curve of the polynomial of the analysis, kept when a
   descent from them ends at a minimum joined to C0 by a segment below L *)
dcBBoxSM[cd_Association, ref_, lmax_] := Module[{z = \[FormalZ], lev, sols, r, pd, XY, d, keep, ext, dr, v, w, k},
  lev = SetPrecision[ref, Infinity] + SetPrecision[lmax, Infinity];
  If[cd["Dim"] === 1,
    sols = Quiet[NSolve[cd["Q"] - lev == 0, z, Reals, WorkingPrecision -> 60]];
    r = If[MatchQ[sols, {{_Rule} ..}], Select[z /. sols, cd["Barriers"][[1]] < # < cd["Barriers"][[2]] &], {}];
    r = If[Length[r] >= 2, N[{Min[r], Max[r]}], None];
    Return[If[cd["J"] === 1, {r, None}, {None, r}], Module]];
  pd = cd["PD"]; XY = cd["XY"];
  d = pd[[1]] - lev;
  Table[
    {v, w} = If[k === 1, XY, Reverse[XY]];
    sols = Quiet[NSolve[{d == 0, D[d, w] == 0}, {v, w}, WorkingPrecision -> 200]];
    ext = If[MatchQ[sols, {{_Rule, _Rule} ..}], dcEx[Re[#]] & /@ Select[XY /. sols, AllTrue[#, dcNearReal] &], {}];
    keep = Select[ext, Function[pt,
      dr = dcDescend[pd, XY, pt, Lookup[cd, "Radius", 10^25]];
      MemberQ[{"minimum", "stuck"}, dr["Kind"]] &&
      With[{c = First[SortBy[cd["C0Mins"], N[Norm[(dr["End"] - #)/(1 + Abs[#])]] &]]},
        dcSegMax[pd[[1]], XY, dr["End"], c] < cd["L"] - cd["Tol"]]]];
    If[Length[keep] >= 2, N[{Min[keep[[All, k]]], Max[keep[[All, k]]]}], None],
    {k, 2}]];

(* ---------- arguments ---------- *)

dcRangeQ[r_] := MatchQ[r, {_, _?accessorRealQ, _?accessorRealQ}] && r[[2]] < r[[3]];
dcPairQ[r_] := MatchQ[r, {_, _}] && FreeQ[r, _Rule | _RuleDelayed, {1}] && NoneTrue[r, boundsLikQ] &&
               NoneTrue[r, NumericQ];

dcSpecQ[x_] := ListQ[x] && x =!= {} && FreeQ[x, _Rule | _RuleDelayed, {1}] && !AllTrue[x, boundsLikQ];

dcHint[v_, known_List] := absentHint[v, known];

(* "Region" and the largest level ("DeltaChi2"), checked: <|"RefRule", "RefDelta"|>. Checked after the
   other arguments (the order of the ERRORs of before); on a plane where "Region" has no effect (models,
   a chi2 that is not a polynomial, a given "Minimum" or "MinimumRegion") it is still checked. *)
dcRefOptions[fn_String, o_Association] := Module[{rr = o["Region"], lv = o["DeltaChi2"]},
  If[!optionIsQ[rr, {"SM", "Global"}],
    Print["ERROR: ", fn, " -- \"Region\" must be \"SM\" or \"Global\"; got ", ToString[rr, InputForm], "."];
    Abort[]];
  lv = If[ListQ[lv], lv, {lv}];
  If[lv === {} || !AllTrue[lv, accessorRealQ[#] && N[#] > 0 &],
    Print["ERROR: ", fn, " -- \"DeltaChi2\" must be a positive real number or a list of them; got ",
          ToString[o["DeltaChi2"], InputForm], "."];
    Abort[]];
  <|"RefRule" -> rr, "RefDelta" -> Max[Re[N[lv]]]|>];

(* the checked arguments common to DeltaChi2 and DeltaChi2Plot *)
dcSetup[fn_String, liksIn_List, vars_List, ranges_, o_Association] := Module[
  {liks, arrs, names, fixed, fkeys, known, model, mlhs, mrhs, mode, bad, mid, vals, minOpt, region,
   regSpec, one, fa, fb, i, prof},
  liks = Replace[liksIn, LikelihoodObject[a_Association] :> a, {1}];
  (* a model likelihood: a plane of its parameters (dcSetupModel) *)
  If[AnyTrue[liks, modelLikQ],
    Return[With[{sm = dcSetupModel[fn, liks, vars, ranges, o]}, Join[sm, dcRefOptions[fn, o]]], Module]];
  (* a likelihood with a symbolic high scale: at the value "Fixed" gives
     it, unless the scale is a parameter of the plane (then it stays as it
     is: its chi2 in the plane is a function, not a polynomial) *)
  liks = If[scaleLikQ[#] && !MemberQ[vars, #["Arrays"]["ScaleSymbol"]], scalePrep[fn, #, o["Fixed"]], #] & /@ liks;
  arrs = If[scaleLikQ[#], <|"Variables" -> #["Arrays"]["Variables"]|>, accessorArrays[fn, #]] & /@ liks;
  names = MapIndexed[ToString[Lookup[#1, "Name", "likelihood " <> ToString[First[#2]]]] &, liks];
  known = DeleteDuplicates[Join @@ MapThread[
    Union[#1["Variables"], Replace[Lookup[#2, "Variables", {}], Except[_List] -> {}]] &, {arrs, liks}]];
  (* "Fixed" *)
  fixed = Which[
    AssociationQ[o["Fixed"]], Normal[o["Fixed"]],
    ListQ[o["Fixed"]] && AllTrue[o["Fixed"], MatchQ[#, _Rule | _RuleDelayed] &], o["Fixed"],
    True,
      Print["ERROR: ", fn, " -- \"Fixed\" must be a list of rules variable -> real number; got ",
            ToString[Short[InputForm[o["Fixed"]], 3]], "."];
      Abort[]];
  bad = Select[fixed, !accessorRealQ[#[[2]]] &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- the values of \"Fixed\" must be real numbers; got ", ToString[bad, InputForm], "."];
    Abort[]];
  fixed = (#[[1]] -> Re[N[#[[2]]]]) & /@ fixed;
  fkeys = First /@ fixed;
  bad = Select[fkeys, !MemberQ[known, #] &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- \"Fixed\" names what is not a variable of ",
          If[Length[liks] === 1, "this likelihood", "any of these likelihoods"], ": ",
          StringRiffle[(ToString[#, InputForm] <> dcHint[#, known]) & /@ bad, ", "], "."];
    Abort[]];
  If[!DuplicateFreeQ[fkeys],
    Print["ERROR: ", fn, " -- a variable is twice in \"Fixed\"."]; Abort[]];
  If[!DuplicateFreeQ[vars],
    Print["ERROR: ", fn, " -- the two parameters of the plane must differ; got ", ToString[vars, InputForm], "."];
    Abort[]];
  (* "Model" *)
  model = Which[
    o["Model"] === None, None,
    AssociationQ[o["Model"]], Normal[o["Model"]],
    ListQ[o["Model"]] && o["Model"] =!= {} && AllTrue[o["Model"], MatchQ[#, _Rule | _RuleDelayed] &], o["Model"],
    True,
      Print["ERROR: ", fn, " -- \"Model\" must be None or a list of rules coefficient -> expression in the ",
            "two parameters; got ", ToString[Short[InputForm[o["Model"]], 3]], "."];
      Abort[]];
  If[model === None,
    mode = "coefficients";
    bad = Select[vars, !MemberQ[known, #] &];
    If[bad =!= {},
      Print["ERROR: ", fn, " -- not variables of ",
            If[Length[liks] === 1, "this likelihood", "any of these likelihoods"], ": ",
            StringRiffle[(ToString[#, InputForm] <> dcHint[#, known]) & /@ bad, ", "],
            ". For a plane of model parameters give \"Model\" -> {coefficient -> expression, ...}."];
      Abort[]];
    If[Intersection[vars, fkeys] =!= {},
      Print["ERROR: ", fn, " -- both a parameter of the plane and in \"Fixed\": ",
            ToString[Intersection[vars, fkeys], InputForm], "."];
      Abort[]];
    mlhs = {}; mrhs = {},
    mode = "model";
    mlhs = First /@ model; mrhs = Last /@ model;
    If[!AllTrue[vars, Head[#] === Symbol &] || Intersection[vars, known] =!= {},
      Print["ERROR: ", fn, " -- with \"Model\", the two parameters of the plane must be symbols that are not ",
            "variables of the likelihoods; got ", ToString[vars, InputForm], "."];
      Abort[]];
    If[ranges === None,
      Print["ERROR: ", fn, " -- with \"Model\", give the range of each parameter: ", fn,
            "[lik, {", ToString[vars[[1]]], ", min, max}, {", ToString[vars[[2]]], ", min, max}, \"Model\" -> ...]."];
      Abort[]];
    bad = Select[mlhs, !MemberQ[known, #] &];
    If[bad =!= {},
      Print["ERROR: ", fn, " -- \"Model\" gives what is not a variable of ",
            If[Length[liks] === 1, "this likelihood", "any of these likelihoods"], ": ",
            StringRiffle[(ToString[#, InputForm] <> dcHint[#, known]) & /@ bad, ", "], "."];
      Abort[]];
    If[!DuplicateFreeQ[mlhs] || Intersection[mlhs, fkeys] =!= {},
      Print["ERROR: ", fn, " -- a coefficient is given twice in \"Model\", or in \"Model\" and in \"Fixed\": ",
            ToString[Join[Select[Tally[mlhs], #[[2]] > 1 &][[All, 1]], Intersection[mlhs, fkeys]], InputForm], "."];
      Abort[]];
    (* the right-hand sides must be numbers once the two parameters are.
       Tried at 25 points of the ranges: a map may have a pole, or not
       be real, in part of them. *)
    vals = Table[Quiet[mrhs /. Thread[vars -> N[{ranges[[1, 1]] + fa (ranges[[1, 2]] - ranges[[1, 1]]),
                                                 ranges[[2, 1]] + fb (ranges[[2, 2]] - ranges[[2, 1]])}]]],
                 {fa, {0.137, 0.318, 0.526, 0.742, 0.909}}, {fb, {0.113, 0.291, 0.537, 0.763, 0.921}}];
    bad = Pick[model, Table[AnyTrue[Flatten[vals[[All, All, i]]], NumericQ], {i, Length[model]}], False];
    If[bad =!= {},
      Print["ERROR: ", fn, " -- the right-hand sides of \"Model\" must be numbers once ", ToString[vars, InputForm],
            " are; not so for ", ToString[Short[InputForm[bad], 3]], "."];
      Abort[]]];
  (* "Minimum" *)
  minOpt = o["Minimum"];
  If[!(minOpt === Automatic || minOpt === "SM" || accessorRealQ[minOpt]),
    Print["ERROR: ", fn, " -- \"Minimum\" must be Automatic, \"SM\" or a real number; got ",
          ToString[minOpt, InputForm], "."];
    Abort[]];
  (* "MinimumRegion": {{a, b}, {c, d}} in the order of the parameters,
     or {{v, a, b}, {w, c, d}} *)
  regSpec = o["MinimumRegion"];
  one[r_] := MatchQ[r, {_?accessorRealQ, _?accessorRealQ}] && r[[1]] < r[[2]];
  region = Which[
    regSpec === Automatic, If[mode === "model", N[ranges], None],
    MatchQ[regSpec, {_?one, _?one}], N[regSpec],
    MatchQ[regSpec, {_?dcRangeQ, _?dcRangeQ}] && Sort[First /@ regSpec] === Sort[vars],
      N[Rest[First[Select[regSpec, Function[r, First[r] === #]]]] & /@ vars],
    True,
      Print["ERROR: ", fn, " -- \"MinimumRegion\" must be Automatic, {{min, max}, {min, max}} in the order of ",
            "the two parameters, or {{", ToString[vars[[1]], InputForm], ", min, max}, {",
            ToString[vars[[2]], InputForm], ", min, max}}; got ", ToString[regSpec, InputForm], "."];
      Abort[]];
  If[!BooleanQ[o["Combine"]],
    Print["ERROR: ", fn, " -- \"Combine\" must be True or False; got ", ToString[o["Combine"], InputForm], "."];
    Abort[]];
  (* "Combine" sums the chi2: the checks of MergeLikelihoods *)
  If[o["Combine"], likCombinationChecks[fn <> " with \"Combine\" -> True", liks]];
  (* "Profile" *)
  prof = dcProfileResolve[fn, liks, Lookup[o, "Profile", None],
    ConstantArray[Join[vars, mlhs], Length[liks]],
    Table[Select[fixed, MemberQ[arrs[[i]]["Variables"], #[[1]]] &], {i, Length[liks]}], o["Combine"]];
  If[AnyTrue[prof, # =!= {} &] && AnyTrue[liks, scaleLikQ[#] && MemberQ[vars, #["Arrays"]["ScaleSymbol"]] &],
    Print["ERROR: ", fn, " -- \"Profile\" in a plane of the symbolic high scale is not available in this version."];
    Abort[]];
  Join[<|"Liks" -> liks, "Arrays" -> arrs, "Names" -> names, "Vars" -> vars, "Ranges" -> ranges, "Fixed" -> fixed,
    "Mode" -> mode, "ModelLHS" -> mlhs, "ModelRHS" -> mrhs, "Minimum" -> minOpt, "Region" -> region,
    "Combine" -> o["Combine"], "Profile" -> prof,
    (* which parameter of the plane is the symbolic high scale of a likelihood *)
    "ScaleVars" -> Map[Function[v, AnyTrue[liks, scaleLikQ[#] && #["Arrays"]["ScaleSymbol"] === v &]], vars]|>,
    dcRefOptions[fn, o]]];

(* ---------- the chi2 in the plane ---------- *)

(* a number, or Infinity where the chi2 is not a real number *)
dcSafe[f_, args_List] := Block[{Print},
  CheckAbort[With[{v = Quiet[f @@ args]}, If[accessorRealQ[v], Re[N[v]], Infinity]], Infinity]];

(* the chi2 of the likelihoods idx (summed) in the plane:
   <|"Kind" ("polynomial" | "numerical" | "model"), "Poly", "XY", "Fun"
   (a function of two numbers), "SM" (its value with every coefficient
   of the plane or of the model at 0), "Depends", "Expr"|> *)
(* The two variables of the plane polynomial are the symbols dcPlaneX and
   dcPlaneY, the same in every call: symbols made by Module stayed behind
   after each call (they are kept by what the system remembers of
   polynomial solving), and formal symbols such as \[FormalX] can occur in
   a user's model expression as iterators. *)
(* "Profile" over SM inputs that are integrated out already: an ERROR *)
smInputsProfileCheck[fn_String, lik_Association, spec_] := Module[{items = Flatten[{spec}]},
  smInputsGoneCheck[fn, lik, items];
  If[MemberQ[items, "SMInputs"] && smInputStamp[Lookup[lik, "Options", <||>]] =!= None &&
      !IntersectingQ[lik["Variables"], profileSMInputs[]],
    Print["ERROR: ", fn, " -- \"Profile\" with \"SMInputs\": the SM inputs of the likelihood ", ToString[lik["Name"], InputForm],
          " are integrated out already (it was built with \"SMInputPriors\"). Leave \"SMInputs\" out for it."];
    Abort[]]];
(* ---------- "Profile" in a plane ----------
   dcProfileSpecs: one spec for every likelihood (None, "SMInputs" or a list of variables), or one per likelihood (a
   list of the length of the likelihoods whose elements are None, "SMInputs" or lists). dcProfileResolve: the
   profiled variables of each likelihood (a variable it does not have is left out; one that no likelihood has is an
   ERROR); with "Combine" -> True the same spec for all. *)
dcProfileSpecs[fn_String, spec_, n_Integer] := Which[
  spec === None, ConstantArray[None, n],
  ListQ[spec] && AnyTrue[spec, # === None || ListQ[#] &],
    If[Length[spec] =!= n,
      Print["ERROR: ", fn, " -- \"Profile\" with one entry per likelihood needs ", n, " entries (None, \"SMInputs\" or a ",
            "list of variables each); got ", Length[spec], "."];
      Abort[]];
    spec,
  True, ConstantArray[spec, n]];
dcProfileResolve[fn_String, liks_List, spec_, listed_List, fixedOf_List, combine_] := Module[
  {n = Length[liks], specs, ps, named, missing, k},
  specs = dcProfileSpecs[fn, spec, n];
  If[TrueQ[combine] && Length[DeleteDuplicates[specs]] > 1 && AnyTrue[specs, # =!= None &],
    Print["ERROR: ", fn, " -- \"Combine\" -> True with \"Profile\": the combination is profiled once, over the ",
          "variables profiled in its likelihoods; give one \"Profile\" for all of them."];
    Abort[]];
  (* SM inputs named for a likelihood that has them integrated out: an ERROR in an entry of its own; in one spec for all
     only when no likelihood has them as variables *)
  If[(ListQ[spec] && AnyTrue[spec, # === None || ListQ[#] &]) || NoneTrue[liks, IntersectingQ[#["Variables"], profileSMInputs[]] &],
    Do[smInputsProfileCheck[fn, liks[[k]], specs[[k]]], {k, n}]];
  ps = Table[profileResolve[fn, liks[[k]], specs[[k]], listed[[k]], fixedOf[[k]], True], {k, n}];
  named = DeleteDuplicates[Flatten[Cases[specs, l_List :> DeleteCases[l, "SMInputs"]]]];
  missing = Select[named, Function[v, NoneTrue[liks, MemberQ[#["Variables"], v] &]]];
  If[missing =!= {},
    Print["ERROR: ", fn, " -- profiled variable(s) that no likelihood of the plane has: ",
          StringRiffle[ToString[#, InputForm] & /@ missing, ", "], "."];
    Abort[]];
  Do[If[MemberQ[Flatten[{specs[[k]]}], "SMInputs"] && ps[[k]] === {} &&
        Intersection[profileSMInputs[], liks[[k]]["Variables"]] === {} && named === {} && AllTrue[ps, # === {} &],
      Print["ERROR: ", fn, " -- \"Profile\" -> \"SMInputs\": no likelihood of the plane has an SM input shift (build ",
            "them with \"ParametricSM\" -> \"Linear\")."];
      Abort[]], {k, n}];
  ps];

(* the plane of the likelihoods idx with profiled variables: a group (profileGroupData) for the numbers, and the
   polynomial, the slices or the expression profiled with the same F^-1 *)
dcPlaneProfiled[fn_String, s_Association, idx_List] := Module[
  {X = dcPlaneX, Y = dcPlaneY, vars = s["Vars"], mode = s["Mode"], parts, xmaps, per, gd, g, psU, finv, fun, sm, expr,
   kind = "numerical", poly = None, pe, ill, dep, extra = {}, sub, rhsAll, k, j},
  sub = Thread[vars -> {X, Y}];
  per = Table[Switch[mode,
      "coefficients", Module[{av = s["Arrays"][[k]]["Variables"], pres},
        pres = Select[vars, MemberQ[av, #] &];
        <|"Lik" -> s["Liks"][[k]], "Listed" -> pres, "Fixed" -> Select[s["Fixed"], MemberQ[av, #[[1]]] &],
          "PS" -> s["Profile"][[k]], "XMap" -> Flatten[Position[vars, Alternatives @@ pres, {1}, Heads -> False]]|>],
      "model", Module[{av = s["Arrays"][[k]]["Variables"], pos, body},
        pos = Flatten[Position[s["ModelLHS"], _?(MemberQ[av, #] &), {1}, Heads -> False]];
        body = s["ModelRHS"][[pos]] /. sub;
        <|"Lik" -> s["Liks"][[k]], "Listed" -> s["ModelLHS"][[pos]], "Pos" -> pos,
          "Fixed" -> Select[s["Fixed"], MemberQ[av, #[[1]]] &], "PS" -> s["Profile"][[k]],
          "XMap" -> With[{b = body, xx = X, yy = Y}, Function[{x, y}, Quiet[N[b /. {xx -> x, yy -> y}]]]]|>],
      "modellik", <|"Lik" -> s["Liks"][[k]], "Listed" -> vars, "Fixed" -> s["FixedOf"][[k]], "PS" -> s["Profile"][[k]],
                    "XMap" -> All|>], {k, idx}];
  gd = profileGroupData[fn, {#["Lik"], #["Listed"], #["Fixed"], #["PS"]} & /@ per, #["XMap"] & /@ per, 2, 0, False];
  g = MaeliFunction[gd];
  psU = Uncompress[gd["ProfileGroup"]["PComp"]]; finv = gd["ProfileGroup"]["Finv"];
  (* the expressions c0 - b.F^-1.b/4 of slices formed in machine numbers keep their digits only when the profiled
     response is well conditioned; else the planes of models take the numerical route (the numbers come from the
     stable solve) *)
  ill = gd["ProfileGroup"]["MinSV"] < $profileSliceMinSV;
  fun = If[mode === "model",
    (* one domain for every likelihood of the plane, as without "Profile" (dcPlane) and in the search (dcModelMin): a
       point at which a right-hand side of the model is not real is outside for each of them (with only its own rules
       evaluated, a part would show a Delta chi2 below 0 at a point that the search excludes) *)
    With[{gg = g, rf = With[{body = s["ModelRHS"] /. sub, xx = X, yy = Y}, Function[{x, y}, Quiet[N[body /. {xx -> x, yy -> y}]]]]},
      Function[{x, y}, If[VectorQ[rf[x, y], accessorRealQ], dcSafe[gg, {x, y}], Infinity]]],
    With[{gg = g}, Function[{x, y}, dcSafe[gg, {x, y}]]]];
  Switch[mode,
    "coefficients",
      (* the polynomial from the arrays with $dcRefWP digits, the profiled variables eliminated exactly; else the
         numbers of the stable solve *)
      pe = dcPlane40TotalProfiled[s, idx, {X, Y}, $dcRefWP];
      If[pe =!= None,
        kind = "polynomial";
        poly = SetPrecision[pe, MachinePrecision];
        fun = With[{c = Compile @@ {{{X, _Real}, {Y, _Real}}, HornerForm[poly + 0. X, {X, Y}]}}, Function[{x, y}, c[x, y]]];
        sm = poly /. {X -> 0, Y -> 0};
        expr = poly /. Thread[{X, Y} -> vars];
        dep = {!FreeQ[poly, X], !FreeQ[poly, Y]};
        extra = {"PolyExact" -> SetPrecision[pe, Infinity]},
        sm = fun[0., 0.];
        expr = g @@ vars;      (* unevaluated until the coefficients are numbers *)
        dep = {AnyTrue[per, MemberQ[#["Listed"], vars[[1]]] &], AnyTrue[per, MemberQ[#["Listed"], vars[[2]]] &]}],
    "model",
      kind = "model";
      (* every listed coefficient at 0 (a group of no variable) *)
      sm = dcSafe[MaeliFunction[profileGroupData[fn, {#["Lik"], #["Listed"], #["Fixed"], #["PS"]} & /@ per,
             (With[{n = Length[#["Listed"]]}, Function[Null, ConstantArray[0., n]]] &) /@ per, 0, 0, False]], {}];
      expr = If[ill, g @@ vars,
        profileExpr[Total[Chi2Slice[#["Lik"], Join[Thread[#["Listed"] -> s["ModelRHS"][[#["Pos"]]]], #["PS"], #["Fixed"]]] & /@ per],
                    psU, finv]];
      (* c0 - b.F^-1.b/4 is formed in machine numbers: where c0 and b.F^-1.b/4 nearly cancel (a profiled variable tied
         to the parameters by a far narrower constraint than its own prior) it loses its digits, and with them the
         parameters, while the response itself is well conditioned (a false flat plane, Delta chi2 below 0 at the true
         minimum). Checked against the stable solve at five points inside the
         rectangle (dcProfileExprOKQ); where they differ, the route of an ill-conditioned response *)
      If[!ill && !dcProfileExprOKQ[expr, vars, fun, s["Ranges"]], ill = True; expr = g @@ vars];
      dep = MapThread[Function[{v, d}, d && (ill || dcSliceHasQ[expr, v])], {vars,
              {AnyTrue[per, !FreeQ[s["ModelRHS"][[#["Pos"]]], vars[[1]]] &], AnyTrue[per, !FreeQ[s["ModelRHS"][[#["Pos"]]], vars[[2]]] &]}}];
      extra = {"Per" -> (<|"Lik" -> #["Lik"], "Pos" -> #["Pos"], "Fixed" -> #["Fixed"], "PS" -> #["PS"]|> & /@ per),
               "ProfileIll" -> ill},
    "modellik",
      kind = "sampled";
      sm = dcModelSMChi2Profiled[fn, per, vars, psU, finv];
      expr = g @@ vars;      (* unevaluated until the parameters are numbers *)
      dep = Map[Function[p, Module[{ma = p["Lik"]["Arrays"], rhs, scale, pass, prs, d, sl},
          rhs = (Last /@ ma["ModelRules"])[[DeleteDuplicates[ma["XRule"]]]];
          scale = Lookup[ma, "Scale", None];
          pass = modelUnderVars[ma["Under"]][[ma["PCols"]]];
          prs = priorAllVars[First /@ ma["Priors"]];
          (* a parameter in no rule, scale or prior does not enter. The slice has the profiled variables at 0: that it is
             free of v shows that the profiled chi2 is free of v only when every whitened residual is a polynomial in v (a
             sum of squares of real polynomials that does not depend on v has no term that does); with a rule or a scale
             that is not a polynomial in v, or a remainder underneath, the slice is no evidence and v counts as entering
             (8 Sqrt[1 - s] - p gives a constant slice and a profiled chi2 32 + 32 s). Otherwise the slice decides: from
             numbers where they show the dependence (dcModelDependsQ), as for the plane without "Profile"; the symbolic
             slice of both parameters only where they do not (forming it can take minutes for a model with about 200
             rules) *)
          d = MapThread[Function[{v, j}, Which[
              FreeQ[rhs, v] && (scale === None || FreeQ[scale, v]) && !MemberQ[pass, v] && !MemberQ[prs, v], False,
              p["PS"] =!= {} && !dcProfileSliceTrustQ[ma, rhs, v], True,
              True, dcModelDependsQ[p["Lik"], vars, p["Fixed"], s["Ranges"], j]]], {vars, {1, 2}}];
          If[MemberQ[d, Indeterminate],
            sl = Block[{Print}, CheckAbort[Quiet[Check[Chi2Slice[p["Lik"], Join[vars, p["Fixed"]]], $Failed]], $Failed]];
            d = MapThread[If[#1 === Indeterminate, sl === $Failed || dcSliceHasQ[sl, #2], #1] &, {d, vars}]];
          d]], per];
      dep = {AnyTrue[dep, First], AnyTrue[dep, Last]};
      extra = Module[{gi, rhsOK},
        rhsOK = Map[Function[v, AllTrue[per, Function[p, With[{ma = p["Lik"]["Arrays"]},
            AllTrue[Last /@ ma["ModelRules"], PolynomialQ[#, v] &] && (Lookup[ma, "Scale", None] === None ||
              FreeQ[ma["Scale"], v])]]]], vars];
        gi = Which[MemberQ[{"Numerical", "NumericalNoGradient"}, $dcRoute] || ill, None, rhsOK[[2]], 2, rhsOK[[1]], 1, True, None];
        {"Exact" -> gi, "ModelQ" -> True,
         (* the line of the profiled chi2: that of the plane without "Profile" (from numbers, the profiled variables at 0)
            minus |U^T w|^2. With the profiled variables as symbols the line could not be formed from numbers: a plane of
            187 rules on real data took over a minute and 10 GB *)
         "SliceAt" -> If[gi === None, None,
           With[{pp = {#["Lik"], #["Fixed"]} & /@ per, vS = vars[[3 - gi]], vE = vars[[gi]], gg = gd, ig = gi,
                 rg = N[If[s["Region"] === None, s["Ranges"], s["Region"]]][[gi]]},
             Function[m0, dcProfiledLine[
               dcSliceSum[Map[Function[p, dcSliceTry[Chi2Slice[p[[1]], Join[{vS -> m0, vE -> dcSliceZ}, p[[2]]]]]], pp]],
               Function[z, With[{x = If[ig === 2, {m0, z}, {z, m0}], gp = gg["ProfileGroup"]},
                 Block[{Print}, CheckAbort[Quiet[profileProject[gp, profileXs[#, x] & /@ gp["Parts"], gg["Fn"]]], $Failed]]]],
               rg]]]],
         (* the gradient: a group of order 1 (with the derivatives of the rules), made when it is asked for; None when
            a rule has no derivative (as for a plane without "Profile") *)
         "GradMaker" -> With[{pts = {#["Lik"], #["Listed"], #["Fixed"], #["PS"]} & /@ per, xm = #["XMap"] & /@ per, f0 = fn},
           Function[Null, Block[{Print}, CheckAbort[
             With[{gg = MaeliFunction[profileGroupData[f0, pts, xm, 2, 1, False]]},
               Function[{x, y}, With[{v = Block[{Print}, CheckAbort[Quiet[gg[x, y]], $Failed]]},
                 If[VectorQ[v, accessorRealQ], Re[N[v]], $Failed]]]],
             None]]]]}]];
  <|"Kind" -> kind, "Poly" -> poly, "XY" -> {X, Y}, "Fun" -> fun, "SM" -> sm, "Expr" -> expr, "Idx" -> idx,
    "Depends" -> dep, "Profile" -> psU, "ProfileFinv" -> finv, Sequence @@ extra|>];
(* the chi2 of the SM point of model likelihoods (as dcModelSMChi2), minimized over the profiled variables: the
   likelihoods underneath with the priors that hold a profiled variable, as one group *)
dcModelSMChi2Profiled[fn_String, per_List, vars_List, psU_List, finv_] := Module[{parts, rest},
  parts = Map[Function[p, Module[{lik = p["Lik"], ma, under, fxA, pin, ax, nv, ulik, fixU, axes},
      ma = lik["Arrays"]; under = ma["Under"];
      axes = Select[vars, MemberQ[ma["Parameters"], #] &];
      pin = Select[ma["Priors"], IntersectingQ[priorVars[First[#]], p["PS"]] &];
      (* the arrays underneath as ordinary arrays (a symbolic scale at any value: every coefficient is 0 at the SM
         point), then the priors that hold a profiled variable, with a column for each variable they hold. A copy:
         the arrays of the likelihood and the cache of a symbolic scale (keyed by the arrays' "ID") must not
         change, or later calls of the likelihood would take these priors *)
      ax = If[scaleArraysQ[under], scaleArraysAt[fn, under, 1000.], under];
      nv = Union[ax["Variables"], priorAllVars[First /@ pin]];
      ax = arraysWiden[<|KeyDrop[ax, "ID"], "Priors" -> Join[Lookup[ax, "Priors", {}], pin]|>, nv];
      ulik = <|lik, "Arrays" -> ax, "Variables" -> nv|>;
      (* every "Fixed" value of a coordinate there (also of a variable that only a prior holds) *)
      fixU = Select[p["Fixed"], MemberQ[nv, First[#]] && !MemberQ[p["PS"], First[#]] &];
      fxA = Association[p["Fixed"]];
      {{ulik, {}, fixU, p["PS"]},
       Total[((priorKeyValue[#[[1]], Lookup[fxA, Key[#], 0.] &] - #[[2, 1]])/#[[2, 2]])^2 & /@
             Select[ma["Priors"], !IntersectingQ[axes, priorVars[First[#]]] && !IntersectingQ[p["PS"], priorVars[First[#]]] &]]}]],
    per];
  rest = Total[parts[[All, 2]]];
  dcSafe[MaeliFunction[profileGroupData[fn, parts[[All, 1]], ConstantArray[All, Length[parts]], 0, 0, False]], {}] + rest];

dcPlane[fn_String, s_Association, idx_List] := Module[
  {X = dcPlaneX, Y = dcPlaneY, vars = s["Vars"], per, funs, poly, fun, sm, cf, expr, kind, rhsF, sx = {}, j, k, p},
  (* "Profile" *)
  If[AnyTrue[Lookup[s, "Profile", {}][[idx]], # =!= {} &], Return[dcPlaneProfiled[fn, s, idx], Module]];
  (* model likelihoods *)
  If[s["Mode"] === "modellik", Return[dcPlaneModel[fn, s, idx], Module]];
  If[s["Mode"] === "coefficients",
    per = Table[Module[{av = s["Arrays"][[k]]["Variables"], pres, fx, chi, sub, okQ},
        pres = Select[vars, MemberQ[av, #] &];
        sub = Thread[vars -> {X, Y}];
        fx = Select[s["Fixed"], MemberQ[av, #[[1]]] &];
        chi = Expand[Chi2Slice[s["Liks"][[k]], Join[Thread[pres -> (pres /. sub)], fx]]];
        okQ = PolynomialQ[chi, {X, Y}] && VectorQ[Flatten[{CoefficientList[chi, {X, Y}]}], accessorRealQ];
        <|"Poly" -> If[okQ, chi, None], "Present" -> pres, "Fixed" -> fx,
          "Fun" -> If[okQ, None, With[{f = Chi2Function[s["Liks"][[k]], pres, "Fixed" -> fx],
                                       pos = Flatten[Position[vars, Alternatives @@ pres, {1}, Heads -> False]]},
                              Function[{x, y}, dcSafe[f, {x, y}[[pos]]]]]]|>], {k, idx}];
    If[AllTrue[per, #["Poly"] =!= None &],
      kind = "polynomial";
      poly = Total[#["Poly"] & /@ per];
      cf = With[{h = HornerForm[N[poly], {X, Y}]},
        If[FreeQ[h, X] && FreeQ[h, Y], With[{c = N[h]}, c &],
           Compile @@ {{{X, _Real}, {Y, _Real}}, h}]];
      (* the functions returned hold their parts by value (With), not the
         local symbols of this Module: those would never be removed *)
      fun = With[{c = cf}, Function[{x, y}, c[x, y]]];
      sm = N[poly /. {X -> 0, Y -> 0}];
      expr = poly /. Thread[{X, Y} -> vars],
      kind = "numerical";
      poly = None;
      funs = Table[If[p["Poly"] =!= None,
          With[{c = Compile @@ {{{X, _Real}, {Y, _Real}}, HornerForm[N[p["Poly"]] + 0. X, {X, Y}]}}, c],
          p["Fun"]], {p, per}];
      fun = With[{fs = funs}, Function[{x, y}, Total[#[x, y] & /@ fs]]];
      (* the point with the coefficients at 0; a parameter that is the
         symbolic high scale of a likelihood has no value 0: the middle of
         its range (in the logarithm) *)
      sm = With[{sc = Map[Function[v, AnyTrue[s["Liks"][[idx]], scaleLikQ[#] && #["Arrays"]["ScaleSymbol"] === v &]], vars]},
        Which[!Or @@ sc, fun[0., 0.],
              s["Ranges"] === None, Infinity,
              True, fun @@ MapThread[If[#1, Sqrt[Abs[#2[[1]] #2[[2]]]], 0.] &, {sc, N[s["Ranges"]]}]]];
      expr = Total[Table[Chi2Slice[s["Liks"][[idx[[j]]]], Join[per[[j]]["Present"], per[[j]]["Fixed"]]],
                         {j, Length[idx]}]];
      (* a parameter of the plane is the symbolic high scale of a
         likelihood: exact in the other parameter at each sampled scale (the
         ordinary arrays at that scale, through Chi2Slice) *)
      With[{sc = Map[Function[v, AnyTrue[s["Liks"][[idx]], scaleLikQ[#] && #["Arrays"]["ScaleSymbol"] === v &]], vars]},
        If[Or @@ sc,
          kind = "sampled";
          sx = With[{gi = If[sc === {True, True}, None, If[sc[[1]], 2, 1]]},
            {"Exact" -> gi, "ModelQ" -> False,
             "SliceAt" -> If[gi === None, None,
               With[{pp = {s["Liks"][[#[[1]]]], #[[2]]["Present"], #[[2]]["Fixed"]} & /@ Transpose[{idx, per}],
                     vS = vars[[3 - gi]], vE = vars[[gi]]},
                 Function[m0, dcSliceSum[Map[Function[p,
                   dcSliceTry[Chi2Slice[p[[1]], Join[Thread[p[[2]] -> (p[[2]] /. {vS -> m0, vE -> dcSliceZ})], p[[3]]]]]],
                   pp]]]]]}]]]];
    Return[<|"Kind" -> kind, "Poly" -> poly, "XY" -> {X, Y}, "Fun" -> fun, "SM" -> sm, "Expr" -> expr,
             "Idx" -> idx,     (* the likelihoods of the plane ("Region" -> "SM": dcSMRegion) *)
             "Depends" -> If[kind === "polynomial", {!FreeQ[poly, X], !FreeQ[poly, Y]},
                             {AnyTrue[per, MemberQ[#["Present"], vars[[1]]] &],
                              AnyTrue[per, MemberQ[#["Present"], vars[[2]]] &]}], Sequence @@ sx|>]];
  (* a model: the coefficients are functions of the two parameters *)
  per = Table[Module[{av = s["Arrays"][[k]]["Variables"], pos, fx, f, fast = False},
      pos = Flatten[Position[s["ModelLHS"], _?(MemberQ[av, #] &), {1}, Heads -> False]];
      fx = Select[s["Fixed"], MemberQ[av, #[[1]]] &];
      f = Chi2Function[s["Liks"][[k]], s["ModelLHS"][[pos]], "Fixed" -> fx];
      (* with few coefficients the chi2 is a short polynomial in them: compiled, 100 times faster to evaluate *)
      If[0 < Length[pos] <= 8,
        Module[{zs = Table[Module[{z}, z], Length[pos]], chi, zz, cf, j},
          chi = Quiet[Block[{Print}, CheckAbort[
            Expand[Chi2Slice[s["Liks"][[k]], Join[Thread[s["ModelLHS"][[pos]] -> zs], fx]]], $Failed]]];
          If[chi =!= $Failed && PolynomialQ[chi, zs] && FreeQ[chi, _Complex] &&
             Complement[Cases[chi, _Symbol, {0, Infinity}], zs] === {},
            cf = Compile @@ {{{zz, _Real, 1}}, HornerForm[N[chi], zs] /. Thread[zs -> Table[Indexed[zz, j], {j, Length[zs]}]]};
            If[Head[cf] === CompiledFunction, f = With[{c = cf}, c[{##}] &]; fast = True]]]];
      <|"Pos" -> pos, "Fixed" -> fx, "F" -> f, "Fast" -> fast, "Lik" -> s["Liks"][[k]]|>], {k, idx}];
  rhsF = With[{body = s["ModelRHS"] /. Thread[vars -> {X, Y}], xx = X, yy = Y},
    Function[{x, y}, Quiet[N[body /. {xx -> x, yy -> y}]]]];
  fun = With[{rf = rhsF, pr = per}, Function[{x, y}, With[{c = rf[x, y]},
    If[VectorQ[c, accessorRealQ],
       Total[If[#["Fast"], #["F"] @@ Re[c[[#["Pos"]]]], dcSafe[#["F"], Re[c[[#["Pos"]]]]]] & /@ pr], Infinity]]]];
  sm = Total[dcSafe[#["F"], ConstantArray[0., Length[#["Pos"]]]] & /@ per];
  (* the chi2 as an expression in the two parameters ("DeltaChi2" of the result). With many rules under the quadratic
     truncation it has millions of leaves (over 90 s and 6 GB for 187 rules on 605 bins), so it is composed only where it
     is returned, or where the numbers do not show a dependence *)
  expr = With[{pr = KeyTake[#, {"Lik", "Pos", "Fixed"}] & /@ per, lhs = s["ModelLHS"], rhs = s["ModelRHS"]},
    Function[Null, Total[Chi2Slice[#["Lik"], Join[Thread[lhs[[#["Pos"]]] -> rhs[[#["Pos"]]]], #["Fixed"]]] & /@ pr]]];
  <|"Kind" -> "model", "Poly" -> None, "XY" -> {X, Y}, "Fun" -> fun, "SM" -> sm, "ExprMaker" -> expr,
    (* from the rules whose left-hand sides the likelihood has (counting any rule's right-hand side, a flat plane would
       draw a spurious region) *)
    (* and from the chi2 on the plane, which is free of a parameter whose shifts cancel ({CHl3[1,1] -> x, CHl3[2,2] -> -x}
       in MW): a dependence shown by numbers is taken (dcValueDependsQ, True), otherwise the
       expression decides *)
    "Depends" -> Module[{d, e},
      d = MapThread[Function[{v, j}, If[AnyTrue[per, !FreeQ[s["ModelRHS"][[#["Pos"]]], v] &],
                                        dcValueDependsQ[s, per, j], False]], {vars, {1, 2}}];
      If[MemberQ[d, Indeterminate],
        e = expr[];
        d = MapThread[If[#1 === Indeterminate, dcSliceHasQ[e, #2], #1] &, {d, vars}]];
      d],
    "Per" -> per|>];
(* dcValueDependsQ[s, per, j] -- does the chi2 of a plane of the option "Model" (per: its likelihoods, as
   made in dcPlane) depend on the parameter j? From numbers, and only ever True (or Indeterminate: the caller takes the
   expression). The chi2 at three values of the parameter, at each of three values of the other one inside its range;
   True when two of them differ by more than 1e-10 (1 + |chi2|) and by more than the bound on their rounding
   ($boundsCertKappa 2^-53 times the same sums in absolute values, arraysChi2PolyAbs), so that shifts that cancel are
   never taken for a dependence. The rules are evaluated with 40 digits first, so that a rule whose own terms cancel is
   0 as in the expression. No polynomial is needed: a mass as an axis is covered *)
dcValueDependsQ[s_Association, per_List, j_Integer] := Module[
  {vars = s["Vars"], rg = s["Ranges"], v, w, rhs, sample, at, xs, vals, a, b, t},
  If[!MatchQ[rg, {{_?NumericQ, _?NumericQ}, {_?NumericQ, _?NumericQ}}], Return[Indeterminate, Module]];
  v = vars[[j]]; w = vars[[3 - j]];
  rhs = s["ModelRHS"] /. r_Real :> SetPrecision[r, 40];
  (* fractions of a range, in the logarithm when it is positive and wide (the rule of dcSample) *)
  sample[{lo_, hi_}, fr_] := If[lo > 0 && hi/lo > 30., Exp[Log[lo] + fr (Log[hi] - Log[lo])], lo + fr (hi - lo)];
  at[x_, t_] := Module[{c = Quiet[N[rhs /. {v -> SetPrecision[x, 40], w -> SetPrecision[t, 40]}]], r},
    If[!VectorQ[c, accessorRealQ], Return[$Failed, Module]];
    r = Map[Function[p, Reap[Block[{Print, $arraysPolyVar = dcSliceZ, $arraysPolyAbs = True},
        CheckAbort[Quiet[Chi2Slice[p["Lik"], Join[Thread[s["ModelLHS"][[p["Pos"]]] -> Re[c[[p["Pos"]]]]], p["Fixed"]]]], $Failed]],
      "arraysPolyAbs"]], per];
    (* {chi2, bound}; no bound was formed (no coordinates, a remainder that is not a number): no evidence *)
    If[AllTrue[r, accessorRealQ[#[[1]]] && MatchQ[#[[2]], {{{_?NumericQ}}}] &],
      {Total[Re[N[r[[All, 1]]]]], $boundsCertKappa 2.^-53 Total[Flatten[r[[All, 2]]]]}, $Failed]];
  xs = N[sample[rg[[j]], #] & /@ {0.1153, 0.5279, 0.8183}];
  Do[
    vals = DeleteCases[at[#, t] & /@ xs, $Failed];
    If[Length[vals] >= 2,
      {a, b} = {First[MaximalBy[vals, First]], First[MinimalBy[vals, First]]};
      If[a[[1]] - b[[1]] > Max[a[[2]] + b[[2]], 1.*^-10 (1 + Abs[a[[1]]])], Return[True, Module]]],
    {t, DeleteDuplicates[N[Join[{Clip[0., rg[[3 - j]]]}, sample[rg[[3 - j]], #] & /@ {0.3719, 0.8183}]]]}];
  Indeterminate];
(* does the chi2 on a slice depend on v? Expanded, so that exactly cancelling terms vanish; a slice that cannot be
   formed or expanded counts as dependent (the answer before) *)
dcSliceHasQ[e_, v_] := With[{x = Quiet[Check[Expand[e], $Failed]]}, x === $Failed || !FreeQ[x, v]];
(* the profiled expression of a plane of the option "Model" (c0 - b.F^-1.b/4 in machine numbers) against the stable
   solve fun at five points inside the rectangle: True when they agree to 1e-8 of the chi2 wherever fun is a
   number. The points are at fractions of the ranges that are no binary fractions:
   at the corners and the middle of a range such as [-2, 2] a polynomial whose large coefficients cancel is evaluated
   exactly, and its loss of digits elsewhere (a prior width 2^-24: 1.734 for 1.7) would go unseen *)
dcProfileExprOKQ[expr_, vars_List, fun_, ranges_] := Module[{pts, ok = True, nv, ev, pt, r = N[ranges]},
  If[!MatchQ[r, {{_Real, _Real}, {_Real, _Real}}], Return[True, Module]];
  pts = Map[MapThread[#2[[1]] + #1 (#2[[2]] - #2[[1]]) &, {#, r}] &,
    {{0.3719, 0.8183}, {0.8183, 0.3719}, {0.1153, 0.6421}, {0.6421, 0.1153}, {0.5279, 0.4861}}];
  Do[
    nv = fun @@ pt;
    If[NumericQ[nv] && Abs[nv] < Infinity,
      ev = Block[{Print}, CheckAbort[Quiet[N[expr /. Thread[vars -> pt]]], $Failed]];
      If[!(accessorRealQ[ev] && Abs[Re[ev] - nv] <= 10.^-8 (1 + Abs[nv])), ok = False; Break[]]],
    {pt, pts}];
  ok];
(* is the slice of a model likelihood with its profiled variables at 0 evidence that the profiled chi2 does not depend
   on the parameter v? Yes when every rule is a polynomial in v, the high scale does not depend on v and the arrays
   underneath have no remainder *)
dcProfileSliceTrustQ[ma_Association, rhs_List, v_] := AllTrue[rhs, PolynomialQ[#, v] &] &&
  (Lookup[ma, "Scale", None] === None || FreeQ[ma["Scale"], v]) &&
  With[{u = Lookup[ma, "Under", None]}, AssociationQ[u] && AllTrue[Flatten[{Lookup[u, "Remainder", {}]}], NumericQ]];
(* dcModelDependsQ[lik, vars, fx, ranges, j] -- does the chi2 of a model likelihood on the plane of vars
   depend on vars[[j]]? From numbers, and only ever True: the polynomial in vars[[j]] (dcSliceTry, arraysChi2Poly) at
   three values of the other parameter inside its range (the one nearest 0, and 0.3719, 0.8183 of the range); True when,
   at one of them, its variation over the range of vars[[j]] can exceed 1e-10 (1 + |chi2 at 0|) (bounded by the sum of
   |c_k| R^k, R the largest |value| of the range); otherwise Indeterminate, and the caller takes the symbolic slice.
   Numbers can show a dependence but not certify its absence (a relative cutoff at a large chi2 can hide a real one), so
   flatness is decided only by the exact symbolic route. It avoids the symbolic slice of both parameters where the
   dependence is clear, which takes minutes for a model of ~200 one-loop rules under the quadratic truncation. *)
dcModelDependsQ[lik_Association, vars_List, fx_List, ranges_, j_Integer] := Module[
  {v = vars[[j]], w = vars[[3 - j]], R, lo, hi, res},
  If[!MatchQ[ranges, {{_?NumericQ, _?NumericQ}, {_?NumericQ, _?NumericQ}}], Return[Indeterminate, Module]];
  R = Max[Abs[N[ranges[[j]]]]];
  {lo, hi} = N[ranges[[3 - j]]];
  res = Map[Function[t, Module[{p, cl},
      p = dcSliceTry[Chi2Slice[lik, Join[{w -> t, v -> dcSliceZ}, fx]]];
      If[p === "outside" || !PolynomialQ[p, dcSliceZ] || !VectorQ[cl = CoefficientList[p, dcSliceZ], accessorRealQ],
        Indeterminate,
        Total[Abs[Rest[cl]] R^Range[Length[cl] - 1]] > 1.*^-10 (1 + Abs[First[cl]])]]],
    DeleteDuplicates[{Clip[0., {lo, hi}], lo + 0.3719 (hi - lo), lo + 0.8183 (hi - lo)}]];
  If[MemberQ[res, True], True, Indeterminate]];

(* ---------- the minimum ---------- *)

(* n points from a to b, in the logarithm when the range is positive
   and wide (or logQ) *)
dcSample[{a_, b_}, n_Integer, logQ_] :=
  If[a > 0 && (TrueQ[logQ] || b/a > 30.), Exp[Subdivide[Log[a], Log[b], n - 1]], Subdivide[a, b, n - 1]];

(* a function of two numbers minimised on a box by a grid and a local
   search from its best points *)
(* (In the Modules of this section a local function is declared BEFORE the
   local functions it uses, and a local variable that holds one is unset
   at the end: a Module removes its symbols in the order of the list, and
   one that is still used by a later one, or by the value of a variable,
   is never removed -- with everything its definition refers to.) *)
dcGridMin[fun_, box_, logs_List] := Module[{ff = fun, xs, ys, tab, ord, x, y, polish, g},
  xs = N[dcSample[box[[1]], 31, logs[[1]]]]; ys = N[dcSample[box[[2]], 31, logs[[2]]]];
  tab = Flatten[Outer[{ff[#1, #2], {#1, #2}} &, xs, ys], 1];
  tab = Select[tab, NumericQ[#[[1]]] && #[[1]] < Infinity &];
  If[tab === {}, Return[{Infinity, {Missing["NotFound"], Missing["NotFound"]}}]];
  ord = SortBy[tab, First][[1 ;; Min[3, Length[tab]]]];
  g[pa_?NumericQ, pb_?NumericQ] := With[{val = ff[pa, pb]}, If[NumericQ[val] && val < Infinity, val, 10.^30]];
  polish[{v0_, {pa_, pb_}}] := Module[{r},
    r = Quiet[Check[FindMinimum[{g[x, y], box[[1, 1]] <= x <= box[[1, 2]], box[[2, 1]] <= y <= box[[2, 2]]},
                                {{x, pa}, {y, pb}}], $Failed]];
    If[MatchQ[r, {_?NumericQ, {_ -> _?NumericQ, _ -> _?NumericQ}}] && r[[1]] < v0, {r[[1]], {x, y} /. r[[2]]},
       {v0, {pa, pb}}]];
  First[SortBy[polish /@ ord, First]]];

(* the minimum of a model: exact in the parameter in which the map is a
   polynomial, sampled in the other. {value, position in the order of
   the parameters, index of the exact parameter}, or None when this
   route does not apply. A value of the sampled parameter at which the
   map is not real is outside the model; the result is checked against
   the function that is drawn. *)
dcModelMin[s_Association, P_Association] := Module[
  {vars = s["Vars"], box = s["Region"], rhs = s["ModelRHS"], gi, mi, Z, pf, prof, ms, tab, vals, ok, i, best, ref,
   mm, lo, hi, flatM, pos, chk},
  gi = Which[AllTrue[rhs, PolynomialQ[#, vars[[2]]] &], 2,
             AllTrue[rhs, PolynomialQ[#, vars[[1]]] &], 1, True, None];
  If[gi === None || TrueQ[Lookup[P, "ProfileIll", False]], Return[None]];
  mi = 3 - gi;
  prof[m0_] := Module[{at, c, cl},
    at = Quiet[rhs /. vars[[mi]] -> m0];
    (* the coefficients of the map in the exact parameter must be real numbers here *)
    If[!VectorQ[Flatten[Quiet[CoefficientList[#, vars[[gi]]]] & /@ at], accessorRealQ],
      Return[{Infinity, Missing["NotReal"]}]];
    (* the polynomial in Z from numbers (arraysChi2Poly) where it can be formed, as for the planes of model likelihoods
       (dcSliceTry): the slice with the rules as symbols took 24 of the 25 s of a plane with 187 rules.
       The value found is checked against the function that is drawn (chk below) *)
    c = Block[{$arraysPolyVar = Z}, Quiet[Expand[profileExpr[Total[
      Chi2Slice[#["Lik"], Join[Thread[s["ModelLHS"][[#["Pos"]]] -> (at[[#["Pos"]]] /. vars[[gi]] -> Z)],
                               Lookup[#, "PS", {}], #["Fixed"]]] & /@ P["Per"]], Lookup[P, "Profile", {}], Lookup[P, "ProfileFinv", {}]]]]];
    If[!PolynomialQ[c, Z] || !VectorQ[cl = CoefficientList[c, Z], accessorRealQ], Return[$Failed]];
    dcUniMin[Re[N[cl]], box[[gi]]]];
  (* a map that does not contain the other parameter: one value of it will do *)
  flatM = FreeQ[rhs, vars[[mi]]];
  ms = If[flatM, {N[Mean[box[[mi]]]]}, N[dcSample[box[[mi]], 25, False]]];
  tab = Block[{Print}, CheckAbort[prof /@ ms, $Failed]];
  If[tab === $Failed || MemberQ[tab, $Failed], Return[None]];
  ok = Flatten[Position[tab[[All, 1]], _?(NumericQ[#] && Abs[#] < Infinity &), {1}, Heads -> False]];
  If[ok === {}, Return[None]];
  vals = tab[[ok, 1]];
  (* of equally good samples the one nearest the middle (equal values at
     the samples do not show that the parameter has no effect) *)
  i = With[{best0 = Min[vals]},
    First[SortBy[Pick[ok, (# <= best0 + 10.^-12 (1 + Abs[best0])) & /@ vals], Abs[# - (Length[ms] + 1)/2] &]]];
  best = {tab[[i, 1]], ms[[i]], tab[[i, 2]]};
  If[!flatM,
    (* refine between the neighbours of the best sample *)
    lo = ms[[Max[i - 1, 1]]]; hi = ms[[Min[i + 1, Length[ms]]]];
    pf[m_?NumericQ] := If[lo <= m <= hi, With[{r = Block[{Print}, CheckAbort[prof[m], $Failed]]},
      If[r === $Failed || !(NumericQ[r[[1]]] && Abs[r[[1]]] < Infinity), 10.^30, r[[1]]]], 10.^30];
    ref = Quiet[Check[FindMinimum[pf[mm], {mm, lo + 0.4 (hi - lo), lo + 0.6 (hi - lo)}], $Failed]];
    If[MatchQ[ref, {_?NumericQ, {_ -> _?NumericQ}}] && ref[[1]] < best[[1]] && lo <= ref[[2, 1, 2]] <= hi,
      With[{r = prof[ref[[2, 1, 2]]]},
        If[ListQ[r] && NumericQ[r[[1]]] && Abs[r[[1]]] < Infinity, best = {r[[1]], ref[[2, 1, 2]], r[[2]]}]]]];
  (* the function that is drawn must give the same value at this point *)
  pos = If[gi === 2, {best[[2]], best[[3]]}, {best[[3]], best[[2]]}];
  chk = P["Fun"] @@ (pos /. _Missing -> N[Mean[box[[gi]]]]);
  If[!(NumericQ[chk] && Abs[chk - best[[1]]] <= 10.^-6 (1 + Abs[chk])), Return[None]];
  If[flatM, pos = ReplacePart[pos, mi -> Missing["Flat"]]];
  {best[[1]], pos, gi}];

(* ---------- planes of a model likelihood, and of a symbolic scale ----------

   A likelihood built with "Model" (block "MODELS"): the plane of two of
   its variables (model parameters, or a parameter and a variable that is
   not run, such as an SM input shift). The ranges are required; every
   likelihood of the list must be a model likelihood with both parameters
   among its variables; the other parameters at their "Fixed" values, and
   one without a default value (a mass, a free scale) that is neither a
   parameter of the plane nor fixed is the ERROR of the accessors. The
   chi2 at a point: Chi2Function of each likelihood (the direct route
   when a parameter of the plane enters the high scale).

   Kind "sampled", exact in one parameter and sampled in the other: when
   every rule is a polynomial in one parameter of the plane and the high
   scale does not depend on it, the chi2 at a value of the other parameter
   is a polynomial in it: the model at that scale (modelAtScale, through
   Chi2Slice) and its slice, whose minimum on the interval is exact
   (dcUniMin). The profile is sampled at 25 values of the other parameter
   (in the logarithm when its axis is logarithmic, or its range positive
   and wide: dcSample) and refined between the neighbours of the best
   sample, the running at each sampled scale from the stored series (no
   rebuild). Otherwise (both parameters enter otherwise, or the scale
   depends on both, or a slice is not a polynomial) a grid of 31 x 31
   values of Chi2Function and local searches from its three best points,
   with the analytic gradient (Chi2Gradient: the scale term included), in
   coordinates scaled to the unit square (status "numerical").

   The reference level: the GLOBAL minimum
   in the plotted rectangle ("MinimumRegion"), the SM point always a
   candidate: every coefficient at 0, a parameter of the plane that is not
   a model parameter at 0, the other variables at their "Fixed" values
   (dcModelSMChi2; priors on the model parameters of the plane left out).
   Its position has no value for a model parameter: Missing["Decoupling"]
   (a variable that is not run: 0.). On Asimov data the SM point without a
   search. "Combine" -> True: the same rules, high scale and running on
   every input (CHECKs 1f and 1d of MergeLikelihoods), else an ERROR.

   A plane of a likelihood in coefficients one of whose parameters is its
   symbolic high scale takes the same route: exact in the other
   parameter at each sampled scale. Its minimum is searched in the
   rectangle, or "MinimumRegion" (the SM point a candidate only on Asimov
   data); a slice that is not a polynomial falls back to a grid with a
   local search.

   For the figure, the minima of the samples are points known to be
   allowed (seeds of dcRegionLines), and where the region reaches in from
   a side of the frame a point of it must be inside the drawn shape
   (sampled along the side and the normal; for polynomial planes this is
   exact). $dcRoute (private, for the tests): Automatic, or "Numerical" to
   force the numerical route of a model plane ("NumericalNoGradient":
   without the gradient).
   ---------- *)
$dcRoute = Automatic;
(* the free variable of the slices *)
dcSliceZ = Symbol["MaeliPlane`z"];

(* dcSetupModel[fn, liks, vars, ranges, o] -- the checked arguments of a
   plane of model likelihoods (the part of dcSetup for them) *)
dcSetupModel[fn_String, liks_List, vars_List, ranges_, o_Association] := Module[
  {names, known, fixed, fkeys, bad, fixedOf, minOpt, regSpec, one, region, keys, origin, k},
  names = MapIndexed[ToString[Lookup[#1, "Name", "likelihood " <> ToString[First[#2]]]] &, liks];
  If[!AllTrue[liks, modelLikQ],
    Print["ERROR: ", fn, " -- a likelihood that is a function of the parameters of a model (\"Model\") can be in a ",
          "plane only with likelihoods of models; not so: ", StringRiffle[Pick[names, modelLikQ /@ liks, False], ", "], "."];
    Abort[]];
  If[o["Model"] =!= None,
    Print["ERROR: ", fn, " -- the option \"Model\" maps the coefficients of a likelihood in coefficients; this ",
          "likelihood is already a function of the parameters of a model (built with \"Model\"): give the plane of ",
          "two of its parameters without the option."];
    Abort[]];
  If[ranges === None,
    Print["ERROR: ", fn, " -- a plane of the parameters of a model needs the range of each: ", fn, "[lik, {",
          ToString[vars[[1]], InputForm], ", min, max}, {", ToString[vars[[2]], InputForm], ", min, max}, opts]."];
    Abort[]];
  If[!DuplicateFreeQ[vars],
    Print["ERROR: ", fn, " -- the two parameters of the plane must differ; got ", ToString[vars, InputForm], "."];
    Abort[]];
  known = Union @@ (#["Arrays"]["Variables"] & /@ liks);
  (* "Fixed" *)
  fixed = Which[
    AssociationQ[o["Fixed"]], Normal[o["Fixed"]],
    ListQ[o["Fixed"]] && AllTrue[o["Fixed"], MatchQ[#, _Rule | _RuleDelayed] &], o["Fixed"],
    True,
      Print["ERROR: ", fn, " -- \"Fixed\" must be a list of rules variable -> real number; got ",
            ToString[Short[InputForm[o["Fixed"]], 3]], "."];
      Abort[]];
  bad = Select[fixed, !accessorRealQ[#[[2]]] &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- the values of \"Fixed\" must be real numbers; got ", ToString[bad, InputForm], "."];
    Abort[]];
  fixed = (#[[1]] -> Re[N[#[[2]]]]) & /@ fixed;
  fkeys = First /@ fixed;
  bad = Select[fkeys, !MemberQ[known, #] &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- \"Fixed\" names what is not a variable of ",
          If[Length[liks] === 1, "this likelihood", "any of these likelihoods"], ": ",
          StringRiffle[(ToString[#, InputForm] <> dcHint[#, known]) & /@ bad, ", "], "."];
    Abort[]];
  If[!DuplicateFreeQ[fkeys],
    Print["ERROR: ", fn, " -- a variable is twice in \"Fixed\"."]; Abort[]];
  If[Intersection[vars, fkeys] =!= {},
    Print["ERROR: ", fn, " -- both a parameter of the plane and in \"Fixed\": ",
          ToString[Intersection[vars, fkeys], InputForm], "."];
    Abort[]];
  (* every likelihood must have both parameters of the plane *)
  Do[With[{b = Select[vars, !MemberQ[liks[[k]]["Arrays"]["Variables"], #] &]},
      If[b =!= {},
        Print["ERROR: ", fn, " -- not variables of ", names[[k]], " (a function of the parameters of a model; its ",
              "variables are lik[\"Variables\"]): ",
              StringRiffle[(ToString[#, InputForm] <> dcHint[#, liks[[k]]["Arrays"]["Variables"]]) & /@ b, ", "],
              ". Every likelihood of the plane must have both of its parameters."];
        Abort[]]], {k, Length[liks]}];
  fixedOf = Table[Select[fixed, MemberQ[liks[[k]]["Arrays"]["Variables"], #[[1]]] &], {k, Length[liks]}];
  (* the parameters without a default value: the ERROR of the accessors *)
  Do[modelPrep[fn, liks[[k]], vars, fixedOf[[k]], False], {k, Length[liks]}];
  (* "Minimum" *)
  minOpt = o["Minimum"];
  If[!(minOpt === Automatic || minOpt === "SM" || accessorRealQ[minOpt]),
    Print["ERROR: ", fn, " -- \"Minimum\" must be Automatic, \"SM\" or a real number; got ",
          ToString[minOpt, InputForm], "."];
    Abort[]];
  (* "MinimumRegion": as for every plane; the default is the plotted rectangle *)
  regSpec = o["MinimumRegion"];
  one[r_] := MatchQ[r, {_?accessorRealQ, _?accessorRealQ}] && r[[1]] < r[[2]];
  region = Which[
    regSpec === Automatic, N[ranges],
    MatchQ[regSpec, {_?one, _?one}], N[regSpec],
    MatchQ[regSpec, {_?dcRangeQ, _?dcRangeQ}] && Sort[First /@ regSpec] === Sort[vars],
      N[Rest[First[Select[regSpec, Function[r, First[r] === #]]]] & /@ vars],
    True,
      Print["ERROR: ", fn, " -- \"MinimumRegion\" must be Automatic, {{min, max}, {min, max}} in the order of ",
            "the two parameters, or {{", ToString[vars[[1]], InputForm], ", min, max}, {",
            ToString[vars[[2]], InputForm], ", min, max}}; got ", ToString[regSpec, InputForm], "."];
      Abort[]];
  If[!BooleanQ[o["Combine"]],
    Print["ERROR: ", fn, " -- \"Combine\" must be True or False; got ", ToString[o["Combine"], InputForm], "."];
    Abort[]];
  (* "Combine": the likelihoods of one model, as MergeLikelihoods demands (CHECKs 1f and 1d) *)
  If[o["Combine"],
    keys = {modelKey[#["Options"]], runningKey[#["Options"]]} & /@ liks;
    If[Length[DeleteDuplicates[keys]] > 1,
      Print["ERROR: ", fn, " -- \"Combine\" -> True adds the chi2 of likelihoods of ONE model: the same \"Model\" ",
            "rules, the same \"HiScale\" and the same running (\"RGLoopOrder\", evolution data), as for ",
            "MergeLikelihoods; these differ: ", StringRiffle[names, ", "], ". Draw them as separate regions ",
            "(\"Combine\" -> False)."];
      Abort[]];
    likCombinationChecks[fn <> " with \"Combine\" -> True", liks]];
  (* the position of the SM point: no value for a model parameter, 0 for a variable that is not run *)
  origin = Map[Function[v, If[AnyTrue[liks, MemberQ[#["Arrays"]["Parameters"], v] &], Missing["Decoupling"], 0.]], vars];
  <|"Profile" -> dcProfileResolve[fn, liks, Lookup[o, "Profile", None], ConstantArray[vars, Length[liks]], fixedOf, o["Combine"]],
    "Liks" -> liks, "Arrays" -> (<|"Variables" -> #["Arrays"]["Variables"]|> & /@ liks), "Names" -> names,
    "Vars" -> vars, "Ranges" -> ranges, "Fixed" -> fixed, "FixedOf" -> fixedOf, "Mode" -> "modellik",
    "ModelLHS" -> {}, "ModelRHS" -> {}, "Minimum" -> minOpt, "Region" -> region, "Combine" -> o["Combine"],
    "ScaleVars" -> {False, False}, "Origin" -> origin|>];

(* the chi2 of the SM point of a plane of a model likelihood: every
   coefficient at 0, the variables that are not run at their "Fixed"
   values (a parameter of the plane: 0), the priors on symbols other than
   the model parameters of the plane (they have no value there); as
   modelSMChi2 of the limit on a mass *)
dcModelSMChi2[fn_String, lik_Association, vars_List, fx_List] := Module[
  {ma = lik["Arrays"], under, pass, fxA = Association[fx], ulik, fixU, f, axes},
  under = ma["Under"]; pass = modelUnderVars[under][[ma["PCols"]]];
  ulik = <|lik, "Arrays" -> under, "Variables" -> under["Variables"]|>;
  fixU = Join[If[scaleArraysQ[under], {under["ScaleSymbol"] -> 1000.}, {}],
              Select[fx, MemberQ[pass, First[#]] &]];
  f = Chi2Function[ulik, {}, "Fixed" -> fixU];
  axes = Select[vars, MemberQ[ma["Parameters"], #] &];
  f[] + Total[((priorKeyValue[#[[1]], Lookup[fxA, Key[#], 0.] &] - #[[2, 1]])/#[[2, 2]])^2 & /@
               Select[ma["Priors"], !IntersectingQ[axes, priorVars[First[#]]] &]]];

(* the coefficients (lowest power first) of the summed slices at the value
   m0 of the sampled parameter, the exact one as dcSliceZ; "outside" when
   a likelihood is not defined there (a rule that is not real, a scale
   outside the data: an ERROR of Chi2Slice), $Failed when a slice is not a
   polynomial with real coefficients *)
dcSliceSum[slices_List] := Which[
  MemberQ[slices, "outside"], "outside",
  !AllTrue[slices, PolynomialQ[#, dcSliceZ] &], $Failed,
  True,
    With[{cl = CoefficientList[#, dcSliceZ] & /@ slices},
      If[!AllTrue[cl, VectorQ[#, accessorRealQ] &], $Failed,
        Total[PadRight[Re[N[#]], Max[Length /@ cl]] & /@ cl]]]];
(* dcProfiledLine[c0, q, {lo, hi}] -- the coefficients of c0(z) - |q(z)|^2: c0 those of the chi2 on the line with the
   profiled variables at 0 (dcSliceSum), q the function of a number that gives U^T w there (profileProject). c0 is a sum of
   squares of the residuals, so a residual, and q, is a polynomial of at most half its degree: q is found from its values
   at that many + 1 Chebyshev nodes of the range, solved with 40 digits *)
dcProfiledLine[c0_, q_, {lo_, hi_}] := Module[{n, zs, vals, cf, sq, zc, vc},
  If[!ListQ[c0], Return[c0, Module]];
  n = Ceiling[(Length[c0] - 1)/2];
  zs = N[(lo + hi)/2 + (hi - lo)/2 Cos[Pi (Range[0, n] + 1/2)/(n + 1)]];
  vals = q /@ zs;
  If[!MatrixQ[vals, accessorRealQ], Return[$Failed, Module]];
  zs = SetPrecision[zs, 40];
  cf = LinearSolve[Map[Function[z, Join[{1}, z^Range[n]]], zs], SetPrecision[vals, 40]];
  (* c0 can be a polynomial while a residual is not (Sqrt[1 - y^2] with a prior on y: c0 constant): the polynomial of q
     must give q at two points that did not enter it, else the numerical route *)
  zc = N[lo + (hi - lo) {0.2137, 0.7391}]; vc = q /@ zc;
  If[!MatrixQ[vc, accessorRealQ] || Max[Abs[Map[Function[z, Join[{1}, z^Range[n]] . cf], SetPrecision[zc, 40]] - vc]] >
      10.^-8 (1 + Max[Abs[vals]]), Return[$Failed, Module]];
  sq = Total[Map[ListConvolve[#, #, {1, -1}, 0] &, Transpose[cf]]];
  With[{m = Max[Length[c0], Length[sq]]}, PadRight[SetPrecision[c0, 40], m] - PadRight[sq, m]]];
SetAttributes[dcSliceTry, HoldFirst];
dcSliceTry[e_] := Block[{Print, $arraysPolyVar = dcSliceZ}, CheckAbort[With[{v = Quiet[Expand[e]]}, v], "outside"]];

(* the plane of model likelihoods (mode "modellik"): <|"Kind" -> "sampled",
   ..., "Exact" (the index of the exact parameter, or None), "SliceAt",
   "GradMaker" (makes the gradient of the summed chi2, or None), "ModelQ"|> *)
dcPlaneModel[fn_String, s_Association, idx_List] := Module[
  {vars = s["Vars"], per, fun, sm, expr, dep, gi, sliceAt, gradMaker, k},
  per = Table[Module[{lik = s["Liks"][[k]], ma, fx = s["FixedOf"][[k]], rhsAll, rhs, scale, pass, prs, sl},
      ma = lik["Arrays"];
      rhsAll = Last /@ ma["ModelRules"];
      rhs = rhsAll[[DeleteDuplicates[ma["XRule"]]]];            (* the rules of the coefficients the data reach *)
      scale = Lookup[ma, "Scale", None];
      pass = modelUnderVars[ma["Under"]][[ma["PCols"]]];
      prs = priorAllVars[First /@ ma["Priors"]];
      (* the chi2 on the plane, to see shifts that cancel: a
         dependence shown by numbers is taken (dcModelDependsQ, True); otherwise the symbolic slice of both parameters
         decides, and $Failed when that cannot be formed (a scale that depends on a parameter of the plane,
         say): then the rules decide *)
      sl = Map[dcModelDependsQ[lik, vars, fx, s["Ranges"], #] &, {1, 2}];
      If[MemberQ[sl, Indeterminate],
        With[{sym = Block[{Print}, CheckAbort[Quiet[Check[Chi2Slice[lik, Join[vars, fx]], $Failed]], $Failed]]},
          sl = MapThread[If[#1 === Indeterminate, sym === $Failed || dcSliceHasQ[sym, #2], #1] &, {sl, vars}]]];
      <|"Lik" -> lik, "Fixed" -> fx, "F" -> Chi2Function[lik, vars, "Fixed" -> fx],
        "Depends" -> MapThread[Function[{v, d}, (!FreeQ[rhs, v] || (scale =!= None && !FreeQ[scale, v]) || MemberQ[pass, v] ||
                                      MemberQ[prs, v]) && d], {vars, sl}],
        (* exact in v: every rule a polynomial in v, the scale free of it *)
        "Poly" -> Map[Function[v, AllTrue[rhsAll, PolynomialQ[#, v] &] && (scale === None || FreeQ[scale, v])], vars]|>],
    {k, idx}];
  fun = With[{fs = #["F"] & /@ per}, Function[{x, y}, Total[dcSafe[#, {x, y}] & /@ fs]]];
  sm = Total[dcModelSMChi2[fn, #["Lik"], vars, #["Fixed"]] & /@ per];
  expr = Total[(#["F"] @@ vars) & /@ per];      (* unevaluated until the parameters are numbers *)
  dep = {AnyTrue[per, #["Depends"][[1]] &], AnyTrue[per, #["Depends"][[2]] &]};
  gi = Which[MemberQ[{"Numerical", "NumericalNoGradient"}, $dcRoute], None,
             AllTrue[per, #["Poly"][[2]] &], 2, AllTrue[per, #["Poly"][[1]] &], 1, True, None];
  sliceAt = If[gi === None, None,
    With[{pp = {#["Lik"], #["Fixed"]} & /@ per, vS = vars[[3 - gi]], vE = vars[[gi]]},
      Function[m0, dcSliceSum[Map[Function[p, dcSliceTry[Chi2Slice[p[[1]], Join[{vS -> m0, vE -> dcSliceZ}, p[[2]]]]]], pp]]]]];
  (* the gradient of the summed chi2 for the numerical route (made when needed; None when it cannot be formed) *)
  gradMaker = With[{pp = {#["Lik"], #["Fixed"]} & /@ per, vv = vars},
    Function[Null, Block[{Print}, CheckAbort[
      With[{gs = Chi2Gradient[#[[1]], vv, "Fixed" -> #[[2]]] & /@ pp},
        Function[{x, y}, With[{v = Block[{Print}, CheckAbort[Quiet[#[x, y]], $Failed]] & /@ gs},
          If[AllTrue[v, VectorQ[#, accessorRealQ] &], Re[N[Total[v]]], $Failed]]]],
      None]]]];
  <|"Kind" -> "sampled", "Poly" -> None, "XY" -> {dcPlaneX, dcPlaneY}, "Fun" -> fun, "SM" -> sm, "Expr" -> expr,
    "Depends" -> dep, "Exact" -> gi, "SliceAt" -> sliceAt, "GradMaker" -> gradMaker, "ModelQ" -> True|>];

(* the exact route: {value, position in the order of the parameters, index
   of the exact parameter, the minima of the samples (allowed points)}, or
   None when it does not apply (no exact parameter, a slice that is not a
   polynomial, no sample where the chi2 is defined). box: where the
   minimum is searched. As dcModelMin: a value of the sampled parameter
   where the likelihood is not defined is outside; equal samples: the one
   nearest the middle; the result checked against the function that is
   drawn. *)
dcSampledMin[s_Association, P_Association, box_] := Module[
  {pv, prof, gi = P["Exact"], mi, logQ, lgS, flatM, ms, tab, ok, vals, i, best, a, b, x1, x2, f1, f2, gr, tm, r, pos,
   chk, seeds},
  If[gi === None || P["SliceAt"] === None, Return[None]];
  mi = 3 - gi;
  logQ = Lookup[s, "LogQ", {False, False}];
  (* sampled in the logarithm? (the rule of dcSample) *)
  lgS = box[[mi, 1]] > 0 && (TrueQ[logQ[[mi]]] || box[[mi, 2]]/box[[mi, 1]] > 30.);
  prof[m0_] := With[{cl = P["SliceAt"][m0]},
    Which[cl === $Failed, $Failed, cl === "outside", {Infinity, Missing["NotReal"]}, True, dcUniMin[cl, box[[gi]]]]];
  flatM = !P["Depends"][[mi]];
  ms = If[flatM, {N[Mean[box[[mi]]]]}, N[dcSample[box[[mi]], 25, logQ[[mi]]]]];
  tab = prof /@ ms;
  If[MemberQ[tab, $Failed], Return[None]];
  ok = Flatten[Position[tab[[All, 1]], _?(NumericQ[#] && Abs[#] < Infinity &), {1}, Heads -> False]];
  If[ok === {}, Return[None]];
  vals = tab[[ok, 1]];
  (* the minima of the samples, in the order of the parameters *)
  seeds = Select[Map[If[gi === 2, {ms[[#]], tab[[#, 2]]}, {tab[[#, 2]], ms[[#]]}] &, ok], VectorQ[#, NumericQ] &];
  i = With[{best0 = Min[vals]},
    First[SortBy[Pick[ok, (# <= best0 + 10.^-12 (1 + Abs[best0])) & /@ vals], Abs[# - (Length[ms] + 1)/2] &]]];
  best = {tab[[i, 1]], ms[[i]], tab[[i, 2]]};
  If[!flatM,
    (* a golden-section search of the profile between the neighbours of the
       best sample (40 steps, in the coordinate of the sampling) *)
    tm[t_] := If[lgS, Exp[t], t];
    pv[t_] := With[{q = prof[tm[t]]}, If[ListQ[q] && NumericQ[q[[1]]] && Abs[q[[1]]] < Infinity, q, {10.^30, None}]];
    a = If[lgS, Log[ms[[Max[i - 1, 1]]]], ms[[Max[i - 1, 1]]]]; b = If[lgS, Log[ms[[Min[i + 1, Length[ms]]]]], ms[[Min[i + 1, Length[ms]]]]];
    gr = (Sqrt[5.] - 1)/2;
    x1 = b - gr (b - a); x2 = a + gr (b - a); f1 = pv[x1]; f2 = pv[x2];
    Do[If[f1[[1]] < f2[[1]], b = x2; x2 = x1; f2 = f1; x1 = b - gr (b - a); f1 = pv[x1],
                             a = x1; x1 = x2; f1 = f2; x2 = a + gr (b - a); f2 = pv[x2]], {40}];
    r = If[f1[[1]] < f2[[1]], {x1, f1}, {x2, f2}];
    If[r[[2, 1]] < best[[1]], best = {r[[2, 1]], tm[r[[1]]], r[[2, 2]]}]];
  pos = If[gi === 2, {best[[2]], best[[3]]}, {best[[3]], best[[2]]}];
  chk = P["Fun"] @@ (pos /. _Missing -> N[Mean[box[[gi]]]]);
  If[!(NumericQ[chk] && Abs[chk - best[[1]]] <= 10.^-6 (1 + Abs[chk])), Return[None]];
  If[flatM, pos = ReplacePart[pos, mi -> Missing["Flat"]]];
  If[VectorQ[pos, NumericQ], seeds = Append[seeds, pos]];
  {best[[1]], pos, gi, seeds}];

(* a function of two numbers minimised on a box by a grid (31 x 31, in the
   logarithm where dcSample takes it) and local searches from its three
   best points, in coordinates scaled to the unit square, with the
   gradient grad (a function of two numbers giving a vector, or $Failed;
   None: without) *)
dcGridMinG[fun_, grad_, box_, logs_List] := Module[
  {polish, g, gr, from, dfrom, to, ff = fun, gg = grad, lq, xs, ys, tab, ord, u, v},
  lq = MapThread[#1[[1]] > 0 && (TrueQ[#2] || #1[[2]]/#1[[1]] > 30.) &, {box, logs}];
  from[j_, t_] := If[lq[[j]], Exp[Log[box[[j, 1]]] + t (Log[box[[j, 2]]] - Log[box[[j, 1]]])],
                              box[[j, 1]] + t (box[[j, 2]] - box[[j, 1]])];
  dfrom[j_, x_] := If[lq[[j]], x (Log[box[[j, 2]]] - Log[box[[j, 1]]]), box[[j, 2]] - box[[j, 1]]];
  to[j_, x_] := If[lq[[j]], (Log[x] - Log[box[[j, 1]]])/(Log[box[[j, 2]]] - Log[box[[j, 1]]]),
                            (x - box[[j, 1]])/(box[[j, 2]] - box[[j, 1]])];
  xs = N[dcSample[box[[1]], 31, logs[[1]]]]; ys = N[dcSample[box[[2]], 31, logs[[2]]]];
  tab = Flatten[Outer[{ff[#1, #2], {#1, #2}} &, xs, ys], 1];
  tab = Select[tab, NumericQ[#[[1]]] && #[[1]] < Infinity &];
  If[tab === {}, Return[{Infinity, {Missing["NotFound"], Missing["NotFound"]}}]];
  ord = SortBy[tab, First][[1 ;; Min[3, Length[tab]]]];
  g[a_?NumericQ, b_?NumericQ] := With[{val = ff[from[1, a], from[2, b]]},
    If[NumericQ[val] && val < Infinity, val, 10.^30]];
  gr[a_?NumericQ, b_?NumericQ] := With[{x = from[1, a], y = from[2, b]},
    With[{d = gg[x, y]}, If[VectorQ[d, NumericQ], d {dfrom[1, x], dfrom[2, y]}, {0., 0.}]]];
  polish[{v0_, {pa_, pb_}}] := Module[{r},
    r = Quiet[Check[If[gg === None,
      FindMinimum[{g[u, v], 0 <= u <= 1, 0 <= v <= 1}, {{u, to[1, pa]}, {v, to[2, pb]}}],
      FindMinimum[{g[u, v], 0 <= u <= 1, 0 <= v <= 1}, {{u, to[1, pa]}, {v, to[2, pb]}}, Gradient -> gr[u, v]]],
      $Failed]];
    If[MatchQ[r, {_?NumericQ, {_ -> _?NumericQ, _ -> _?NumericQ}}] && r[[1]] < v0,
       {r[[1]], {from[1, Clip[u /. r[[2]], {0, 1}]], from[2, Clip[v /. r[[2]], {0, 1}]]}}, {v0, {pa, pb}}]];
  First[SortBy[polish /@ ord, First]]];

(* the minimum of a plane of kind "sampled" (see the head of this part):
   <|"Chi2Min", "Position", "Status", "Method", "Seeds"|> *)
dcSampledMinimum[fn_String, s_Association, P_Association, name_String, origin_] := Module[
  {modelQ = TrueQ[P["ModelQ"]], box = s["Region"], sm = P["SM"], sbox, mm, r, gr = None, edgeQ, vs = s["Vars"]},
  If[!modelQ && box === None && s["Ranges"] === None,
    Print["ERROR: ", fn, " -- the chi2 of ", name, " is not a polynomial in this plane: give the ranges of ",
          "the two parameters (or \"MinimumRegion\"), in which the minimum is then searched."];
    Abort[]];
  sbox = If[box === None, N[s["Ranges"]], box];
  mm = dcSampledMin[s, P, sbox];
  If[mm === None,
    If[!modelQ,
      (* a likelihood in coefficients: a grid and a local search *)
      r = dcGridMin[P["Fun"], sbox, {False, False}];
      If[!NumericQ[r[[1]]] || r[[1]] === Infinity,
        Print["ERROR: ", fn, " -- the chi2 of ", name, " is not a real number anywhere on the grid searched."];
        Abort[]];
      Print["NOTE: ", fn, " -- ", name, ": the chi2 is not a polynomial in this plane; its minimum was searched ",
            "numerically in ", ToString[sbox, InputForm], "."];
      Return[<|"Chi2Min" -> r[[1]], "Position" -> r[[2]], "Status" -> "numerical", "Method" -> "grid and local search"|>,
             Module]];
    Print["NOTE: ", fn, " -- ", name, ": the minimum was searched numerically (no parameter of the plane in which ",
          "every rule is a polynomial and on which the high scale does not depend, or the chi2 is not a polynomial ",
          "in it)."];
    gr = If[$dcRoute === "NumericalNoGradient", None, P["GradMaker"][]];
    r = Join[dcGridMinG[P["Fun"], gr, sbox, Lookup[s, "LogQ", {False, False}]], {None, {}}],
    r = mm];
  If[modelQ,
    If[!(NumericQ[r[[1]]] && Abs[r[[1]]] < Infinity) && !(NumericQ[sm] && sm < Infinity),
      Print["ERROR: ", fn, " -- the chi2 of ", name, " is not a real number anywhere in the region searched."];
      Abort[]];
    (* the SM point is always a candidate *)
    If[NumericQ[sm] && (!NumericQ[r[[1]]] || sm <= r[[1]] + dcTieTol[sm]),
      Return[<|"Chi2Min" -> sm, "Position" -> origin, "Status" -> "ok",
               "Method" -> "SM point (no better point in the region)", "Seeds" -> r[[4]]|>, Module]]];
  (* on an edge of the region searched? (A parameter on which nothing depends has no position.) *)
  edgeQ = AnyTrue[Range[2], Function[j, NumericQ[r[[2, j]]] &&
      (Abs[r[[2, j]] - sbox[[j, 2]]] <= 10.^-7 (sbox[[j, 2]] - sbox[[j, 1]]) ||
       Abs[r[[2, j]] - sbox[[j, 1]]] <= 10.^-7 (sbox[[j, 2]] - sbox[[j, 1]]))]];
  If[edgeQ,
    Print["NOTE: ", fn, " -- ", name, ": the minimum (chi2 = ", r[[1]], " at ", ToString[vs, InputForm],
          " = ", r[[2]], ") is on the edge of the region searched, ", ToString[sbox, InputForm],
          "; it depends on that region (\"MinimumRegion\")."]];
  <|"Chi2Min" -> r[[1]], "Position" -> r[[2]], "Status" -> If[edgeQ, "edge", If[r[[3]] === None, "numerical", "ok"]],
    "Method" -> If[r[[3]] === None, "grid and local search" <> If[gr === None, "", " (with the gradient)"],
      "exact in " <> ToString[vs[[r[[3]]]], InputForm] <> ", sampled in " <> ToString[vs[[3 - r[[3]]]], InputForm]],
    "Seeds" -> r[[4]]|>];

(* the value of d (a function of two plot coordinates) at a point of a side
   of the frame: a along the normal (axis j), b along the side *)
dcSideVal[d_, j_Integer, a_, b_] := With[{v = If[j === 1, d[a, b], d[b, a]]}, If[NumericQ[v], v, Infinity]];

(* <|"Chi2Min", "Position", "Status", "Method"|> for the plane P; for a
   polynomial also "LocalMinima" and "Isolated" *)
dcMinimum[fn_String, s_Association, P_Association, name_String] := Module[
  {opt = s["Minimum"], box = s["Region"], sm = P["SM"], origin, asimovQ, r, r0, g, edgeQ, none, mm},
  none = {Missing["NotApplicable"], Missing["NotApplicable"]};
  (* (the SM point: the coefficients at 0, at any value of a parameter
     that is the high scale -- it has no position there) *)
  origin = Which[
    s["Mode"] === "coefficients",
      MapThread[If[TrueQ[#1], Missing["AnyScale"], #2] &, {Lookup[s, "ScaleVars", {False, False}], {0., 0.}}],
    s["Mode"] === "modellik", s["Origin"],          (* see dcSetupModel *)
    True, {Missing["Decoupling"], Missing["Decoupling"]}];
  If[accessorRealQ[opt],
    Return[<|"Chi2Min" -> Re[N[opt]], "Position" -> none, "Status" -> "ok", "Method" -> "given"|>]];
  If[!(NumericQ[sm] && sm < Infinity) && (opt === "SM"),
    Print["ERROR: ", fn, " -- \"Minimum\" -> \"SM\": the chi2 of ", name,
          " is not a real number with the coefficients at 0."];
    Abort[]];
  If[opt === "SM",
    Return[<|"Chi2Min" -> sm, "Position" -> origin, "Status" -> "ok", "Method" -> "SM point"|>]];
  (* Asimov data: chi2 >= 0 and chi2 = 0 (to 1e-8) with all coefficients
     at 0. Used where the minimum would otherwise be searched
     numerically; a polynomial plane is solved exactly instead. *)
  asimovQ = P["Kind"] =!= "polynomial" && NumericQ[sm] && Abs[sm] < 10.^-8 &&
    (s["Mode"] === "model" || s["Mode"] === "modellik" || box === None ||
     (box[[1, 1]] <= 0 <= box[[1, 2]] && box[[2, 1]] <= 0 <= box[[2, 2]]));
  If[asimovQ,
    Return[<|"Chi2Min" -> sm, "Position" -> origin, "Status" -> "ok",
             "Method" -> "SM point (chi2 = 0 there to 1e-8)"|>]];
  Which[
    (* "Region" -> "SM": the level counted on the SM side, for a polynomial of degree 3 or more
       (of degree 2 or less the two rules coincide, and the calculation of "Global" is used) *)
    P["Kind"] === "polynomial" && s["Mode"] === "coefficients" && s["RefRule"] === "SM" && box === None &&
      dcTotalDegree[P["Poly"], P["XY"]] > 2,
      r = r0 = dcSMRegion[fn, s, P, name];
      g = If[r0["Status"] === "no minimum", None, dcPolyMin[P["Poly"], P["XY"], None]];
      (* "Global" gives this reference (the same value to 1e-9 (1 + |value|), its position joined to the
         SM-side minimum below the level): its result is returned unchanged, so that a plane on
         which the rule changes nothing, and its figure, are the same. Its ranges for DeltaChi2Plot too, when no
         patch outside C0 lies below the level *)
      If[AssociationQ[g] && dcSameRef[r0, g],
        If[g["Status"] === "numerical",
          Print["NOTE: ", fn, " -- ", name, ": a local search gave a lower chi2 than the stationary points found; ",
                "its value is used."]];
        Return[<|"Chi2Min" -> g["Value"], "Position" -> g["Position"], "Status" -> g["Status"], "Method" -> g["Method"],
          "LocalMinima" -> g["LocalMinima"], "Isolated" -> g["Isolated"], "RegionRule" -> "SM",
          "OtherMinima" -> r0["OtherMinima"], "C0Data" -> If[r0["OtherMinima"] === {}, None, r0["C0Data"]]|>, Module]];
      If[r["Status"] === "no minimum",
        If[s["Ranges"] === None,
          Print["ERROR: ", fn, " -- no minimum of the chi2 of ", name, " was found on the SM side of this plane (it ",
                "keeps decreasing towards infinity from the SM point, below chi2(SM) + \"DeltaChi2\"): give the ranges ",
                "of the two parameters, or \"MinimumRegion\"; the minimum is then taken there."];
          Abort[]];
        r = dcPolyMin[P["Poly"], P["XY"], N[s["Ranges"]]];
        Print["NOTE: ", fn, " -- ", name, ": no minimum of the chi2 was found on the SM side of this plane (it keeps ",
              "decreasing towards infinity from the SM point); its minimum in the ranges given, ",
              ToString[N[s["Ranges"]], InputForm], ", is used (chi2 = ", r["Value"], " at ", r["Position"], ")."]];
      (* a figure without ranges would take them from the machine polynomial around a reference at which it is
         not reliable (a direction the data do not constrain: the reference lies far out): ranges are asked for *)
      If[fn === "DeltaChi2Plot" && s["Ranges"] === None && r0["Status"] =!= "no minimum" &&
         dcExpandedNote[P, r["Value"], r["Position"] /. _Missing -> 0.] =!= {},
        Print["ERROR: ", fn, " -- ", name, ": the reference minimum on the SM side (chi2 = ", dcFmt[r["Value"]], " at ",
              dcFmt[r["Position"] /. _Missing -> 0.], ") lies where the polynomial of the plane in machine numbers is not ",
              "reliable (the data do not constrain a direction of this plane), so the ranges of a figure cannot be chosen: ",
              "give the ranges of the two parameters."];
        Abort[]];
      Scan[Print["NOTE: ", fn, " -- ", name, ": ", #] &, Lookup[r0, "Notes", {}]];
      <|"Chi2Min" -> r["Value"], "Position" -> r["Position"], "Status" -> r["Status"], "Method" -> r["Method"],
        "LocalMinima" -> r0["LocalMinima"], "Isolated" -> r0["Isolated"], "RegionRule" -> "SM",
        "OtherMinima" -> If[r0["Status"] === "no minimum", Missing["NotApplicable"], r0["OtherMinima"]],
        "C0Data" -> If[r0["Status"] === "no minimum", None, r0["C0Data"]]|>,
    P["Kind"] === "polynomial",
      r = r0 = dcPolyMin[P["Poly"], P["XY"], box];
      (* a plane of coefficients with quadratic terms: the global minimum of the exact polynomial (dcGlobalMin) *)
      If[box === None && s["Mode"] === "coefficients" && dcTotalDegree[P["Poly"], P["XY"]] > 2,
        r = r0 = dcGlobalMin[fn, s, P, name, r]];
      If[r["Status"] === "no minimum",
        If[s["Ranges"] === None,
          Print["ERROR: ", fn, " -- no minimum of the chi2 of ", name, " was found in this plane (it keeps ",
                "decreasing towards infinity, or only saddle points were found): give the ranges of the two ",
                "parameters, or \"MinimumRegion\"; the minimum is then taken there."];
          Abort[]];
        r = dcPolyMin[P["Poly"], P["XY"], N[s["Ranges"]]];
        Print["NOTE: ", fn, " -- ", name, ": no minimum of the chi2 was found in this plane (it keeps decreasing ",
              "towards infinity, or only saddle points were found); its minimum in the ranges given, ",
              ToString[N[s["Ranges"]], InputForm], ", is used (chi2 = ", r["Value"], " at ", r["Position"], ")."]];
      If[r["Status"] === "numerical",
        Print["NOTE: ", fn, " -- ", name, ": a local search gave a lower chi2 than the stationary points found; ",
              "its value is used."]];
      <|"Chi2Min" -> r["Value"], "Position" -> r["Position"], "Status" -> r["Status"], "Method" -> r["Method"],
        "LocalMinima" -> If[box === None, r0["LocalMinima"], None],
        "Isolated" -> If[box === None, r0["Isolated"], None]|>,
    P["Kind"] === "numerical",
      If[box === None && s["Ranges"] === None,
        Print["ERROR: ", fn, " -- the chi2 of ", name, " is not a polynomial in this plane: give the ranges of ",
              "the two parameters (or \"MinimumRegion\"), in which the minimum is then searched."];
        Abort[]];
      r = dcGridMin[P["Fun"], If[box === None, N[s["Ranges"]], box], {False, False}];
      If[!NumericQ[r[[1]]] || r[[1]] === Infinity,
        Print["ERROR: ", fn, " -- the chi2 of ", name, " is not a real number anywhere on the grid searched."];
        Abort[]];
      Print["NOTE: ", fn, " -- ", name, ": the chi2 is not a polynomial in this plane; its minimum was searched ",
            "numerically in ", ToString[If[box === None, s["Ranges"], box], InputForm], "."];
      <|"Chi2Min" -> r[[1]], "Position" -> r[[2]], "Status" -> "numerical", "Method" -> "grid and local search"|>,
    (* model likelihoods, and a symbolic high scale as a parameter of the plane *)
    P["Kind"] === "sampled", dcSampledMinimum[fn, s, P, name, origin],
    True,
      mm = dcModelMin[s, P];
      r = If[mm === None,
        Print["NOTE: ", fn, " -- ", name, ": the minimum of the model was searched numerically (the map is not ",
              "a polynomial in either parameter, or not real in part of the region, or the chi2 is not a ",
              "polynomial in the coefficients",
              If[TrueQ[Lookup[P, "ProfileIll", False]], ", or the minimum over the profiled variables cannot be " <>
                "written as a polynomial in machine numbers", ""], ")."];
        Append[dcGridMin[P["Fun"], box, {False, False}], None],
        mm];
      If[!(NumericQ[r[[1]]] && Abs[r[[1]]] < Infinity) && !(NumericQ[sm] && sm < Infinity),
        Print["ERROR: ", fn, " -- the chi2 of ", name, " is not a real number anywhere in the region searched."];
        Abort[]];
      If[NumericQ[sm] && (!NumericQ[r[[1]]] || sm <= r[[1]] + dcTieTol[sm]),
        (* nothing in the region is better than the decoupling limit *)
        <|"Chi2Min" -> sm, "Position" -> origin, "Status" -> "ok",
          "Method" -> "SM point (no better point in the region)"|>,
        (* on an edge of the region? (A parameter on which nothing depends has no position.) *)
        edgeQ = AnyTrue[Range[2], Function[j, NumericQ[r[[2, j]]] &&
            (Abs[r[[2, j]] - box[[j, 2]]] <= 10.^-7 (box[[j, 2]] - box[[j, 1]]) ||
             Abs[r[[2, j]] - box[[j, 1]]] <= 10.^-7 (box[[j, 2]] - box[[j, 1]]))]];
        If[edgeQ,
          Print["NOTE: ", fn, " -- ", name, ": the minimum (chi2 = ", r[[1]], " at ", ToString[s["Vars"], InputForm],
                " = ", r[[2]], ") is on the edge of the region searched, ", ToString[box, InputForm],
                "; it depends on that region (\"MinimumRegion\")."]];
        <|"Chi2Min" -> r[[1]], "Position" -> r[[2]], "Status" -> If[edgeQ, "edge", If[mm === None, "numerical", "ok"]],
          "Method" -> If[mm === None, "grid and local search",
            "exact in " <> ToString[s["Vars"][[r[[3]]]], InputForm] <> ", sampled in " <>
              ToString[s["Vars"][[3 - r[[3]]]], InputForm]]|>]]];

(* the regions: one per likelihood, then the combination *)
dcRegions[fn_String, s_Association] := Block[{$dcPartCache = <||>}, dcRegions0[fn, s]];
dcRegions0[fn_String, s_Association] := Module[{n = Length[s["Liks"]], sets, e, k},
  sets = Join[Table[{{k}, s["Names"][[k]]}, {k, n}], If[s["Combine"], {{Range[n], "Combination"}}, {}]];
  Table[Module[{P = dcPlane[fn, s, e[[1]]], M},
      M = If[P["Depends"] === {False, False}, dcFlatMinimum[fn, s, P, e[[2]]], dcMinimum[fn, s, P, e[[2]]]];
      <|"Name" -> e[[2]], "Plane" -> P, "Min" -> M|>], {e, sets}]];

(* a plane on which the chi2 does not depend on either parameter: a given
   "Minimum" (a number, or "SM") is used as given; otherwise the constant
   value of the plane, or on a plane of model parameters the SM point when
   it is lower (it is always a candidate there). (The SM value alone, with
   the other parameters fixed away from it, could give a negative Delta
   chi2 everywhere.) *)
dcFlatMinimum[fn_String, s_Association, P_Association, name_String] := Module[
  {opt = s["Minimum"], sm = P["SM"], nd = {Missing["NoDependence"], Missing["NoDependence"]}, c, origin},
  origin = If[s["Mode"] === "modellik", s["Origin"], {Missing["Decoupling"], Missing["Decoupling"]}];
  If[accessorRealQ[opt],
    Return[<|"Chi2Min" -> Re[N[opt]], "Position" -> nd, "Status" -> "no dependence", "Method" -> "given"|>]];
  If[opt === "SM",
    If[!(NumericQ[sm] && sm < Infinity),
      Print["ERROR: ", fn, " -- \"Minimum\" -> \"SM\": the chi2 of ", name,
            " is not a real number with the coefficients at 0."];
      Abort[]];
    Return[<|"Chi2Min" -> sm, "Position" -> If[s["Mode"] === "coefficients", nd, origin],
             "Status" -> "no dependence", "Method" -> "SM point"|>]];
  c = If[s["Ranges"] === None, sm, Quiet[P["Fun"] @@ (Mean /@ N[s["Ranges"]])]];
  If[!(NumericQ[c] && c < Infinity), c = sm];
  If[MemberQ[{"model", "modellik"}, s["Mode"]] && NumericQ[sm] && sm < c,
    <|"Chi2Min" -> sm, "Position" -> origin, "Status" -> "no dependence", "Method" -> "SM point (constant plane above it)"|>,
    <|"Chi2Min" -> c, "Position" -> nd, "Status" -> "no dependence", "Method" -> "constant"|>]];

dcParse[fn_String, args_List] := Which[
  MatchQ[args, {_?dcRangeQ, _?dcRangeQ}], {First /@ args, N[Rest /@ args]},
  MatchQ[args, {_?dcPairQ}], {First[args], None},
  True,
    Print["ERROR: ", fn, " -- expected ", fn, "[lik or {liks}, {v1, min, max}, {v2, min, max}, opts] or ", fn,
          "[lik or {liks}, {v1, v2}, opts] (min < max, real numbers); got ",
          ToString[Short[InputForm[args], 3]], "."];
    Abort[]];

DeltaChi2[lik_?boundsLikQ, rest___] := Replace[DeltaChi2[{lik}, rest], {x_} :> x];
DeltaChi2[liks : {__?boundsLikQ}, spec__?dcSpecQ, opts : OptionsPattern[]] /;
  checkOptionNames[DeltaChi2, Hold[{opts}], Keys[Options[DeltaChi2]]] := Module[{vars, ranges, s, r},
  {vars, ranges} = dcParse["DeltaChi2", {spec}];
  s = dcSetup["DeltaChi2", liks, vars, ranges,
        Association[(# -> OptionValue[#]) & /@ Keys[Options[DeltaChi2]]]];
  Table[With[{P = r["Plane"], M = r["Min"]},
      <|"Likelihood" -> r["Name"], "Variables" -> vars,
        "DeltaChi2" -> If[KeyExistsQ[P, "ExprMaker"], P["ExprMaker"][], P["Expr"]] - M["Chi2Min"],
        "Function" -> With[{f = P["Fun"], m = M["Chi2Min"]},
            Function[{x, y}, If[NumericQ[x] && NumericQ[y], f[N[x], N[y]] - m, Indeterminate]]],
        "Chi2Min" -> M["Chi2Min"], "Minimum" -> M["Position"], "Chi2SM" -> P["SM"],
        "Status" -> M["Status"], "Method" -> M["Method"],
        (* the rule of "Region" used: "SM" or "Global" on a plane of coefficients whose chi2 is a polynomial and
           whose minimum is searched (no "Minimum", no "MinimumRegion"); elsewhere it has no effect *)
        "Region" -> dcRegionUsed[s, P],
        (* "SM": the local minima found outside C0 below the reference plus the largest level ({chi2, position});
           allowed patches away from the SM side *)
        "OtherMinima" -> Lookup[M, "OtherMinima", Missing["NotApplicable"]],
        (* with "Profile": the variables minimized over at every point of the plane *)
        If[OptionValue["Profile"] =!= None, "Profile" -> Lookup[P, "Profile", {}], Nothing]|>],
    {r, dcRegions["DeltaChi2", s]}]];
dcRegionUsed[s_Association, P_Association] :=
  If[P["Kind"] === "polynomial" && s["Mode"] === "coefficients" && s["Minimum"] === Automatic && s["Region"] === None &&
     P["Depends"] =!= {False, False}, s["RefRule"], Missing["NotApplicable"]];
DeltaChi2[args___] := (
  Print["ERROR: DeltaChi2 -- expected DeltaChi2[lik or {liks}, {v1, v2}, opts] or DeltaChi2[lik or {liks}, ",
        "{v1, min, max}, {v2, min, max}, opts]; got arguments with heads ", ToString[Head /@ {args}, InputForm], "."];
  Abort[]);

(* ---------- the figure ---------- *)

(* the closed contour lines of d = level in the panel, in plot
   coordinates. Outside the panel the function rises linearly from its
   value on the edge, so that a region leaving the panel is closed just
   outside it; "Fill" has those points moved onto the edge, "Stroke"
   the pieces inside. d: a function of two plot coordinates, or
   {"Polynomial", expression, {X, Y}, {logX, logY}} with the expression
   in the two parameters themselves; ContourPlot then compiles the whole
   function, which is several times faster. *)
dcTrace[d_, levels_List, panel_, boxIn_, pp_, mr_] := Module[
  {dd = d, U0, U1, V0, V1, wu, wv, eu, ev, lmax = Max[levels], u, v, box, cp, lines, one, edgePoint, inP, inS,
   proj, cross, parts, trace, linesOf, byLevel, gExpr, g, out, val, onEdge, falseQ},
  {{U0, U1}, {V0, V1}} = panel;
  (* the function reaches the level within one width w outside the
     panel; the traced box extends four widths, at least three cells of
     the first grid: ContourPlot drops a contour in its outermost cells *)
  wu = Max[0.02, 0.75/(pp - 1)] (U1 - U0); wv = Max[0.02, 0.75/(pp - 1)] (V1 - V0);
  box = {{Max[boxIn[[1, 1]], U0 - 4 wu], Min[boxIn[[1, 2]], U1 + 4 wu]},
         {Max[boxIn[[2, 1]], V0 - 4 wv], Min[boxIn[[2, 2]], V1 + 4 wv]}};
  (* dd, not d: a function put literally into this definition would have
     its own parameters replaced by the pattern variables *)
  g[pu_?NumericQ, pv_?NumericQ] := Module[{ac = Clip[pu, {U0, U1}], bc = Clip[pv, {V0, V1}], out, dv},
    out = Max[Abs[pu - ac]/wu, Abs[pv - bc]/wv];
    dv = dd[ac, bc];
    If[!(NumericQ[dv] && Abs[dv] < 10.^30), dv = 10.^3 lmax];
    dv + (lmax + Abs[dv]) out];
  gExpr = If[MatchQ[d, {"Polynomial", _, {_, _}, {_, _}}],
    Module[{uc = Clip[u, {U0, U1}], vc = Clip[v, {V0, V1}], dv},
      dv = HornerForm[N[d[[2]]], d[[3]]] /.
        {d[[3, 1]] -> If[d[[4, 1]], 10.^uc, uc], d[[3, 2]] -> If[d[[4, 2]], 10.^vc, vc]};
      dv + (lmax + Abs[dv]) Max[Abs[u - uc]/wu, Abs[v - vc]/wv]],
    g[u, v]];
  (* Where the region leaves the panel, the traced line runs just outside
     it, but its points can fall a fraction of a cell inside (the
     function has a kink on the edge). A point counts as inside only
     beyond a margin of 0.4 refined cells; the outline is the inside
     pieces, each continued to the edge, and the filled shape has every
     other point moved onto the edge. *)
  eu = Max[0.002, 0.4 (1 + 8 wu/(U1 - U0))/((pp - 1) 2^mr)] (U1 - U0);
  ev = Max[0.002, 0.4 (1 + 8 wv/(V1 - V0))/((pp - 1) 2^mr)] (V1 - V0);
  inP[{a_, b_}] := U0 <= a <= U1 && V0 <= b <= V1;
  inS[{a_, b_}] := U0 + eu < a < U1 - eu && V0 + ev < b < V1 - ev;
  (* onto the edge of the panel: the nearest edge for a point inside it *)
  proj[{a_, b_}] := If[U0 < a < U1 && V0 < b < V1,
    With[{k = First[Ordering[{(a - U0)/(U1 - U0), (U1 - a)/(U1 - U0), (b - V0)/(V1 - V0), (V1 - b)/(V1 - V0)}, 1]]},
      {{U0, b}, {U1, b}, {a, V0}, {a, V1}}[[k]]],
    {Clip[a, {U0, U1}], Clip[b, {V0, V1}]}];
  (* where the segment from p (inside) to q (outside) leaves the panel *)
  cross[p_, q_] := Module[{f = 1.},
    If[q[[1]] > U1, f = Min[f, (U1 - p[[1]])/(q[[1]] - p[[1]])]];
    If[q[[1]] < U0, f = Min[f, (U0 - p[[1]])/(q[[1]] - p[[1]])]];
    If[q[[2]] > V1, f = Min[f, (V1 - p[[2]])/(q[[2]] - p[[2]])]];
    If[q[[2]] < V0, f = Min[f, (V0 - p[[2]])/(q[[2]] - p[[2]])]];
    p + f (q - p)];
  (* the value of the function in plot coordinates (for the ends on the frame) *)
  val = If[MatchQ[d, {"Polynomial", _, {_, _}, {_, _}}],
    With[{hf = HornerForm[N[d[[2]]], d[[3]]], xs = d[[3]], lg = d[[4]]},
      Function[{a, b}, Quiet[hf /. {xs[[1]] -> If[lg[[1]], 10.^a, a], xs[[2]] -> If[lg[[2]], 10.^b, b]}]]],
    Function[{a, b}, Quiet[dd[a, b]]]];
  (* a point on the frame moved along its edge to where the function crosses the level, within 3 refined cells (the
     crossing of a traced segment with the frame is not on the contour: the traced function has a kink on the frame, and
     the ends of outlines could be off by up to 0.19 in chi2 at 100 points). The point
     is kept where no crossing is bracketed. *)
  onEdge[e_, lev_] := Module[{k, t0, T, h, ts, fs, sgn, br, a, b, fa, m, fm},
    k = Which[Abs[e[[1]] - U0] <= 10.^-9 (U1 - U0), {1, U0}, Abs[e[[1]] - U1] <= 10.^-9 (U1 - U0), {1, U1},
              Abs[e[[2]] - V0] <= 10.^-9 (V1 - V0), {2, V0}, Abs[e[[2]] - V1] <= 10.^-9 (V1 - V0), {2, V1}, True, None];
    If[k === None, Return[e, Module]];
    {t0, T} = If[k[[1]] === 1, {e[[2]], {V0, V1}}, {e[[1]], {U0, U1}}];
    h = 3 (T[[2]] - T[[1]])/((pp - 1) 2^mr);
    ts = Union[Clip[t0 + h Range[-6, 6]/6, T]];
    fs = Map[With[{x = If[k[[1]] === 1, val[k[[2]], #], val[#, k[[2]]]]}, If[NumericQ[x] && Abs[x] < Infinity, Re[N[x]] - lev, Infinity]] &, ts];
    sgn = Sign[fs];
    br = Select[Range[Length[ts] - 1], sgn[[#]] sgn[[# + 1]] < 0 && Abs[fs[[#]]] < Infinity && Abs[fs[[# + 1]]] < Infinity &];
    If[br === {}, Return[e, Module]];
    br = First[SortBy[br, Abs[(ts[[#]] + ts[[# + 1]])/2 - t0] &]];
    {a, b} = ts[[{br, br + 1}]]; fa = fs[[br]];
    Do[m = (a + b)/2; fm = With[{x = If[k[[1]] === 1, val[k[[2]], m], val[m, k[[2]]]]}, If[NumericQ[x], Re[N[x]] - lev, Infinity]];
      If[Sign[fm] === Sign[fa], a = m; fa = fm, b = m], {45}];
    If[k[[1]] === 1, {k[[2]], (a + b)/2}, {(a + b)/2, k[[2]]}]];
  (* Where the region runs out of the panel the line is traced just outside the frame, and one or two of its points can
     fall inside by more than the margin of inS: they would be drawn as a piece of outline, a mark on the frame.
     falseQ[n, {a, b}, lev]: is the piece of n points between its ends a, b on the
     frame such a mark? At most two points, no end above the level, and either an end below it (inside the region: no
     contour reaches the frame there) or both ends at one and the same crossing. A contour that cuts a corner has two
     different ends on the level. Only the outline leaves the mark out; the filled shape is as traced. *)
  falseQ[n_, ends : {a_, b_}, lev_] := n <= 2 && With[{tol = 10.^-6 (1 + Abs[lev]),
      fe = With[{f = val[#[[1]], #[[2]]]}, If[NumericQ[f], Re[N[f]], Infinity]] & /@ ends},
    Max[fe] <= lev + tol && (Min[fe] < lev - tol || Max[Abs[(a - b)/{U1 - U0, V1 - V0}]] < 10.^-6)];
  (* the end of an inside piece: p its last point, q the next point of the line (in the margin or outside) *)
  edgePoint[p_, q_, lev_] := onEdge[Which[
    !inP[q], cross[p, q],
    !inP[p + 50. (q - p)], cross[p, p + 50. (q - p)],
    True, proj[q]], lev];
  (* one closed line -> {the line of the filled shape, the pieces of outline} *)
  one[line_, lev_] := Module[{pts = Most[line], n, in, k0, segs, fill = {}, strokes = {}, prev, next, r, a, b, i},
    n = Length[pts];
    in = inS /@ pts;
    Which[
      And @@ in, {line, {line}},
      !Or @@ in, {proj /@ line, {}},
      True,
        (* start with an inside point that follows an outside one *)
        k0 = First[Select[Range[n], in[[#]] && !in[[Mod[# - 2, n] + 1]] &]];
        pts = RotateLeft[pts, k0 - 1]; in = RotateLeft[in, k0 - 1];
        segs = Split[Transpose[{pts, in}], #1[[2]] === #2[[2]] &][[All, All, 1]];   (* inside, outside, inside, ... *)
        Do[
          r = segs[[i]];
          prev = Last[segs[[If[i === 1, Length[segs], i - 1]]]];
          next = First[segs[[i + 1]]];
          a = edgePoint[First[r], prev, lev]; b = edgePoint[Last[r], next, lev];
          If[!falseQ[Length[r], {a, b}, lev], AppendTo[strokes, Join[{a}, r, {b}]]];
          fill = Join[fill, {a}, r, {b}, proj /@ segs[[i + 1]]],
          {i, 1, Length[segs] - 1, 2}];
        {Append[fill, First[fill]], strokes}]];
  trace[levs_List] := Quiet[ContourPlot[Evaluate[gExpr], {u, box[[1, 1]], box[[1, 2]]}, {v, box[[2, 1]], box[[2, 2]]},
      Contours -> levs, ContourShading -> None, PlotPoints -> pp, MaxRecursion -> mr, Exclusions -> None]];
  linesOf[x_] := Cases[x, Line[p_ /; MatrixQ[p, NumericQ]] :> p, Infinity];
  (* all levels in one pass: ContourPlot labels each contour with its
     level. If the labels cannot be matched to the levels one to one,
     one pass per level. *)
  out = CheckAbort[
  byLevel = If[Length[levels] === 1, {linesOf[Normal[trace[levels]]]},
    Module[{tagged = Cases[Normal[trace[levels]], Tooltip[x_, l_] :> {l, linesOf[x]}, Infinity], near, k, lev},
      near = If[AllTrue[tagged[[All, 1]], NumericQ],
        First[Ordering[Abs[levels - #], 1]] & /@ tagged[[All, 1]], {}];
      If[tagged =!= {} && Length[near] === Length[tagged] &&
         AllTrue[MapThread[Abs[#1 - levels[[#2]]] <= 0.01 levels[[#2]] &, {tagged[[All, 1]], near}], TrueQ] &&
         Min[Abs[Differences[levels]]] > 0.05 Max[levels],
        Table[Join @@ Pick[tagged[[All, 2]], near, k], {k, Length[levels]}],
        Table[linesOf[Normal[trace[{lev}]]], {lev, levels}]]]];
  MapThread[Function[{lev, found},
      lines = Select[found, Length[#] >= 4 &];
      (* an open line (only on the edge of the traced box) is closed by a straight piece *)
      lines = If[Norm[First[#] - Last[#]] > 0, Append[#, First[#]], #] & /@ lines;
      parts = one[#, lev] & /@ lines;
      <|"Level" -> lev, "Fill" -> parts[[All, 1]], "Stroke" -> Join @@ parts[[All, 2]]|>],
    {levels, byLevel}],
  (* an abort: the same cleanup as below, then the abort goes on *)
  gExpr =.; Remove[one, edgePoint, inP, inS, proj, cross, trace, linesOf, g, onEdge, falseQ]; Abort[]];
  gExpr =.;   (* it holds g[u, v] *)
  Remove[one, edgePoint, inP, inS, proj, cross, trace, linesOf, g, onEdge, falseQ];
  out];

(* is the point inside the shape made of these closed lines (even-odd rule)? *)
dcInsideQ[lines_List, {px_, py_}] := OddQ[Total[Function[pts,
    Module[{x1 = pts[[;; -2, 1]], y1 = pts[[;; -2, 2]], x2 = pts[[2 ;;, 1]], y2 = pts[[2 ;;, 2]], sel},
      sel = Flatten[Position[MapThread[(#1 > py) =!= (#2 > py) &, {y1, y2}], True, {1}, Heads -> False]];
      Count[sel, k_ /; px < x1[[k]] + (py - y1[[k]]) (x2[[k]] - x1[[k]])/(y2[[k]] - y1[[k]])]]] /@
  Select[lines, Length[#] >= 4 &]]];

(* the intervals of [a, b] on which a polynomial in one variable
   (coefficients lowest power first) is negative *)
dcUniAllowed[clIn_List, {a_, b_}] := Module[{cl = SetPrecision[clIn, 40], z = \[FormalZ], p, sols, cuts},
  While[Length[cl] > 1 && Last[cl] == 0, cl = Most[cl]];
  p = cl . z^Range[0, Length[cl] - 1];
  sols = If[Length[cl] > 1, Quiet[NSolve[p == 0, z, WorkingPrecision -> 40]], {}];
  cuts = Union[{a, b}, If[MatchQ[sols, {{_Rule} ..}],
     Select[Re /@ Select[z /. sols, dcNearReal], a < # < b &], {}]];
  N[Select[Partition[cuts, 2, 1], (p /. z -> Mean[#]) < 0 &]]];

(* The lines of one region: per level <|"Level", "Fill", "Stroke"|>, and
   the points known to be allowed that the drawn shape does not contain
   (plot coordinates).

   What is known without tracing: every isolated local minimum of the
   chi2 below the level is an allowed point (seeds: polynomial planes),
   and so is the minimum found for a plane that is not a polynomial. A
   bounded piece of the region contains such a minimum. After the first
   trace each seed must lie inside the drawn shape; one that does not is
   traced again in a box of its own, sized from the curvature there.
   For a polynomial the bounding box of the region is used for the first
   trace only if it is certified: the chi2 stays above the level on the
   sides of the box (exact minimum of a polynomial in one variable), on
   the frame outside it, and no seed lies outside it. Where the chi2 is
   below the level on the frame and the region reaches in by more than
   the margin of dcTrace, the shape must contain a point of it; a part
   that does not (a spike thinner than the grid, an island cut by the
   frame) is traced again too. All of this is done for every level.
   What is still not inside a shape is returned, for a NOTE.
   Not covered: a piece of the region whose minima are not isolated
   points (a closed valley) and that the first trace misses. *)
dcRegionLines[P_Association, m_, levels_List, panel_, logQ_List, toPlot_List, fromPlot_List, pp_, mr_,
              seedsData_, minPos_] := Module[
  {polyQ = P["Kind"] === "polynomial", f = P["Fun"], lmax = First[levels], d, dpoly, X, Y, arg, inPanel,
   seeds, box, bb, tr, covered, missing = {}, hw, retrace, certified, clip, sideMin, full, sizes, margin, np,
   memo = <||>, i, j, li, q, w},
  full = {{-Infinity, Infinity}, {-Infinity, Infinity}};
  sizes = (#[[2]] - #[[1]]) & /@ panel;
  d = Function[{pa, pb}, f[fromPlot[[1]][pa], fromPlot[[2]][pb]] - m];
  (* a plane of kind "sampled": a call costs 0.3 to 1.5 ms and the trace asks for a third of its points more than
     once (the points outside the panel are those of its edge): each point is computed once (the same numbers) *)
  If[P["Kind"] === "sampled",
    d = With[{d0 = d}, Function[{pa, pb}, With[{v = memo[{pa, pb}]}, If[MissingQ[v], memo[{pa, pb}] = d0[pa, pb], v]]]]];
  If[polyQ, dpoly = P["Poly"] - m; {X, Y} = P["XY"]];
  arg = If[polyQ, {"Polynomial", dpoly, {X, Y}, logQ}, d];
  inPanel[{a_, b_}] := panel[[1, 1]] < a < panel[[1, 2]] && panel[[2, 1]] < b < panel[[2, 2]];
  clip[bx_] := MapThread[{Max[#1[[1]], #2[[1]]], Min[#1[[2]], #2[[2]]]} &, {bx, panel}];
  (* the minimum of chi2 - chi2min on a segment parallel to an axis
     (plot coordinates): exact for a polynomial, sampled otherwise *)
  sideMin[j_Integer, at_, {lo_, hi_}] := Which[
    hi <= lo, Infinity,
    polyQ,
      With[{cl = If[j === 1, CoefficientList[dpoly /. X -> SetPrecision[fromPlot[[1]][at], 40], Y],
                             CoefficientList[dpoly /. Y -> SetPrecision[fromPlot[[2]][at], 40], X]],
            k = 3 - j},
        First[dcUniMin[cl, Sort[fromPlot[[k]] /@ {lo, hi}]]]],
    True, Min[Table[With[{v = If[j === 1, d[at, w], d[w, at]]}, If[NumericQ[v], v, Infinity]],
                    {w, Subdivide[lo, hi, 60]}]]];
  (* the seeds, in plot coordinates, inside the panel and below the level *)
  seeds = Which[
    polyQ && ListQ[seedsData],
      Select[seedsData, (!logQ[[1]] || #[[1]] > 0) && (!logQ[[2]] || #[[2]] > 0) &],
    (* the minima of the samples, and the minimum *)
    P["Kind"] === "sampled" && ListQ[seedsData],
      Select[Join[seedsData, If[VectorQ[minPos, NumericQ], {minPos}, {}]],
             VectorQ[#, NumericQ] && (!logQ[[1]] || #[[1]] > 0) && (!logQ[[2]] || #[[2]] > 0) &],
    VectorQ[minPos, NumericQ], {minPos},
    True, {}];
  seeds = Function[q, {toPlot[[1]][q[[1]]], toPlot[[2]][q[[2]]]}] /@ seeds;
  seeds = Select[seeds, inPanel[#] && TrueQ[d @@ # < lmax (1 - 10.^-9)] &];
  (* a box is free of the region on its sides (those inside the panel) *)
  certified[bx_, frameToo_, lev_] := Module[{c = clip[bx]},
    c[[1, 1]] < c[[1, 2]] && c[[2, 1]] < c[[2, 2]] &&
    (!frameToo || AllTrue[seeds, bx[[1, 1]] < #[[1]] < bx[[1, 2]] && bx[[2, 1]] < #[[2]] < bx[[2, 2]] &]) &&
    AllTrue[{1, 2}, Function[i,
      (!(panel[[1, 1]] < bx[[1, i]] < panel[[1, 2]]) || sideMin[1, bx[[1, i]], c[[2]]] >= lev) &&
      (!(panel[[2, 1]] < bx[[2, i]] < panel[[2, 2]]) || sideMin[2, bx[[2, i]], c[[1]]] >= lev)]] &&
    (!frameToo ||
      (* the frame outside the box *)
      AllTrue[{1, 2}, Function[i,
        (* left and right sides of the frame *)
        If[If[i === 1, bx[[1, 1]] <= panel[[1, 1]], bx[[1, 2]] >= panel[[1, 2]]],
          sideMin[1, panel[[1, i]], {panel[[2, 1]], c[[2, 1]]}] >= lev &&
          sideMin[1, panel[[1, i]], {c[[2, 2]], panel[[2, 2]]}] >= lev,
          sideMin[1, panel[[1, i]], panel[[2]]] >= lev] &&
        If[If[i === 1, bx[[2, 1]] <= panel[[2, 1]], bx[[2, 2]] >= panel[[2, 2]]],
          sideMin[2, panel[[2, i]], {panel[[1, 1]], c[[1, 1]]}] >= lev &&
          sideMin[2, panel[[2, i]], {c[[1, 2]], panel[[1, 2]]}] >= lev,
          sideMin[2, panel[[2, i]], panel[[1]]] >= lev]]])];
  (* the first trace *)
  box = full;
  If[polyQ && !Or @@ logQ && ListQ[seedsData],
    bb = dcBBox[dpoly, {X, Y}, lmax];
    If[FreeQ[bb, None],
      box = {#[[1]] - 0.08 (#[[2]] - #[[1]]), #[[2]] + 0.08 (#[[2]] - #[[1]])} & /@ bb;
      If[!certified[box, True, lmax], box = full]]];
  tr = dcTrace[arg, levels, panel, box, pp, mr];
  covered[li_, q_] := dcInsideQ[tr[[li]]["Fill"], q];
  (* A known allowed point q that is not inside the shape drawn for a
     level: the piece around it is traced again, for that level, in a
     box of its own. The box starts with half-widths h and grows until
     its sides are free of the region (so that it holds whole pieces:
     their lines can then replace those already drawn there); the grid
     is refined up to four times. *)
  hw[q_, lev_] := Module[{h},
    h = If[polyQ && !Or @@ logQ,
      With[{hm = N[{{D[dpoly, {X, 2}], D[D[dpoly, X], Y]}, {D[D[dpoly, X], Y], D[dpoly, {Y, 2}]}} /.
                   {X -> q[[1]], Y -> q[[2]]}]},
        If[dcKind[hm] === "minimum", 1.5 Sqrt[2 lev Diagonal[Inverse[hm]]], sizes/40.]],
      sizes/40.];
    MapThread[Min, {h, sizes}]];
  retrace[q_, h0_, li_] := Module[{lev = levels[[li]], h = h0, bx, trL, found = False, in, tol},
    Do[
      bx = Transpose[{q - h, q + h}];
      If[certified[bx, False, lev], Break[]];
      h = MapThread[Min, {2.5 h, 2. sizes}], {14}];
    If[!certified[bx, False, lev], Return[False]];
    Do[
      trL = First[dcTrace[arg, {lev}, panel, bx, np, mr]];
      If[dcInsideQ[trL["Fill"], q], found = True; Break[]],
      {np, Min[#, 320] & /@ {pp, 2 pp, 4 pp}}];
    If[found,
      tol = 0.01 (bx[[All, 2]] - bx[[All, 1]]);
      in[line_] := AllTrue[line, bx[[1, 1]] - tol[[1]] <= #[[1]] <= bx[[1, 2]] + tol[[1]] &&
                                  bx[[2, 1]] - tol[[2]] <= #[[2]] <= bx[[2, 2]] + tol[[2]] &];
      tr[[li]] = <|"Level" -> lev,
        "Fill" -> Join[Select[tr[[li]]["Fill"], !in[#] &], trL["Fill"]],
        "Stroke" -> Join[Select[tr[[li]]["Stroke"], !in[#] &], trL["Stroke"]]|>];
    found];
  (* the margin next to the frame within which the lines are cut (dcTrace) *)
  margin = Max[0.002, 0.4 (1 + 8 Max[0.02, 0.75/(pp - 1)])/((pp - 1) 2^mr)] sizes;
  (* every level on its own: its seeds, then the frame *)
  Do[With[{lev = levels[[li]]},
    Do[If[TrueQ[d @@ q < lev (1 - 10.^-9)] && !covered[li, q] && !retrace[q, hw[q, lev], li], AppendTo[missing, q]],
       {q, seeds}];
    (* The frame. Where the chi2 is below the level on a side of the
       frame, the region reaches in from it; how far is known exactly
       along the normal at the middle of that stretch. If it is more
       than the margin, a point half that far in (at most 1.5 margins)
       must be inside the shape. *)
    If[polyQ,
      Do[Module[{at = panel[[j, i]], k = 3 - j, dir = If[i === 1, 1, -1], cl, ints, int},
          cl = If[j === 1, CoefficientList[dpoly /. X -> SetPrecision[fromPlot[[1]][at], 40], Y],
                           CoefficientList[dpoly /. Y -> SetPrecision[fromPlot[[2]][at], 40], X]];
          ints = dcUniAllowed[cl - PadRight[{SetPrecision[lev, 40]}, Length[cl]], Sort[fromPlot[[k]] /@ panel[[k]]]];
          Do[Module[{wd = Mean[int], cn, deep, depth, q, along},
              cn = If[j === 1, CoefficientList[dpoly /. Y -> SetPrecision[wd, 40], X],
                               CoefficientList[dpoly /. X -> SetPrecision[wd, 40], Y]];
              deep = Sort[toPlot[[j]] /@ #] & /@
                dcUniAllowed[cn - PadRight[{SetPrecision[lev, 40]}, Length[cn]], Sort[fromPlot[[j]] /@ panel[[j]]]];
              deep = Select[deep, Abs[If[dir === 1, #[[1]], #[[2]]] - at] <= 10.^-9 sizes[[j]] &];
              depth = If[deep === {}, 0., deep[[1, 2]] - deep[[1, 1]]];
              If[depth > margin[[j]],
                q = With[{w = toPlot[[k]][wd], sIn = at + dir Min[depth/2, 1.5 margin[[j]]]},
                  If[j === 1, {sIn, w}, {w, sIn}]];
                along = 2 Abs[toPlot[[k]][int[[2]]] - toPlot[[k]][int[[1]]]];
                If[!covered[li, q] &&
                   !retrace[q, MapThread[Min, {If[j === 1, {Max[sizes[[1]]/40., depth], along},
                                                           {along, Max[sizes[[2]]/40., depth]}], sizes}], li],
                  AppendTo[missing, q]]]],
            {int, ints}]],
        {j, 2}, {i, 2}]];
    (* the same for a plane of kind "sampled" (models, a symbolic
       scale; not a polynomial): the stretches of a side below the level
       from 41 values along it, the depth along the normal at the middle of
       each from 41 values and 20 bisections. A plane with a mass is open
       towards large mass: its region leaves through that side. *)
    If[P["Kind"] === "sampled",
      Do[Module[{at = panel[[j, i]], k = 3 - j, dir = If[i === 1, 1, -1], ws, vals, runs, run},
          ws = Subdivide[panel[[k, 1]], panel[[k, 2]], 40];
          vals = dcSideVal[d, j, at, #] & /@ ws;
          runs = Select[Split[Range[Length[ws]], (vals[[#1]] < lev) === (vals[[#2]] < lev) &], vals[[First[#]]] < lev &];
          Do[Module[{wd = Mean[ws[[{First[run], Last[run]}]]], ts, tv, kk, lo, hi, mid, depth, q, along},
              ts = at + dir Subdivide[0., sizes[[j]], 40];
              tv = dcSideVal[d, j, #, wd] & /@ ts;
              kk = LengthWhile[tv, # < lev &];
              depth = Which[kk === 0, 0., kk === Length[ts], sizes[[j]],
                True,
                  {lo, hi} = ts[[{kk, kk + 1}]];
                  Do[mid = (lo + hi)/2; If[dcSideVal[d, j, mid, wd] < lev, lo = mid, hi = mid], {20}];
                  Abs[lo - at]];
              If[depth > margin[[j]],
                q = With[{sIn = at + dir Min[depth/2, 1.5 margin[[j]]]}, If[j === 1, {sIn, wd}, {wd, sIn}]];
                along = Abs[ws[[Last[run]]] - ws[[First[run]]]] + 2 (ws[[2]] - ws[[1]]);
                If[!covered[li, q] &&
                   !retrace[q, MapThread[Min, {If[j === 1, {Max[sizes[[1]]/40., depth], along},
                                                           {along, Max[sizes[[2]]/40., depth]}], sizes}], li],
                  AppendTo[missing, q]]]],
            {run, runs}]],
        {j, 2}, {i, 2}]]],
    {li, Length[levels]}];
  missing = DeleteDuplicates[missing, Norm[(#1 - #2)/sizes] < 0.02 &];
  {tr, missing}];

(* ticks of a log axis; the plot coordinate is Log10 of the value. Outside 1e-3 to 1e4 a power of ten is
   labeled 10^k and any other value m x 10^k (with fewer than two powers of ten in view 2 and 5 times a
   power are labeled too) *)
dcLogTicks[{a_, b_}, labelQ_] := Module[{k0 = Floor[a], k1 = Ceiling[b], major, minor, lab, labelled, k, m},
  lab[x_] := Which[!labelQ, "", 10^-3 <= x <= 10^4, If[x >= 1, Round[x], N[x]],
                   True, With[{k = Floor[Log10[x] + 10^-9]}, With[{mt = x/10^k},
                     If[Abs[mt - 1] < 10^-9, Superscript[10, k],
                        Row[{If[Abs[mt - Round[mt]] < 10^-9 mt, Round[mt], N[mt]], "\[Times]", Superscript[10, k]}]]]]];
  major = Select[Range[k0, k1], a - 10^-9 <= # <= b + 10^-9 &];
  (* fewer than two decades in view: label 2 and 5 as well *)
  labelled = If[Length[major] >= 2, 10.^major,
    Select[Flatten[Table[m 10.^k, {k, k0 - 1, k1}, {m, {1, 2, 5}}]], a - 10^-9 <= Log10[#] <= b + 10^-9 &]];
  minor = Select[Flatten[Table[m 10.^k, {k, k0 - 1, k1}, {m, 2, 9}]], a <= Log10[#] <= b &];
  minor = Select[minor, Function[x, NoneTrue[labelled, Abs[Log10[#] - Log10[x]] < 10^-9 &]]];
  Join[{Log10[#], lab[If[Abs[# - Round[#]] < 10^-9 #, Round[#], #]], {0.012, 0}} & /@ labelled,
       {Log10[#], "", {0.007, 0}} & /@ minor]];

(* ticks of a linear axis, for a frame that also has a log axis *)
dcLinTicks[{a_, b_}, labelQ_] := Module[{div = FindDivisions[{a, b}, {6, 5}], major, minor, dec, lab},
  major = div[[1]]; minor = Complement[Flatten[div[[2]]], major];
  dec = Max[0, -Floor[Log10[Min[Abs[Differences[N[major]]]] + 10.^-300] + 10.^-9]];
  lab[x_] := If[!labelQ, "", If[dec === 0, Round[x], NumberForm[N[x], {20, dec}]]];
  Join[{N[#], lab[#], {0.012, 0}} & /@ major, {N[#], "", {0.007, 0}} & /@ minor]];

dcColorQ[x_] := ColorQ[x];

(* the look of the regions: the colors of Mathematica 15's default plots (ColorData[116]), written
   out so that a figure does not change with the version of Mathematica; each region filled OPAQUE with its color
   mixed with white ($dcFillShare of color; the tighter levels of one likelihood up to $dcFillShareInner), the largest
   filled area painted first, every edge in the full color on top. "Filling" -> number, or an Opacity in a PlotStyle:
   translucent fills of that opacity instead, in the same order. The combination: a dark gray edge,
   a light gray filling. *)
$dcPalette = {RGBColor[0.24, 0.6, 0.8], RGBColor[0.95, 0.627, 0.1425], RGBColor[0.455, 0.7, 0.21],
  RGBColor[0.922526, 0.385626, 0.209179], RGBColor[0.578, 0.51, 0.85], RGBColor[0.772079, 0.431554, 0.102387],
  RGBColor[0.4, 0.64, 1.], RGBColor[1., 0.75, 0.], RGBColor[0.8, 0.4, 0.76], RGBColor[0.637, 0.65, 0.],
  RGBColor[0.915, 0.3325, 0.2125], RGBColor[0.40082222609352647, 0.5220066643438841, 0.85],
  RGBColor[0.9728288904374106, 0.621644452187053, 0.07336199581899142],
  RGBColor[0.736782672705901, 0.358, 0.5030266573755369], RGBColor[0.28026441037696703, 0.715, 0.4292089322474965]};
$dcFillShare = 0.3; $dcFillShareInner = 0.55;
$dcCombinationEdge = GrayLevel[0.25]; $dcCombinationFill = GrayLevel[2/3];   (* mixed 30% with white: GrayLevel[0.9] *)
dcPastel[c_, w_] := Blend[{White, c}, w];

(* the area of a filled shape (even-odd rule) in plot coordinates, from its closed lines: horizontal scan lines,
   the lengths between alternate crossings; only to choose the order of painting *)
dcFillArea[contours_List, {{x0_, x1_}, {y0_, y1_}}, ny_ : 400] := Module[{segs, ya, yb, xa, xb, lo, hi, dy, tot = 0., j},
  segs = Join @@ (Partition[If[First[#] == Last[#], #, Append[#, First[#]]], 2, 1] & /@ Select[contours, Length[#] >= 3 &]);
  If[segs === {}, Return[0.]];
  {xa, ya} = Transpose[segs[[All, 1]]]; {xb, yb} = Transpose[segs[[All, 2]]];
  lo = (ya + yb - Abs[ya - yb])/2; hi = (ya + yb + Abs[ya - yb])/2;
  dy = (y1 - y0)/ny;
  Do[With[{y = y0 + (j - 0.5) dy},
      With[{sel = Flatten[Position[UnitStep[y - lo] (1 - UnitStep[y - hi]), 1]]},
        If[Length[sel] >= 2,
          With[{xs = Sort[xa[[sel]] + (y - ya[[sel]]) (xb[[sel]] - xa[[sel]])/(yb[[sel]] - ya[[sel]])]},
            tot += Total[Take[xs, {2, -1, 2}]] - Total[Take[xs, {1, 2 Floor[Length[xs]/2] - 1, 2}]]]]]],
    {j, ny}];
  tot dy];

(* one PlotStyle entry -> {colour, fill opacity or None, outline directives} *)
dcStyle[st_] := Module[{l = Flatten[{st /. Directive -> List}], col, op},
  col = FirstCase[l, _?dcColorQ, Black];
  op = FirstCase[l, Opacity[a_?NumericQ, ___] :> a, None];
  {col, op, DeleteCases[l, _?dcColorQ | _Opacity]}];

DeltaChi2Plot[lik_?boundsLikQ, rest___] := DeltaChi2Plot[{lik}, rest];
DeltaChi2Plot[liks : {__?boundsLikQ}, spec__?dcSpecQ, opts : OptionsPattern[{DeltaChi2Plot, Graphics}]] /;
  dcPlotOptionsQ[Hold[{opts}]] := Module[
  {fn = "DeltaChi2Plot", vars, ranges, s, regs, levels, scal, logQ, toPlot, fromPlot, panel, texQ, styles,
   fillOpt, logo, excludedQ, frame, gopts, userEpilog, userLabel, labels, prims, legend, legSpec, legPos, legLabels, legStyle, style, shown,
   auto, ticks, epilog, pp, mr, base, n, labSize = 19, legSwatch, b, j, k},
  {vars, ranges} = dcParse[fn, {spec}];
  s = dcSetup[fn, liks, vars, ranges, Association[(# -> OptionValue[#]) & /@ Keys[Options[DeltaChi2]]]];
  (* the levels, outermost first *)
  levels = OptionValue["DeltaChi2"];
  levels = If[ListQ[levels], levels, {levels}];
  If[levels === {} || !AllTrue[levels, accessorRealQ[#] && N[#] > 0 &],
    Print["ERROR: ", fn, " -- \"DeltaChi2\" must be a positive real number or a list of them; got ",
          ToString[OptionValue["DeltaChi2"], InputForm], "."];
    Abort[]];
  levels = Reverse[Union[Re[N[levels]]]];
  Do[If[!BooleanQ[OptionValue[b]],
      Print["ERROR: ", fn, " -- \"", b, "\" must be True or False; got ", ToString[OptionValue[b], InputForm], "."];
      Abort[]], {b, {"BestFit", "SMPoint"}}];
  fillOpt = OptionValue["Filling"];
  logo = dcLogo[fn, OptionValue["Logo"]];
  If[!(optionIsQ[fillOpt, {Automatic, True, False, "Excluded", "Allowed"}] || (accessorRealQ[fillOpt] && 0 <= fillOpt <= 1)),
    Print["ERROR: ", fn, " -- \"Filling\" must be Automatic, \"Excluded\", \"Allowed\", True, False or an opacity ",
          "between 0 and 1; got ", ToString[fillOpt, InputForm], "."];
    Abort[]];
  (* the side that is filled: Automatic, True and an opacity fill the excluded side for likelihoods built with
     "Model" (a list of likelihoods is all of them or none: dcSetupModel), the allowed side otherwise *)
  excludedQ = Which[fillOpt === "Excluded", True, fillOpt === "Allowed" || fillOpt === False, False,
                    True, s["Mode"] === "modellik"];
  texQ = OptionValue["TeX"];
  If[!optionIsQ[texQ, {Automatic, True, False}],
    Print["ERROR: ", fn, " -- \"TeX\" must be Automatic, True or False; got ", ToString[texQ, InputForm], "."];
    Abort[]];
  If[texQ === True && dcTeXMissing[] =!= None,
    Print["NOTE: ", fn, " -- ", dcTeXMissing[], "; the labels are set by Mathematica."]];
  texQ = texQ =!= False && dcTeXMissing[] === None;
  {pp, mr} = {OptionValue[PlotPoints], OptionValue[MaxRecursion]};
  If[!(IntegerQ[pp] && pp >= 5 && IntegerQ[mr] && mr >= 0),
    Print["ERROR: ", fn, " -- PlotPoints must be an integer of at least 5 and MaxRecursion a non-negative ",
          "integer; got ", ToString[{pp, mr}, InputForm], "."];
    Abort[]];
  (* the axes *)
  scal = OptionValue[ScalingFunctions] /. {Automatic -> None, "Linear" -> None, Identity -> None, "Log10" -> "Log"};
  scal = If[scal === None, {None, None}, scal];
  If[!MatchQ[scal, {None | "Log", None | "Log"}],
    Print["ERROR: ", fn, " -- ScalingFunctions must be None or {sx, sy} with each None or \"Log\"; got ",
          ToString[OptionValue[ScalingFunctions], InputForm], "."];
    Abort[]];
  logQ = (# === "Log") & /@ scal;
  (* (a plane of kind "sampled" samples a logarithmic axis in the logarithm) *)
  s = Append[s, "LogQ" -> logQ];
  regs = dcRegions[fn, s];
  (* likelihoods that do not depend on the plane are not drawn *)
  shown = Flatten[Position[regs, _?(#["Min"]["Status"] =!= "no dependence" &), {1}, Heads -> False]];
  With[{skip = Complement[Range[Length[regs]], shown]},
    If[skip =!= {},
      Print["NOTE: ", fn, " -- no dependence on ", ToString[vars, InputForm], " in ",
            StringRiffle[regs[[#]]["Name"] & /@ skip, ", "], ": not drawn."]]];
  (* ranges chosen from the regions (coefficient planes only) *)
  If[ranges === None,
    (* "Region" -> "SM": the box of the allowed patches on the SM side (in C0), not of patches far away *)
    auto = Table[Which[
        AssociationQ[Lookup[regs[[k]]["Min"], "C0Data", None]],
          dcBBoxSM[regs[[k]]["Min"]["C0Data"], regs[[k]]["Min"]["Chi2Min"], First[levels]],
        regs[[k]]["Plane"]["Kind"] === "polynomial",
          dcBBox[regs[[k]]["Plane"]["Poly"] - regs[[k]]["Min"]["Chi2Min"], regs[[k]]["Plane"]["XY"], First[levels]],
        True, {None, None}], {k, shown}];
    ranges = Table[With[{r = DeleteCases[auto[[All, j]], None]},
        If[r === {},
          Print["ERROR: ", fn, " -- no range could be chosen for ", ToString[vars[[j]], InputForm],
                " (no region is bounded in it): give ", fn, "[lik, {v1, min, max}, {v2, min, max}]."];
          Abort[]];
        With[{lo = Min[r[[All, 1]], 0.], hi = Max[r[[All, 2]], 0.]}, {lo - 0.12 (hi - lo), hi + 0.12 (hi - lo)}]],
      {j, 2}];
    If[Or @@ logQ,
      Print["ERROR: ", fn, " -- give the ranges of the two parameters with a log axis."];
      Abort[]]];
  Do[If[logQ[[j]] && ranges[[j, 1]] <= 0,
      Print["ERROR: ", fn, " -- a log axis needs a positive range; ", ToString[vars[[j]], InputForm], " runs over ",
            ToString[ranges[[j]], InputForm], "."];
      Abort[]], {j, 2}];
  toPlot = If[#, Log10, Identity] & /@ logQ;
  fromPlot = If[#, (10.^# &), Identity] & /@ logQ;
  panel = MapThread[#1 /@ #2 &, {toPlot, N[ranges]}];
  (* the styles *)
  n = Length[regs];
  styles = OptionValue[PlotStyle];
  base = Table[$dcPalette[[Mod[k - 1, Length[$dcPalette]] + 1]], {k, n}];
  If[s["Combine"], base[[n]] = $dcCombinationEdge];
  styles = Which[
    styles === Automatic, base,
    ListQ[styles] && styles =!= {}, Table[If[k <= Length[styles], styles[[k]], base[[k]]], {k, n}],
    True, Prepend[Rest[base], styles]];
  styles = MapIndexed[Module[{c, op, rest, combQ},
      {c, op, rest} = dcStyle[#1];
      (* the combination's default: dark grey outline, light grey filling, a thicker edge *)
      combQ = s["Combine"] && First[#2] === n && OptionValue[PlotStyle] === Automatic;
      <|"Color" -> c, "FillColor" -> If[combQ, $dcCombinationFill, c],
        (* "Opaque": the colour mixed with white; "Translucent": that opacity ("Filling" -> number, or an Opacity in
           the PlotStyle); opacity 0: nothing filled *)
        "Fill" -> Which[fillOpt === False, "Translucent", NumericQ[fillOpt] || op =!= None, "Translucent", True, "Opaque"],
        "Opacity" -> Which[fillOpt === False, 0., NumericQ[fillOpt], N[fillOpt], op =!= None, op, True, 1.],
        "Thickness" -> If[combQ, 2., 1.2],
        "Line" -> rest|>] &, styles];
  (* the regions; "Excluded": the frame is one more closed line of the filled shape (even-odd rule) *)
  frame = {{panel[[1, 1]], panel[[2, 1]]}, {panel[[1, 2]], panel[[2, 1]]}, {panel[[1, 2]], panel[[2, 2]]},
           {panel[[1, 1]], panel[[2, 2]]}, {panel[[1, 1]], panel[[2, 1]]}};
  prims = Block[{$modelScaleMemo = <||>},      (* model likelihoods: the running once per value of the scale *)
   Table[Module[{P = regs[[k]]["Plane"], M = regs[[k]]["Min"], m, st = styles[[k]], sd, tr, miss},
      m = M["Chi2Min"];
      (* the isolated local minima of a polynomial plane, if they are all known *)
      sd = Which[
        P["Kind"] === "sampled", Lookup[M, "Seeds", None],      (* the minima of the samples *)
        P["Kind"] =!= "polynomial", None,
        ListQ[Lookup[M, "LocalMinima", None]], If[TrueQ[M["Isolated"]], M["LocalMinima"], None],
        True, With[{r = dcPolyMin[P["Poly"], P["XY"], None]}, If[TrueQ[r["Isolated"]], r["LocalMinima"], None]]];
      {tr, miss} = dcRegionLines[P, m, levels, panel, logQ, toPlot, fromPlot, pp, mr, sd, dcMachinePos[M["Position"]]];
      If[miss =!= {},
        Print["NOTE: ", fn, " -- ", regs[[k]]["Name"], ": a part of the region is thinner than the tracing grid ",
              "and is not drawn, around ", ToString[vars, InputForm], " = ",
              StringRiffle[Function[q, ToString[NumberForm[{fromPlot[[1]][q[[1]]], fromPlot[[2]][q[[2]]]}, 4]]] /@
                             Take[miss, UpTo[3]], ", "],
              "; raise PlotPoints or MaxRecursion, or narrow the ranges."]];
      (* per level: the filling {area of the filled shape, primitives} and the edges *)
      MapIndexed[Function[{lv, i}, Module[{filledQ = st["Opacity"] > 0, nl = Length[levels], w, face, fill},
          (* the share of colour of an opaque filling: the smaller shape of this likelihood the deeper (allowed side:
             the tighter levels; excluded side: the larger ones) *)
          w = If[nl === 1, $dcFillShare,
                 $dcFillShare + ($dcFillShareInner - $dcFillShare) (If[excludedQ, nl + 1 - First[i], First[i]] - 1)/(nl - 1)];
          face = If[st["Fill"] === "Opaque", dcPastel[st["FillColor"], w], Directive[Opacity[st["Opacity"]], st["FillColor"]]];
          fill = Which[
             !filledQ, None,
             (* the outside of this level: everything when nothing of the region is in the panel *)
             excludedQ,
               {dcFillArea[Prepend[lv["Fill"], frame], panel],
                {EdgeForm[None], FaceForm[face], FilledCurve[Prepend[{Line[#]} & /@ lv["Fill"], {Line[frame]}]]}},
             lv["Fill"] =!= {},
               {dcFillArea[lv["Fill"], panel], {EdgeForm[None], FaceForm[face], FilledCurve[{Line[#]} & /@ lv["Fill"]]}},
             True, None];
          <|"Fill" -> fill,
            "Edges" -> {
              (* the outermost level in the full thickness; a tighter level thin (filled: its shade tells it apart) or
                 dashed (nothing filled) *)
              If[lv["Stroke"] =!= {},
                {st["Color"], CapForm["Butt"],
                 Sequence @@ Which[First[i] === 1, {AbsoluteThickness[st["Thickness"]]}, filledQ, {AbsoluteThickness[0.8]},
                                   True, {AbsoluteThickness[st["Thickness"]], Dashing[{0.02, 0.012}]}],
                 Sequence @@ st["Line"], Line[lv["Stroke"]]}, {}]}|>]], tr]],
    {k, shown}]];
  (* every filling, the largest area first (no area is painted twice by the opaque fillings), then every edge *)
  prims = With[{lv = Flatten[prims, 1]},
    With[{fl = Cases[lv[[All, "Fill"]], {_?NumericQ, _}]},     (* equal areas: in the order of the likelihoods *)
      {fl[[SortBy[Range[Length[fl]], {-fl[[#, 1]] &, Identity}], 2]], Join @@ lv[[All, "Edges"]]}]];
  (* labels *)
  gopts = FilterRules[{opts}, Options[Graphics]];
  userLabel = Lookup[gopts, FrameLabel, Automatic];
  (* a string is set as TeX; in {bottom, left} or {{left, right}, {bottom, top}} *)
  labels = Which[
    userLabel === Automatic, dcLabel[#, texQ, labSize] & /@ vars,
    StringQ[userLabel], dcLabel[userLabel, texQ, labSize],
    ListQ[userLabel],
      Map[Function[e, Which[StringQ[e], dcLabel[e, texQ, labSize],
                            ListQ[e], If[StringQ[#], dcLabel[#, texQ, labSize], #] & /@ e, True, e]], userLabel],
    True, userLabel];
  (* the legend, inside the frame *)
  legSpec = OptionValue[PlotLegends];
  legPos = {Right, Top};
  If[MatchQ[legSpec, Placed[_, _]], legPos = legSpec[[2]]; legSpec = legSpec[[1]]];
  If[!(MatchQ[legPos, {Left | Right, Top | Bottom}] || MatchQ[legPos, Scaled[{_?NumericQ, _?NumericQ}]]) ||
     !(MemberQ[{Automatic, None, False, True}, legSpec] || ListQ[legSpec]),
    Print["ERROR: ", fn, " -- PlotLegends must be Automatic, None, a list of labels, or Placed[one of these, ",
          "{Left | Right, Top | Bottom}] (a corner inside the frame) or Placed[..., Scaled[{x, y}]]; got ",
          ToString[OptionValue[PlotLegends], InputForm], "."];
    Abort[]];
  legLabels = Which[
    legSpec === None || legSpec === False, None,
    ListQ[legSpec],
      If[Length[legSpec] =!= n,
        Print["ERROR: ", fn, " -- PlotLegends has ", Length[legSpec], " labels for ", n, " regions (",
              StringRiffle[#["Name"] & /@ regs, ", "], ")."];
        Abort[]];
      legSpec,
    legSpec === Automatic && n === 1, None,
    True, #["Name"] & /@ regs];
  (* the swatch of a region: its filling (opaque: the share of colour of its outermost level), its edge *)
  legSwatch = Function[{st, f}, If[st["Fill"] === "Opaque", dcPastel[st["FillColor"], f $dcFillShare],
                                   Directive[Opacity[Max[f st["Opacity"], 0.]], st["FillColor"]]]];
  (* the style of the figure; the legend takes LabelStyle (the option, else that of the default style) but for the size, in the font
     of the figure when LabelStyle gives neither a font nor a named style such as "Text" *)
  style = $DeltaChi2PlotStyle /. "CMU Serif" -> dcFont[];
  legStyle = DeleteCases[Flatten[{Lookup[gopts, LabelStyle, Lookup[style, LabelStyle, {}]]} /. Directive -> List],
    _[FontSize, _] | _?NumericQ | Tiny | Small | Medium | Large | Automatic | None];
  If[FreeQ[legStyle, FontFamily] && !MemberQ[legStyle, _String], AppendTo[legStyle, FontFamily -> dcFont[]]];
  legStyle = DeleteDuplicates[Prepend[legStyle, Black]];
  legend = If[legLabels === None || shown === {}, {},
    {Inset[
       Framed[
         Grid[Table[{Graphics[{EdgeForm[Directive[styles[[k]]["Color"], AbsoluteThickness[1]]],
                               FaceForm[legSwatch[styles[[k]], 1]],
                               Rectangle[]}, ImageSize -> 13],
                     Style[legLabels[[k]], Sequence @@ legStyle, FontSize -> 13]}, {k, shown}],
              Alignment -> {{Center, Left}, Center}, Spacings -> {0.6, 0.5}],
         Background -> Directive[Opacity[0.8], White], FrameStyle -> None, FrameMargins -> 3],
       If[Head[legPos] === Scaled, legPos,
          Scaled[{If[legPos[[1]] === Right, 0.97, 0.03], If[legPos[[2]] === Top, 0.97, 0.03]}]],
       If[Head[legPos] === Scaled, {Left, Bottom}, legPos]]}];
  epilog = Join[
    If[OptionValue["SMPoint"] && s["Mode"] === "coefficients" && !Or @@ logQ &&
       ranges[[1, 1]] < 0 < ranges[[1, 2]] && ranges[[2, 1]] < 0 < ranges[[2, 2]],
      {{Black, AbsolutePointSize[5], Point[{0., 0.}]}}, {}],
    If[OptionValue["BestFit"],
      (* the position in machine numbers for the mark (a position given with more digits: dcReportPos) *)
      Table[With[{pos = dcMachinePos[regs[[k]]["Min"]["Position"]]},
          If[VectorQ[pos, NumericQ] && And @@ MapThread[#2[[1]] <= #1 <= #2[[2]] &, {pos, ranges}],
            With[{q = MapThread[#1[#2] &, {toPlot, pos}]},
              {styles[[k]]["Color"], AbsoluteThickness[1.5],
               Line[{{Offset[{-4, -4}, q], Offset[{4, 4}, q]}, {Offset[{-4, 4}, q], Offset[{4, -4}, q]}}]}], {}]],
        {k, shown}], {}],
    legend];
  userEpilog = Lookup[gopts, Epilog, {}];
  ticks = If[Or @@ logQ,
    {FrameTicks -> Table[
        If[logQ[[j]], {dcLogTicks[panel[[j]], True], dcLogTicks[panel[[j]], False]},
           {dcLinTicks[panel[[j]], True], dcLinTicks[panel[[j]], False]}], {j, {2, 1}}]}, {}];
  Graphics[prims,
    Sequence @@ DeleteCases[gopts, _[Epilog | FrameLabel, _]],
    FrameLabel -> labels, Epilog -> Join[logo, epilog, Flatten[{userEpilog}, 1]],
    PlotRange -> panel, Sequence @@ ticks,
    Sequence @@ style]];
DeltaChi2Plot[args___] := (
  Print["ERROR: DeltaChi2Plot -- expected DeltaChi2Plot[lik or {liks}, {v1, min, max}, {v2, min, max}, opts] or ",
        "DeltaChi2Plot[lik or {liks}, {v1, v2}, opts]; got arguments with heads ",
        ToString[Head /@ {args}, InputForm], "."];
  Abort[]);

(* the option names of DeltaChi2Plot: its own, and those of Graphics.
   Options of ContourPlot that have no meaning here get a hint. *)
dcPlotOptionsQ[held_Hold] := Module[{given = heldOptionNames[held], hint},
  hint = <|"Contours" -> "the levels are \"DeltaChi2\"", "ContourShading" -> "use PlotStyle and \"Filling\"",
           "ContourStyle" -> "use PlotStyle", "ColorFunction" -> "use PlotStyle", "Mesh" -> "there is no mesh",
           "RegionFunction" -> "use the ranges", "PlotTheme" -> "the style is set by the Graphics options"|>;
  With[{bad = Select[given, KeyExistsQ[hint, #] &]},
    If[bad =!= {},
      Print["ERROR: DeltaChi2Plot -- ", StringRiffle[(# <> " is not an option here (" <> hint[#] <> ")") & /@ bad, "; "],
            "."];
      Abort[]]];
  checkOptionNames[DeltaChi2Plot, held,
    Join[Keys[Options[DeltaChi2Plot]], Keys[Options[Graphics]]]]];


(* ============================================================
   LikelihoodObject  --  small wrapper around the result Association.

   Exists purely so the front-end displays a one-line summary instead
   of trying to typeset the (potentially huge, post-RGE) chi^2
   polynomial. Indexing, KeyExistsQ, Lookup, and Normal forward to
   the wrapped Association, so user code (lik["Chi2"], lik["Variables"],
   lik["Options", "PertOrder"], etc.) keeps working unchanged.

   Schema:
     "Name"      -> String
     "Chi2"      -> symbolic polynomial in WCs
     "PullTable" -> per-observable rows
     "Dataset"   -> deduplicated block list
     "Variables" -> Variables[Chi2] (cached for analysis convenience)
     "Arrays"    -> the likelihood as numerical arrays (see buildArrays),
                    or Missing["NotBuilt"]
     "Options"   -> Association of build-time options (HiScale,
                    EFTtruncation, PertOrder, SMPredictions, ...)
   ============================================================ *)
(* Progress of a build. The permanent output of BuildLikelihood is one header line (the name and the
   options chosen) and one line when it is done; in a notebook a grey temporary line shows the current step
   (maeliStep) and is removed when the function returns (and by Mathematica at the end of the evaluation, after an
   abort). In a script or a terminal there is no temporary line. A call inside another (a replay, a merge) uses the
   line of the outer one. *)
$maeliStep = ""; $maeliProgressCell = None;
(* only where a temporary line shows it: a build without one (a script, "Verbose" -> False) leaves no step text
   behind *)
maeliStep[s_String] := If[$maeliProgressCell =!= None, $maeliStep = s];
SetAttributes[withProgress, HoldRest];
withProgress[v_, body_] :=
  If[TrueQ[v] && $maeliProgressCell === None && TrueQ[$Notebooks] && Head[$FrontEnd] === FrontEndObject,
    Block[{$maeliStep = "", $maeliProgressCell},
      $maeliProgressCell = PrintTemporary[Dynamic[Style[$maeliStep, FontSize -> 12, GrayLevel[0.45]]]];
      With[{r = body}, Quiet[NotebookDelete[$maeliProgressCell]]; r]],
    body];
progressSeconds[t0_] := With[{t = AbsoluteTime[] - t0}, ToString[NumberForm[t, {8, If[t < 1, 2, 1]}]]];
(* a number in the header: 2. as 2, 5000. as 5000 *)
progressNumber[x_] := If[Head[x] === Real && x == Round[x], ToString[Round[x]], ToString[x]];
buildHeaderLine[name_, tr_, po_, smp_, extras_List] :=
  "Building \"" <> name <> "\": " <> ToString[tr] <> ", " <> ToString[po] <> ", SM " <> ToString[smp] <>
    StringJoin[(" \[CenterDot] " <> #) & /@ extras];

ClearAll[LikelihoodObject];

(* No InterpretationBox: that would store the full Association in the
   box's second slot, forcing the notebook to serialize the entire
   (potentially 10+ MB) chi^2 polynomial into the cell just to render
   a short summary. Instead emit the visible boxes only -- the user
   already has `lik` as the assigned variable, and `Normal[lik]`
   recovers the underlying Association if needed. *)
LikelihoodObject /: MakeBoxes[
    LikelihoodObject[asc_Association], form:(StandardForm|TraditionalForm)] :=
  With[{
      rgeTag = If[asc["Options", "HiScale"] =!= None,
                  ", RGE@" <> ToString[asc["Options", "HiScale"]] <> "GeV",
                  ""]},
    ToBoxes[
      Row[{"Likelihood[\"", asc["Name"], "\", ",
           likObservableCount[asc["Dataset"]], " observables in ", Length[asc["Dataset"]], " blocks, ",
           "EFTtruncation=", asc["Options", "EFTtruncation"],
           rgeTag,
           "]"}],
      form]
  ];

(* the same short form as text, for Print in a script (ScriptForm) and the text interface (OutputForm): the
   whole likelihood would be about 0.5 MB for the LEP data; InputForm and FullForm stay the whole data *)
likSummaryText[asc_Association] := StringJoin["Likelihood[\"", ToString[Lookup[asc, "Name", ""]], "\", ",
  ToString[likObservableCount[Lookup[asc, "Dataset", {}]]], " observables in ", ToString[Length[Lookup[asc, "Dataset", {}]]],
  " blocks, EFTtruncation=", ToString[Lookup[Lookup[asc, "Options", <||>], "EFTtruncation", ""]],
  If[MatchQ[Lookup[Lookup[asc, "Options", <||>], "HiScale", None], None | Null], "",
    ", RGE@" <> ToString[asc["Options", "HiScale"]] <> "GeV"], "]"];
Format[LikelihoodObject[asc_Association], ScriptForm] := likSummaryText[asc];
Format[LikelihoodObject[asc_Association], OutputForm] := likSummaryText[asc];

(* The observables of a likelihood: a tree class -> subclass -> block -> {observables}, from the
   stored blocks, with an era level on top only when the likelihood has blocks of both eras. *)
likObservablesTree[{}] := <||>;      (* MergeLikelihoods[{}] *)
likObservablesTree[ds_List] := With[{tree = Function[{bl}, Map[GroupBy[#, (#["Subclass"] &),
      Association[(#["Name"] -> #["Observables"]) & /@ #] &] &, GroupBy[bl, #["Class"] &]]]},
  If[Length[DeleteDuplicates[Lookup[ds, "Era", None]]] > 1, Map[tree, GroupBy[ds, #["Era"] &]], tree[ds]]];
likObservablesTree[_] := <||>;
likObservableCount[ds_List] := Length[DeleteDuplicates[Flatten[Lookup[ds, "Observables", {}]]]];
likObservableCount[_] := 0;
(* the keys a user reads; "Arrays", "PullArrays" and "Dataset" are what the functions read: stored, readable by name,
   not listed by Keys *)
$likInternalKeys = {"Arrays", "PullArrays", "Dataset"};
likUserKeys[asc_Association] := With[{k = DeleteCases[Keys[asc], Alternatives @@ $likInternalKeys]},
  If[MemberQ[k, "Options"], Insert[k, "Observables", First[FirstPosition[k, "Options"]]], Append[k, "Observables"]]];

likChi2[LikelihoodObject[asc_Association]] := likChi2[asc];
likChi2[asc_Association] := Lookup[asc, "Chi2", Missing["NotBuilt"]];
likChi2Note[asc_Association] := Module[
  {v = Lookup[asc, "Variables", {}], o = Lookup[Lookup[asc, "Options", <||>], "SymbolicChi2", Automatic],
   ar = Lookup[asc, "Arrays", <||>], capQ},
  (* a symbolic high scale, of the likelihood or of the one under a model: with functions of the scale above the memory
     limit (the estimate of scaleFn) "SymbolicChi2" -> True does not write the chi2 either *)
  If[AssociationQ[ar] && KeyExistsQ[ar, "Under"], ar = ar["Under"]];
  capQ = o =!= False && scaleArraysQ[ar] && With[{rec = ar["Recipe"]},
    1144. Length[rec["Pairs"]] Last[Dimensions[rec["Map"]]] > $ScaleArrayMaxBytes];
  Print["NOTE: lik[\"Chi2\"] -- the chi2 of \"", Lookup[asc, "Name", ""], "\" is not written out (",
    Which[o === False, "\"SymbolicChi2\" -> False",
      capQ, "the functions of its symbolic high scale would take more memory than $ScaleArrayMaxBytes",
      o === True && Lookup[Lookup[asc, "Options", <||>], "MergeInputs", {}] =!= {}, "one of the merged likelihoods has none",
      o === True, "no symbolic expression was stored",
      True, "by default only a formula of moderate size is"], "); every function works without it. ",
    "Its value at a point: Chi2Function[lik, {", Switch[Length[v], 0, "", 1, ToString[v[[1]], InputForm], 2 | 3,
      StringRiffle[ToString[#, InputForm] & /@ v, ", "], _, "c1, c2, ..."], "}, point]. A formula in a few variables, ",
    "the others at numbers: Chi2Slice.",
    Which[o === False, "",
      capQ, " Fewer \"Coefficients\", a \"FlavorSymmetry\" or a number for \"HiScale\" make it smaller.",
      o === True, "", True, " To write it anyway: \"SymbolicChi2\" -> True in BuildLikelihood."]]];

(* Forward Association-style access. *)
LikelihoodObject[asc_Association]["Observables"]          := likObservablesTree[Lookup[asc, "Dataset", {}]];
LikelihoodObject[asc_Association]["Observables", krest__] := likObservablesTree[Lookup[asc, "Dataset", {}]][krest];
(* the written-out chi2; without one, why and what to call instead. The engine reads likChi2. *)
LikelihoodObject[asc_Association]["Chi2"]                 := With[{x = likChi2[asc]}, If[MissingQ[x], likChi2Note[asc]]; x];
LikelihoodObject[asc_Association][k_]            := asc[k];
LikelihoodObject[asc_Association][k1_, krest__]  := asc[k1, krest];

LikelihoodObject /: Normal[LikelihoodObject[asc_Association]]      := asc;
LikelihoodObject /: Keys[LikelihoodObject[asc_Association]]        := likUserKeys[asc];
LikelihoodObject /: Values[LikelihoodObject[asc_Association]]      :=
  If[# === "Chi2", likChi2[asc], LikelihoodObject[asc][#]] & /@ likUserKeys[asc];
LikelihoodObject /: KeyExistsQ[LikelihoodObject[asc_Association], k_] := k === "Observables" || KeyExistsQ[asc, k];
LikelihoodObject /: Lookup[LikelihoodObject[asc_Association], args__] := Lookup[asc, args];


SetAttributes[BuildLikelihood, HoldRest];   (* keep ParallelInit unevaluated *)

(* an option argument: a rule or a list of rules. The arguments are held, so an option list spliced with
   Sequence @@ arrives here unevaluated and is expanded by the definition below the main one (OptionQ
   cannot be called with the several arguments it stands for). *)
SetAttributes[buildOptionArgQ, HoldAll];
buildOptionArgQ[x_] := !MatchQ[Unevaluated[x], HoldPattern[Sequence @@ _]] && OptionQ[x];
buildOptionArgQ[___] := False;

BuildLikelihood[name_String, datasetDefRaw_, opts___?buildOptionArgQ] /;
  checkOptionNames[BuildLikelihood, Hold[{opts}], Keys[Options[BuildLikelihood]]] :=
  Module[{datasetDef, chi2, pulls, shiftCache, rgeOn,
          rgeFunc, hiScale, bypassRGE, overrides, dataOverrides,
          parsedDataOverrides, truncation, pertOrder, smPredictions,
          bsmKFactorLift, statErrScale, systErrScale, expErrScale,
          thErrScale, errScalesAssoc, asimovCentrals, asimovKey,
          ewpoSMSet, parametricSM, smInputPriors, parallel, parallelInit,
          verbose, buildPullTable, pullsMode,
          symbolicOpt, symbolicOn, shiftInputs, arrays, pullArrays, bound,
          rgLoopOrder, flavorSym, flavorFac = None, coefficients, native = False, nativeSpec = None,
          postQ = False, result, scaleSym = None, model, modelInfo = None, tStart = AbsoluteTime[], bypassed = False,
          hiScaleGiven, modelScale = None,
          tell, t0, kProgress = 0, nRows},

    (* a coefficient with a value in the session *)
    assignedCoefficientsCheck["BuildLikelihood"];
    rgeFunc           = OptionValue[BuildLikelihood, {opts}, "RGEFunc"];
    hiScale           = OptionValue[BuildLikelihood, {opts}, "HiScale"];
    bypassRGE         = OptionValue[BuildLikelihood, {opts}, "BypassRGE"];
    rgLoopOrder       = OptionValue[BuildLikelihood, {opts}, "RGLoopOrder"];
    flavorSym         = OptionValue[BuildLikelihood, {opts}, "FlavorSymmetry"];
    coefficients      = OptionValue[BuildLikelihood, {opts}, "Coefficients"];
    model             = OptionValue[BuildLikelihood, {opts}, "Model"];
    overrides         = OptionValue[BuildLikelihood, {opts}, "Overrides"];
    dataOverrides     = OptionValue[BuildLikelihood, {opts}, "DataOverrides"];
    truncation        = OptionValue[BuildLikelihood, {opts}, "EFTtruncation"];
    pertOrder         = OptionValue[BuildLikelihood, {opts}, "PertOrder"];
    smPredictions     = OptionValue[BuildLikelihood, {opts}, "SMPredictions"];
    bsmKFactorLift    = OptionValue[BuildLikelihood, {opts}, "BSMKFactorLift"];
    statErrScale      = OptionValue[BuildLikelihood, {opts}, "StatErrScale"];
    systErrScale      = OptionValue[BuildLikelihood, {opts}, "SystErrScale"];
    expErrScale       = OptionValue[BuildLikelihood, {opts}, "ExpErrScale"];
    thErrScale        = OptionValue[BuildLikelihood, {opts}, "ThErrScale"];
    asimovCentrals    = OptionValue[BuildLikelihood, {opts}, "AsimovCentrals"];
    ewpoSMSet         = OptionValue[BuildLikelihood, {opts}, "EWPOSMSet"];
    parametricSM      = OptionValue[BuildLikelihood, {opts}, "ParametricSM"];
    smInputPriors     = OptionValue[BuildLikelihood, {opts}, "SMInputPriors"];
    parallel          = OptionValue[BuildLikelihood, {opts}, "Parallel"];
    parallelInit      = OptionValue[BuildLikelihood, {opts}, "ParallelInit"];
    verbose           = OptionValue[BuildLikelihood, {opts}, "Verbose"];
    buildPullTable    = OptionValue[BuildLikelihood, {opts}, "BuildPullTable"];
    pullsMode         = OptionValue[BuildLikelihood, {opts}, "Pulls"];
    symbolicOpt       = OptionValue[BuildLikelihood, {opts}, "SymbolicChi2"];

    (* options that are True or False: anything else is an ERROR (TrueQ
       takes a misspelled value for False: "BuildPullTable" -> "True" would
       build without the pull rows) *)
    checkBooleanOptions["BuildLikelihood", {"BypassRGE" -> bypassRGE, "BSMKFactorLift" -> bsmKFactorLift,
      "Parallel" -> parallel, "Verbose" -> verbose, "BuildPullTable" -> buildPullTable}];

    tell = If[verbose, Print[##]&, Null&];

    (* the blocks, evaluated once (the argument is held), as the list GetObservables returns; a single block is
       taken as a list of one *)
    datasetDef = datasetDefRaw;
    If[AssociationQ[datasetDef] && KeyExistsQ[datasetDef, "Observables"], datasetDef = {datasetDef}];
    If[!MatchQ[datasetDef, {___?AssociationQ}],
      Print["ERROR: BuildLikelihood -- the second argument must be the list of blocks that GetObservables returns, ",
            "e.g. BuildLikelihood[\"LEP\", GetObservables[\"Current\", \"ZandWpole_ee\"]]; got ",
            If[StringQ[datasetDef],
              "the string " <> ToString[datasetDef, InputForm] <> " (for a class write GetObservables[era, " <>
                ToString[datasetDef, InputForm] <> "])",
              "an expression with head " <> ToString[Head[datasetDef], InputForm]], "."];
      Abort[]];
    blockNameCheck["BuildLikelihood", datasetDef];
    datasetDef = DeleteDuplicatesBy[datasetDef, #["Name"] &];

    (* one observable under several future scenarios: ERROR *)
    checkScenarioMixing["BuildLikelihood", datasetDef];
    (* LHC blocks of both eras: ERROR (the projections contain the Run 2 events) *)
    checkLHCEraMixing["BuildLikelihood", datasetDef];

    (* (obs, expt) duplicate detection: after dedup by Name, scan the
       surviving blocks for the same (obs, expt) pair appearing in 2+
       blocks. Common cause: selecting an observable on its own (the
       fifth level of GetObservables) together with its block, which double-counts
       the obs's residual. An ERROR listing the offending pairs (truncated
       to 5). *)
    Module[{allPairs, tally, dupPairs},
      allPairs = Flatten[
        Function[b, {#, b["Experiment"]} & /@ b["Observables"]] /@
          datasetDef, 1];
      tally = Tally[allPairs];
      dupPairs = Cases[tally, {p_, n_ /; n > 1} :> {p, n}];
      If[dupPairs =!= {},
        Print["ERROR: BuildLikelihood -- ", Length[dupPairs],
          " (obs, expt) pair(s) appear in multiple blocks of the selection; ",
          "they would be counted twice. Common cause: ",
          "an observable selected on its own (the fifth level of GetObservables) together with ",
          "the block it comes from. Pairs (with multiplicity): ",
          StringRiffle[
            (#[[1, 1]] <> "@" <> #[[1, 2]] <> " (x" <>
             ToString[#[[2]]] <> ")") & /@ Take[dupPairs, UpTo[5]],
            ", "],
          If[Length[dupPairs] > 5,
            ", ... (+" <> ToString[Length[dupPairs] - 5] <> " more)",
            ""], "."];
        Abort[]]];

    checkOverrides["BuildLikelihood", overrides];
    overrides = resolveOverrides[overrides];

    (* An invalid value of an option is an ERROR (built with the default
       instead, "EFTtruncation" -> "quadratic" would give a linear
       likelihood). *)
    If[!optionIsQ[truncation, {"Linear", "Quadratic"}],
      Print["ERROR: BuildLikelihood -- EFTtruncation must be \"Linear\" or ",
            "\"Quadratic\"; got ", ToString[truncation, InputForm], "."];
      Abort[]];

    If[!optionIsQ[pertOrder, {"LO", "NLO"}],
      Print["ERROR: BuildLikelihood -- PertOrder must be \"LO\" or \"NLO\"; ",
            "got ", ToString[pertOrder, InputForm], "."];
      Abort[]];

    If[!optionIsQ[smPredictions, {"OrderMatched", "Best"}],
      Print["ERROR: BuildLikelihood -- SMPredictions must be ",
            "\"OrderMatched\" or \"Best\"; got ", ToString[smPredictions, InputForm], "."];
      Abort[]];

    (* Error-scale validation. Each must be a positive real number. *)
    Module[{validateScale},
      validateScale[label_String, val_] := If[NumericQ[val] && TrueQ[Im[N[val]] == 0] && N[val] > 0,
        N[val],
        Print["ERROR: BuildLikelihood -- ", label,
              " must be a positive real number; got ", ToString[val, InputForm], "."];
        Abort[]];
      statErrScale = validateScale["StatErrScale", statErrScale];
      systErrScale = validateScale["SystErrScale", systErrScale];
      expErrScale  = validateScale["ExpErrScale",  expErrScale];
      thErrScale   = validateScale["ThErrScale",   thErrScale]];

    errScalesAssoc = <|"Stat" -> statErrScale, "Syst" -> systErrScale,
                       "Exp"  -> expErrScale,  "Th"   -> thErrScale|>;

    (* AsimovCentrals validation + resolution to concrete SMValue
       sub-key. The user-facing value is one of
       {False, True, "Best", "OrderMatched"}; the resolved
       $AsimovKey is one of {None, "best", "LO", "NLO"} -- a sub-key
       in the SMValue Association that getAsimovCentral looks up.

       True follows SMPredictions:
         True + Best          -> "best"
         True + OrderMatched  -> "NLO" or "LO" per PertOrder
       Explicit "Best" / "OrderMatched" overrides SMPredictions on
       the data side only -- the chi^2 baseline stays whatever
       SMPredictions chose. *)
    asimovKey = Which[
      asimovCentrals === False, None,
      asimovCentrals === True,
        Which[
          smPredictions === "Best", "best",
          smPredictions === "OrderMatched" && pertOrder === "NLO", "NLO",
          smPredictions === "OrderMatched" && pertOrder === "LO",  "LO",
          True, "best"],
      asimovCentrals === "Best", "best",
      asimovCentrals === "OrderMatched",
        If[pertOrder === "NLO", "NLO", "LO"],
      True,
        Print["ERROR: BuildLikelihood -- AsimovCentrals must be ",
              "False, True, \"Best\", or \"OrderMatched\"; got ",
              ToString[asimovCentrals, InputForm], "."];
        Abort[]];

    (* EWPOSMSet: selects the Z/W-pole SM-prediction set. "PDG2025"
       (default) = base SMValue + intrinsic theory errors; "Legacy" = the
       SMValueAlt overlay + zero theory error (Current Z-pole observables
       of current-data experiments only; the W ones keep theirs -- the
       GetSMValue/GetThErr accessors gate it via currentDataExptQ). *)
    If[!optionIsQ[ewpoSMSet, {"PDG2025", "Legacy"}],
      Print["ERROR: BuildLikelihood -- EWPOSMSet must be ",
            "\"PDG2025\" or \"Legacy\"; got ", ToString[ewpoSMSet, InputForm], "."];
      Abort[]];

    If[!optionIsQ[symbolicOpt, {True, False, Automatic}],
      Print["ERROR: BuildLikelihood -- SymbolicChi2 must be True, False or ",
            "Automatic; got ", symbolicOpt, "."];
      Abort[]];
    checkPullsMode["BuildLikelihood", pullsMode];

    (* ParametricSM: False | True | "Linear" | "Quadratic" | "Exact"
       (True normalizes to "Linear"). Requesting it without the tables
       (no code/SMPredictions/, e.g. an installation that does not ship
       them) is an ERROR, not a silent fallback to False. *)
    If[parametricSM === True, parametricSM = "Linear"];
    If[!optionIsQ[parametricSM, {False, "Linear", "Quadratic", "Exact"}],
      Print["ERROR: BuildLikelihood -- ParametricSM must be False, ",
            "True, \"Linear\", \"Quadratic\", or \"Exact\"; got ",
            parametricSM, "."];
      Abort[]];
    (* SMInputPriors: the inputs integrated out, which needs predictions linear in them *)
    If[smInputPriors =!= None,
      smInputPriors = smInputPriorSpec["BuildLikelihood", smInputPriors];
      If[MemberQ[{"Quadratic", "Exact"}, parametricSM],
        Print["ERROR: BuildLikelihood -- \"SMInputPriors\" needs SM predictions that are linear in the inputs; got ",
              "\"ParametricSM\" -> \"", parametricSM, "\". Leave \"ParametricSM\" out (\"SMInputPriors\" sets it ",
              "to \"Linear\")."];
        Abort[]];
      parametricSM = "Linear"];
    If[parametricSM =!= False && !AssociationQ[SMShiftTable],
      Print["ERROR: BuildLikelihood -- ParametricSM -> ", parametricSM,
            " needs the parametric SM tables (code/SMPredictions/), which ",
            "are not loaded in this installation. Use ParametricSM -> False."];
      Abort[]];

    (* DataOverrides: validate the user-supplied path-rules and parse
       them into a flat Association keyed by path tuple. An invalid rule
       is an ERROR (in validateDataOverride). *)
    If[!ListQ[dataOverrides],
      Print["ERROR: BuildLikelihood -- \"DataOverrides\" must be a list of path-rules; got ",
            ToString[Short[InputForm[dataOverrides], 2]], "."];
      Abort[]];
    parsedDataOverrides = Association[
      DeleteMissing[validateDataOverride /@ dataOverrides]];
    bothFormsCheck["BuildLikelihood", parsedDataOverrides];

    (* The coefficients at the high scale:
       "RGLoopOrder", "FlavorSymmetry", "Coefficients". *)
    If[!optionIsQ[rgLoopOrder, {1, 2}],
      Print["ERROR: BuildLikelihood -- \"RGLoopOrder\" must be 2 or 1; got ",
            ToString[rgLoopOrder, InputForm], "."];
      Abort[]];
    If[coefficients =!= All && !(ListQ[coefficients] && coefficients =!= {} &&
         AllTrue[coefficients, coordLikeQ] && DuplicateFreeQ[coordKey /@ coefficients]),
      Print["ERROR: BuildLikelihood -- \"Coefficients\" must be All or a list, not empty and without ",
            "repetition, of coefficients (CHD, Cuu[3, 3, 3, 3]) or, with \"FlavorSymmetry\", of its ",
            "parameters (CHq1[\"ii\"]); got ", ToString[Short[InputForm[coefficients], 3]], "."];
      Abort[]];
    If[flavorSym =!= None,
      flavorNeedOption["BuildLikelihood"];
      flavorFac = flavorCanonical[flavorNormalise["BuildLikelihood", flavorSym]["Factors"]]];
    (* "Model": its left-hand sides are the coefficients that are not zero at
       the high scale; not with "Coefficients" or "RGEFunc"; "HiScale" a number,
       absent, a parameter, an expression in the parameters or a free
       symbol (the options as given: before "BypassRGE" clears them) *)
    hiScaleGiven = hiScale;
    If[model =!= None,
      If[coefficients =!= All,
        Print["ERROR: BuildLikelihood -- \"Model\" and \"Coefficients\" cannot be given together: the left-hand ",
              "sides of the rules are the coefficients that are not zero at the high scale."];
        Abort[]];
      If[rgeFunc =!= None,
        Print["ERROR: BuildLikelihood -- \"Model\" cannot be given together with \"RGEFunc\": the rules are a ",
              "statement about the coefficients at the high scale, which needs complete running rows, and Maeli ",
              "cannot know what a running function of yours returns. Leave \"RGEFunc\" out (Maeli then runs itself)."];
        Abort[]];
      (* a number that is not real, or something that is no expression: ERROR
         (an expression in the parameters is checked after "BypassRGE", by
         modelScaleSpec) *)
      If[hiScale =!= None && (NumericQ[hiScale] && !TrueQ[Im[N[hiScale]] == 0] || !modelScaleFormQ[hiScale]),
        Print["ERROR: BuildLikelihood -- \"HiScale\" -> ", ToString[hiScale, InputForm], " together with \"Model\": the ",
              "high scale must be a real number of GeV, a parameter of the model, or an expression in its parameters ",
              "(2 M, M/2), or be left out (no running)."];
        Abort[]]];
    (* (the options as given: before "BypassRGE" clears the function) *)
    If[rgeFunc =!= None && (flavorFac =!= None || coefficients =!= All),
      Print["ERROR: BuildLikelihood -- \"FlavorSymmetry\" and \"Coefficients\" cannot be given together with ",
            "\"RGEFunc\": they are statements about the coefficients at the high scale, which need complete ",
            "running rows, and Maeli cannot know what a running function of yours returns. Leave \"RGEFunc\" ",
            "out (Maeli then runs itself), or build with it and call ImposeFlavorSymmetry on the result."];
      Abort[]];
    If[coefficients =!= All, coefficientCheck["BuildLikelihood", coefficients, flavorFac]];
    (* the likelihood underneath a model is the one of "Coefficients" = the
       left-hand sides (modelWrap at the end puts the rules on top) *)
    If[model =!= None,
      modelInfo = modelSpec["BuildLikelihood", model, flavorFac];
      coefficients = modelInfo["LHS"]];

    (* BypassRGE: when True, force the RGE step off regardless of any
       RGEFunc / HiScale that were passed. Useful for quick no-RGE
       checks without having to clear an existing RGE config. *)
    If[TrueQ[bypassRGE],
      If[rgeFunc =!= None || hiScale =!= None,
        bypassed = True];
      rgeFunc = None;
      hiScale = None];
    (* a model whose high scale depends on its parameters: the
       likelihood underneath is that of a symbolic scale with a
       private symbol; the scale expression is evaluated at each point
       (modelWrap and the block "MODELS") *)
    If[modelInfo =!= None && hiScale =!= None && !NumericQ[hiScale],
      nativeNeed["BuildLikelihood"];
      modelInfo = modelScaleSpec["BuildLikelihood", modelInfo, hiScale];
      modelScale = hiScale;
      hiScale = $modelScaleSymbol];
    (* native running: "HiScale" without "RGEFunc" *)
    native = (hiScale =!= None && rgeFunc === None);
    If[native,
      nativeNeed["BuildLikelihood"];
      (* a symbol: the scale is a variable of the likelihood (the block
         "A SYMBOLIC HIGH SCALE") *)
      If[scaleSymbolQ[hiScale], scaleSym = hiScale];
      If[scaleSym === None && !(NumericQ[hiScale] && TrueQ[Im[N[hiScale]] == 0]),
        Print["ERROR: BuildLikelihood -- \"HiScale\" must be a number of GeV, or a symbol (the scale is then a ",
              "variable of the likelihood); got ", ToString[hiScale, InputForm], "."];
        Abort[]];
      With[{range = MaeliEvolve`MaeliEvolveInfo[]["Range"]},
        If[scaleSym === None && !(range[[1]] <= N[hiScale] <= range[[2]]),
          Print["ERROR: BuildLikelihood -- \"HiScale\" -> ", hiScale, " GeV is outside the range of the ",
                "evolution data, ", range[[1]], " to ", range[[2]], " GeV."];
          Abort[]]];
      (* with a symmetry: the rows of all coefficients (general build),
         the symmetry and the selection of its parameters on the arrays *)
      nativeSpec = <|"RGLoopOrder" -> rgLoopOrder,
                     "Coefficients" -> If[flavorFac =!= None, All, coefficients],
                     "DataID" -> nativeDataID["BuildLikelihood", rgLoopOrder]|>;
      If[TrueQ[parallel],
        Print["NOTE: BuildLikelihood -- \"Parallel\" is not used by Maeli's own running (one call for all ",
              "coefficients and scales); it applies to the calls of an \"RGEFunc\" only."]]];
    (* without native running the symmetry and the restriction are applied
       to the built likelihood (the coefficients at the observable scales,
       or after a running function there is none of the two) *)
    postQ = !native && (flavorFac =!= None || coefficients =!= All);

    rgeOn = (hiScale =!= None && (rgeFunc =!= None || native));

    withProgress[verbose,
    tell[buildHeaderLine[name, truncation, pertOrder, smPredictions, Join[
      Which[
        native, {"running from " <> If[scaleSym =!= None, ToString[If[modelScale =!= None, modelScale, hiScale], InputForm],
                   progressNumber[hiScale] <> " GeV"] <> " (" <> If[rgLoopOrder === 1, "one loop", "two loops"] <> ")"},
        rgeOn, {"running from " <> progressNumber[hiScale] <> " GeV (RGEFunc" <> If[TrueQ[parallel], ", parallel", ""] <> ")"},
        bypassed, {"running off (BypassRGE)"},
        True, {}],
      If[flavorFac =!= None, {If[StringQ[flavorSym], "flavor " <> flavorSym, "flavor symmetry"]}, {}],
      Which[modelInfo =!= None, {"model in " <> StringRiffle[ToString[#, InputForm] & /@ modelInfo["Parameters"], ", "]},
            ListQ[coefficients], {ToString[Length[coefficients]] <> If[Length[coefficients] === 1, " coefficient", " coefficients"]}, True, {}],
      If[TrueQ[bsmKFactorLift], {"BSMKFactorLift"}, {}],
      Which[smInputPriors =!= None, {"SM inputs integrated out"},
            parametricSM =!= False, {"ParametricSM " <> ToString[parametricSM]}, True, {}],
      If[ewpoSMSet =!= "PDG2025", {"EWPOSMSet " <> ToString[ewpoSMSet]}, {}],
      If[asimovKey =!= None, {"Asimov data (" <> ToString[asimovKey] <> ")"}, {}],
      (#[[1]] <> " " <> progressNumber[#[[2]]]) & /@ DeleteCases[
        {{"StatErrScale", statErrScale}, {"SystErrScale", systErrScale},
         {"ExpErrScale", expErrScale}, {"ThErrScale", thErrScale}}, {_, 1. | 1}],
      If[ListQ[overrides] && overrides =!= {}, {ToString[Length[overrides]] <> " override(s)"}, {}],
      If[ListQ[dataOverrides] && dataOverrides =!= {}, {ToString[Length[dataOverrides]] <> " data override(s)"}, {}],
      If[!TrueQ[buildPullTable], {If[pullsMode === "bins", "no pull rows (per bin when made)", "no pull rows"]}, {}],
      If[TrueQ[buildPullTable] && pullsMode === "bins", {"pull rows per bin"}, {}],
      If[symbolicOpt =!= Automatic, {"SymbolicChi2 " <> ToString[symbolicOpt]}, {}]]]];

    (* One NOTE for each stat / syst / exp error scale that has no effect
       on some observables because the relevant vector isn't in the
       registry. Th has none (its zero-vector default is a silent no-op). *)
    Module[{activePairs, nonUnity, scaleScanFor, statSkip, systSkip,
            expSkip, fmtList},
      nonUnity = DeleteCases[
        {{"StatErrScale", statErrScale}, {"SystErrScale", systErrScale},
         {"ExpErrScale",  expErrScale},  {"ThErrScale",   thErrScale}},
        {_, 1.|1}];
      If[nonUnity =!= {},
        activePairs = DeleteDuplicates @ Flatten[
          Function[b, {#, b["Experiment"]}& /@ b["Observables"]] /@
            datasetDef, 1];
        scaleScanFor[key_String] := Cases[activePairs,
          {o_, e_} /;
            !KeyExistsQ[ObsRegistry[o]["Measurements"][e], key] :>
            {o, e}];
        fmtList[pairs_, label_String, scaleVal_, hint_String] :=
          Print["NOTE: BuildLikelihood -- ", label, " = ", scaleVal,
               " has no effect on ", Length[pairs], " (obs, expt) pair(s) ",
               "(no ", StringReplace[label, "ErrScale" -> "Err"],
               " in registry)", If[Length[pairs] > 0,
                 ": " <> StringRiffle[
                   (#[[1]] <> "@" <> #[[2]])& /@ Take[pairs, UpTo[5]],
                   ", "] <>
                 If[Length[pairs] > 5,
                    ", ... (+" <> ToString[Length[pairs] - 5] <> " more)",
                    ""],
                 ""],
               If[hint =!= "", ". " <> hint, ""], "."];
        If[statErrScale =!= 1.,
          statSkip = scaleScanFor["StatErr"];
          If[statSkip =!= {}, fmtList[statSkip, "StatErrScale",
            statErrScale, "Use ExpErrScale for Combined-schema obs"]]];
        If[systErrScale =!= 1.,
          systSkip = scaleScanFor["SystErr"];
          If[systSkip =!= {}, fmtList[systSkip, "SystErrScale",
            systErrScale, "Use ExpErrScale for Combined-schema obs"]]];
        If[expErrScale =!= 1.,
          expSkip = scaleScanFor["ExpErr"];
          If[expSkip =!= {}, fmtList[expSkip, "ExpErrScale",
            expErrScale, "Use StatErrScale/SystErrScale for Split-schema obs"]]]
      ]];

    (* The build: the shifts (raw shifts, rgeFunc calls, K-factor vectors),
       then the arrays, which are the source of everything else: the
       variables, lik["Chi2"] and the pull rows are written from them. It
       runs inside this Block, so that the accessors it calls (data, SM
       values, covariances, scales) see the per-build settings. *)
    Block[{$DataOverrides = parsedDataOverrides,
           $ErrScales      = errScalesAssoc,
           $AsimovKey      = asimovKey,
           $EWPOSMSet      = ewpoSMSet,
           $ParametricSM   = parametricSM,
           $nativeVerbose  = TrueQ[verbose]},
      maeliStep["building the predictions \[Ellipsis]"];
      shiftInputs = buildShiftInputs[datasetDef, rgeFunc, hiScale,
                                     overrides, truncation, TrueQ[parallel],
                                     parallelInit, pertOrder, smPredictions,
                                     TrueQ[bsmKFactorLift], nativeSpec];
      maeliStep["building the arrays \[Ellipsis]"];
      arrays = buildArraysOrAbort["BuildLikelihood", datasetDef, shiftInputs,
                                  smPredictions, pertOrder, TrueQ[bsmKFactorLift]];
      (* the SM inputs integrated out: before everything else, so that no later step sees them *)
      If[smInputPriors =!= None, arrays = smInputsEliminate["BuildLikelihood", arrays, smInputPriors]];
      (* Maeli's own running. With a symmetry the arrays are those of all
         coefficients at the high scale, and the symmetry is imposed here
         by the code of ImposeFlavorSymmetry: the two routes are one
         computation (with the rows contracted inside the running, sums
         that cancel would be decided on other terms). Then the
         selection: of the parameters of the
         symmetry, or -- the rows being those of the selected coefficients
         already -- of a coefficient that did not go through the running
         (an override names it: overrides are never run). *)
      Which[
        (* a symbolic scale: the arrays just built are the slot arrays *)
        native && scaleSym =!= None,
          arrays = scaleAssemble["BuildLikelihood", arrays, Lookup[shiftInputs, "SlotPairs", <||>],
            <|"Scale" -> scaleSym, "RGLoopOrder" -> rgLoopOrder, "DataID" -> nativeSpec["DataID"],
              "FlavorSymmetry" -> flavorFac, "Coefficients" -> coefficients,
              (* (a model's scale expression, for the progress line only) *)
              If[modelScale =!= None, "ScaleName" -> ToString[modelScale, InputForm], {}]|>],
        native,
          If[flavorFac =!= None,
            maeliStep["imposing the flavor symmetry \[Ellipsis]"];
            arrays = flavorProjectArrays["BuildLikelihood", arrays, flavorFac]];
          If[coefficients =!= All,
            arrays = arraysProject["BuildLikelihood", arrays, restrictRules[arrays["Variables"], coefficients]]]];
      (* with Maeli's own running, a symmetry or a selection the coordinates
         are matched by name: one symbol per coefficient name, also for a
         coefficient that an override brings in another context. Without
         them a user's symbols are left as they are. *)
      If[native || flavorFac =!= None || coefficients =!= All,
        With[{clash = flavorNameClash[arrays["Variables"]]}, If[clash =!= {},
          Print["ERROR: BuildLikelihood -- one coefficient is named by symbols of different contexts: ",
                flavorClashText[clash], ". With Maeli's own running, \"FlavorSymmetry\" or \"Coefficients\" ",
                "the coordinates are matched by name. Write the overrides with the symbols of the predictions ",
                "(DsixTools loaded before Maeli, or not at all)."];
          Abort[]]]];

      (* The pull rows: each observable's own covariance, validated; only
         when "BuildPullTable" is True (a build that skips them validates
         no own covariance). *)
      If[TrueQ[buildPullTable],
        pullArrays = buildPullArrays[datasetDef, arrays, pullsMode],
        pullArrays = Missing["NotBuilt"]];

      (* The symbolic chi2 and pull table: always (True), never (False), or
         when the chi2 has at most $SymbolicChi2MaxTerms terms (Automatic). *)
      (* (a symbolic scale: scaleSymbolic below; a model: modelWrap at the end) *)
      symbolicOn = Switch[If[postQ || scaleSym =!= None || modelInfo =!= None, False, symbolicOpt],   (* postQ: written after the map below *)
        True, True,
        False, False,
        _, bound = arraysSymbolicBound[arrays];
           If[bound <= $SymbolicChi2MaxTerms, True,
             Print["NOTE: BuildLikelihood -- the symbolic chi2 would have up to ", bound,
                   " terms (more than $SymbolicChi2MaxTerms = ", $SymbolicChi2MaxTerms,
                   "): lik[\"Chi2\"] and lik[\"PullTable\"] are not written ",
                   "(Missing[\"NotBuilt\"]). Chi2Function, Chi2Slice, Chi2QuadraticForm, ",
                   "Chi2Gradient, Chi2Hessian and EvalPullTable work from the arrays. ",
                   "To write them anyway: \"SymbolicChi2\" -> True."];
             False]];
      If[scaleSym =!= None,
        {chi2, pulls} = If[modelInfo =!= None, {Missing["NotBuilt"], Missing["NotBuilt"]},   (* a model: modelWrap writes them *)
          scaleSymbolic["BuildLikelihood", arrays,
            If[AssociationQ[pullArrays], pullArrays["Rows"], None], symbolicOpt]]];
      If[scaleSym =!= None, Null,
      If[symbolicOn,
        maeliStep["writing the symbolic chi2 \[Ellipsis]"];
        chi2 = arraysSymbolicChi2[arrays];
        pulls = If[AssociationQ[pullArrays],
          arraysPullSymbolic[arrays, pullArrays["Rows"]], Missing["NotBuilt"]];
        Null,
        chi2 = Missing["NotBuilt"]; pulls = Missing["NotBuilt"]]]
    ];

    result = LikelihoodObject @ <|
      "Name"      -> name,
      "Chi2"      -> chi2,
      "PullTable" -> pulls,
      "Dataset"   -> datasetDef,
      "Variables" -> arrays["Variables"],
      "Arrays"    -> arrays,
      "PullArrays" -> pullArrays,
      (* with a symbolic high scale: which variable it is *)
      If[scaleSym =!= None, "HiScale" -> scaleSym, {}],
      "Options"   -> <|
        "RGEFunc"           -> rgeFunc,
        (* (a model whose scale depends on its parameters: the expression as given) *)
        "HiScale"           -> If[modelScale =!= None, modelScale, hiScale],
        "BypassRGE"         -> bypassRGE,
        (* how the coefficients were run: None, "RGEFunc", or "MaeliEvolve"
           (Maeli's own running, with the identifier of its data) *)
        "Running"           -> Which[native, "MaeliEvolve", rgeOn, "RGEFunc", True, None],
        "RGLoopOrder"       -> rgLoopOrder,
        "EvolutionData"     -> If[native, nativeSpec["DataID"], None],
        If[native && flavorFac =!= None, "FlavorSymmetry" -> flavorFac, {}],
        "Coefficients"      -> If[native, coefficients, All],
        "RunningRules"      -> $runningRules,
        "Overrides"         -> overrides,        (* actual rule list *)
        "DataOverrides"     -> dataOverrides,    (* actual rule list *)
        "EFTtruncation"     -> truncation,
        "PertOrder"         -> pertOrder,
        "SMPredictions"     -> smPredictions,
        "BSMKFactorLift"    -> TrueQ[bsmKFactorLift],
        "StatErrScale"      -> statErrScale,
        "SystErrScale"      -> systErrScale,
        "ExpErrScale"       -> expErrScale,
        "ThErrScale"        -> thErrScale,
        "AsimovCentrals"    -> asimovCentrals,    (* user-supplied form *)
        "EWPOSMSet"         -> ewpoSMSet,
        "ParametricSM"      -> parametricSM,
        If[smInputPriors =!= None, "SMInputPriors" -> smInputPriors, {}],
        "Priors"            -> {},               (* filled by AddPriors *)
        "Parallel"          -> parallel,
        "Verbose"           -> verbose,
        "BuildPullTable"    -> TrueQ[buildPullTable],
        "Pulls"             -> pullsMode,
        (* (a model: no symbolic forms underneath; modelWrap stamps the value given) *)
        "SymbolicChi2"      -> If[modelInfo === None, symbolicOpt, False],
        "MergeInputs"       -> {}
      |>
    |>;
    (* without native running: the symmetry, then the restriction, on the
       built likelihood (each writes the symbolic forms by the rule above) *)
    If[!native && flavorFac =!= None,
      result = Block[{$flavorDeferSymbolic = (coefficients =!= All)}, ImposeFlavorSymmetry[result, flavorFac]]];
    If[!native && coefficients =!= All,
      result = If[modelInfo === None, restrictLikelihood["BuildLikelihood", result, coefficients],
        restrictLikelihood["BuildLikelihood", result, coefficients, "Model"]]];
    (* a model: the rules on top of the likelihood of its left-hand sides *)
    If[modelInfo =!= None,
      (* lik["HiScale"]: the scale as given, also under "BypassRGE" (whose
         stamps say that nothing was run: "Running" -> None) *)
      result = modelWrap["BuildLikelihood", result, modelInfo, hiScaleGiven, symbolicOpt]];
    tell["Done in ", progressSeconds[tStart], " s: ", Length[result["Variables"]], " variables, ",
         Length[datasetDef], If[Length[datasetDef] === 1, " block.", " blocks."]];
    result]
  ];
(* options spliced with Sequence @@ opts: the arguments are held, so expand them here and build again *)
BuildLikelihood[name_, blocks_, rest__] /; MemberQ[Hold[rest], HoldPattern[Sequence @@ _]] :=
  With[{opts = Flatten[{rest}]}, BuildLikelihood[name, blocks, opts]];
(* any other call: an ERROR, as for the other public functions (a call that
   matches no definition would come back unevaluated, silently). *)
BuildLikelihood[args___] := (
  Print["ERROR: BuildLikelihood -- expected BuildLikelihood[name (a String), blocks, options (rules)]; got ",
        Length[Hold[args]], " argument(s): ", ToString[Short[HoldForm[{args}], 2]],
        ". The blocks are the list that GetObservables returns; the options are rules, a list of rules, ",
        "or Sequence @@ a list of rules."];
  Abort[]);

(* restrictLikelihood[fn, lik, list] -- the likelihood with every
   coefficient (or flavor parameter) that is not in list set to zero: a
   change of coordinates of the stored arrays (arraysProject), stamped as
   "Coefficients" -> list. For a likelihood built WITHOUT Maeli's own
   running ("Coefficients" of BuildLikelihood then acts on the coefficients
   of the built likelihood); with it the rows are restricted in the build. *)
restrictLikelihood[fn_String, LikelihoodObject[a_Association], list_List, what_String : "Coefficients"] :=
  restrictLikelihood[fn, a, list, what];
(* what: the option the list comes from, "Coefficients" or (the left-hand
   sides of the rules) "Model", for the NOTE *)
restrictLikelihood[fn_String, lik_Association, list_List, what_String : "Coefficients"] := Module[
  {opts = Lookup[lik, "Options", <||>], arr, rules, newArr, pa, newPa, src, symOpt, symbolicOn, bound, chi2, pulls, absent},
  arr = accessorArrays[fn, lik];
  absent = Select[list, !MemberQ[coordKey /@ arr["Variables"], coordKey[#]] &];
  If[absent =!= {},
    If[what === "Model",
      Print["NOTE: ", fn, " -- \"Model\": this likelihood does not depend on the left-hand side",
            If[Length[absent] === 1, " ", "s "], ToString[Short[InputForm[absent], 3]], " (", Length[absent], " of ",
            Length[list], "): ", If[Length[absent] === 1, "its rule does", "their rules do"], " not enter the chi2."],
      Print["NOTE: ", fn, " -- \"Coefficients\": this likelihood does not depend on ",
            ToString[Short[InputForm[absent], 3]], " (", Length[absent], " of ", Length[list], ")."]]];
  rules = restrictRules[arr["Variables"], list];
  newArr = arraysProject[fn, arr, rules];
  pa = Lookup[lik, "PullArrays", Missing["NotBuilt"]];
  newPa = If[AssociationQ[pa] && AssociationQ[pa["Source"]],
    <|pa, "Source" -> arraysProject[fn, pa["Source"], restrictRules[pa["Source"]["Variables"], list]]|>, pa];
  symOpt = Lookup[opts, "SymbolicChi2", Automatic];
  symbolicOn = Switch[symOpt, True, True, False, False,
    _, bound = arraysSymbolicBound[newArr];
       If[bound <= $SymbolicChi2MaxTerms, True,
         Print["NOTE: ", fn, " -- the symbolic chi2 would have up to ", bound, " terms (more than ",
               "$SymbolicChi2MaxTerms = ", $SymbolicChi2MaxTerms, "): lik[\"Chi2\"] and lik[\"PullTable\"] ",
               "are not written (Missing[\"NotBuilt\"]); the accessors and EvalPullTable work from the arrays."];
         False]];
  src = If[AssociationQ[newPa], If[newPa["Source"] === Automatic, newArr, newPa["Source"]], Missing["NotBuilt"]];
  chi2 = If[symbolicOn, arraysSymbolicChi2[newArr], Missing["NotBuilt"]];
  pulls = If[symbolicOn && AssociationQ[src], arraysPullSymbolic[src, newPa["Rows"]], Missing["NotBuilt"]];
  LikelihoodObject @ <|lik, "Chi2" -> chi2, "PullTable" -> pulls, "Variables" -> newArr["Variables"],
    "Arrays" -> newArr, If[KeyExistsQ[lik, "PullArrays"], "PullArrays" -> newPa, {}],
    "Options" -> <|opts, "Coefficients" -> list|>|>];


(* ============================================================
   BuildPullTable[lik, opts]  --  post-hoc pull-table constructor.

   For LikelihoodObjects built with "BuildPullTable" -> False (i.e.
   with "PullTable" -> Missing["NotBuilt"]), re-run the shift cache +
   per-observable chi^2 table from the stored Dataset and Options.
   Returns a NEW LikelihoodObject with PullTable filled in;
   short-circuits if pulls are already present and no overrides are
   layered.

   The Options Association stamps the actual rule lists for
   "Overrides" and "DataOverrides" (not booleans), so the rebuild is
   faithful: the original theory shifts and per-observable data
   overrides are replayed exactly. Merged likelihoods additionally
   carry per-input "MergeInputs" metadata so post-hoc materialisation
   can rebuild each component under its own stored physics options.

   Only non-semantic opts (Parallel / ParallelInit / simplification /
   Verbose / Pulls granularity) can be layered on top; "Pulls" is also
   re-stamped so it matches the table. Physics-changing options are
   rejected because they would make PullTable disagree with Chi2.
   "ParallelInit" is not stamped on the LikelihoodObject (held code
   doesn't survive serialisation cleanly); defaults to Hold[Null]
   here unless re-passed in `opts`.
   ============================================================ *)
ClearAll[BuildPullTable];

$BuildPullTableSemanticOptions = {
  "RGEFunc", "HiScale", "BypassRGE", "Overrides", "DataOverrides",
  "EFTtruncation", "PertOrder", "SMPredictions", "BSMKFactorLift",
  "StatErrScale", "SystErrScale", "ExpErrScale", "ThErrScale",
  "AsimovCentrals", "EWPOSMSet", "ParametricSM", "SMInputPriors", "Priors", "FlavorSymmetry",
  "RGLoopOrder", "Coefficients", "Model"
};

$BuildPullTableNonSemanticOptions = {
  "Parallel", "ParallelInit", "Verbose", "BuildPullTable", "Pulls"
};

(* "Pulls" must be "blocks" or "bins". *)
checkBooleanOptions[fn_String, rules_List] := Scan[
  If[!BooleanQ[#[[2]]],
    Print["ERROR: ", fn, " -- \"", #[[1]], "\" must be True or False; got ", ToString[#[[2]], InputForm], "."];
    Abort[]] &, rules];
(* is v one of the allowed values, literally? (MemberQ would take a value
   such as _ for a pattern and accept it) *)
optionIsQ[v_, allowed_List] := AnyTrue[allowed, # === v &];
checkPullsMode[fn_String, v_] := If[!optionIsQ[v, {"blocks", "bins"}],
  Print["ERROR: ", fn, " -- \"Pulls\" must be \"blocks\" or \"bins\"; got ",
        ToString[v, InputForm], "."];
  Abort[]];

BuildPullTable[lik_LikelihoodObject, opts___?OptionQ] /;
  checkOptionNames[BuildPullTable, Hold[{opts}], Join[$BuildPullTableSemanticOptions,
                                       $BuildPullTableNonSemanticOptions]] := Module[
  {userOpts, savedOpts, finalOpts, userOptKeys, disallowed, symbolicQ, res},

  (* Already has pulls and no opts being layered: nothing to do. *)
  If[(!MissingQ[lik["PullTable"]] || AssociationQ[Lookup[lik[[1]], "PullArrays", Missing[]]]) &&
     {opts} === {}, Return[lik]];
  (* the replay reads the registry and the likelihood's own variables: no symbol of either may have a value
     (a coefficient that is not a coordinate would give pull rows at its value) *)
  assignedVariablesCheck["BuildPullTable", lik[[1]]];
  assignedCoefficientsCheck["BuildPullTable"];
  delayedOverrideCheck["BuildPullTable", lik[[1]]];

  (* Read options in every form the name check accepts: option lists
     nested to any depth, and Symbol names (Pulls -> ...) as Strings. *)
  userOpts   = Replace[Cases[Flatten[{opts}], _Rule | _RuleDelayed],
                 (h : Rule | RuleDelayed)[k_Symbol, v_] :> h[SymbolName[k], v], {1}];
  (* A repeated option: the FIRST wins (as in OptionValue), and the table
     and its stamp both come from this one list. *)
  userOpts   = DeleteDuplicatesBy[userOpts, First];
  userOptKeys = First /@ userOpts;
  If[MemberQ[userOptKeys, "Pulls"], checkPullsMode["BuildPullTable", "Pulls" /. userOpts]];
  checkBooleanOptions["BuildPullTable", Cases[userOpts, (Rule | RuleDelayed)["Parallel" | "Verbose" | "BuildPullTable", _]]];
  disallowed = Intersection[userOptKeys, $BuildPullTableSemanticOptions];
  If[disallowed =!= {},
    Print["ERROR: BuildPullTable -- the following options change the ",
          "physics content of chi^2 and cannot be layered post-hoc on ",
          "an existing LikelihoodObject: ", disallowed, ". The chi^2 ",
          "in `lik` was built with the original values; layering would ",
          "produce a LikelihoodObject whose PullTable disagrees with ",
          "Chi2. To use these options, rebuild from scratch:"];
    Print["  BuildLikelihood[lik[\"Name\"], lik[\"Dataset\"], <new opts>]"];
    If[MemberQ[disallowed, "Priors"],
      Print["  (Priors are layered post-hoc with AddPriors[lik, rules], ",
            "which updates Chi2 and PullTable consistently.)"]];
    Return[$Failed]];

  savedOpts  = Normal[lik["Options"]];
  (* User-supplied opts override stored opts. *)
  finalOpts  = Join[userOpts,
                    FilterRules[savedOpts, Except[First /@ userOpts]]];

  (* The symbolic rows are written when the likelihood has a symbolic
     chi2 (or had a symbolic pull table); the numerical rows always. *)
  symbolicQ = !MissingQ[likChi2[lik]] || !MissingQ[lik["PullTable"]];
  res = withProgress[Lookup[Association[finalOpts], "Verbose", True],
          replayPulls[lik["Dataset"], Association[finalOpts],
            FilterRules[userOpts, {"Parallel", "ParallelInit", "Verbose", "Pulls"}], symbolicQ]];
  If[res === $Failed, Return[$Failed]];

  LikelihoodObject @ <|
    Normal[lik[[1]]],
    "PullTable"  -> res[[1]],
    "PullArrays" -> res[[2]],
    "Options"    -> <| Normal[lik["Options"]],
                       FilterRules[finalOpts, {"Parallel", "Verbose", "Pulls"}],
                       "BuildPullTable" -> True |>
  |>
];

(* replayPulls[dataset, options, layered, symbolicQ] -- the pull rows of a
   likelihood from its Dataset and stamped Options, rebuilt from the
   registry as it is NOW: {symbolic table or Missing, "PullArrays"}. The
   rows refer to arrays of their own ("Source"), built here under the
   stamped options; the stored chi2 and arrays of the likelihood are not
   used, so a likelihood replayed after its data files changed gets pull
   rows from the new files next to its stored chi2 (accepted).
   A merged likelihood is replayed input by input, each under its own
   options, with its stamped priors after its rows; `layered` are the
   non-semantic options of the call ("Parallel", "ParallelInit",
   "Verbose", "Pulls"), which override the stamped ones of every input. *)
replayPulls[dataset_List, optsIn_Association, layered_List, symbolicQ_] := Module[
  {o = <|optsIn, layered|>, getOpt, mi, parts, src, offs, rows, pmode, tmp, pa, pri, inp, mScale},
  (* a model whose scale depends on its parameters: the
     likelihood underneath is that of the private scale symbol *)
  mScale = modelScaleStamp[o];
  getOpt[k_, d_] := If[k === "HiScale" && mScale =!= None, $modelScaleSymbol, Lookup[o, k, d]];
  mi = Lookup[o, "MergeInputs", {}];
  pmode = getOpt["Pulls", "blocks"];
  (* also a stamped value (a file changed by hand can hold any):
     give "Pulls" -> "blocks" or "bins" in the call to replace it *)
  checkPullsMode["BuildPullTable", pmode];
  runningRulesCheck["BuildPullTable", o];
  If[Length[mi] > 0,
    mergeStampCheck["BuildPullTable", o, mi];
    parts = replayPulls[#["Dataset"], Association[#["Options"]], layered, symbolicQ] & /@ mi;
    If[MemberQ[parts, $Failed], Return[$Failed]];
    src  = arraysMergeAny["BuildPullTable", #[[2]]["Source"] & /@ parts];
    offs = Most[FoldList[Plus, 0, arraysNBins[#[[2]]["Source"]] & /@ parts]];
    rows = Join @@ MapThread[Function[{part, off},
      Map[If[KeyExistsQ[#, "Bins"], <|#, "Bins" -> #["Bins"] + off|>, #] &, part[[2]]["Rows"]]],
      {parts, offs}];
    Return[{If[symbolicQ && NoneTrue[parts, MissingQ[#[[1]]] &], Join @@ (#[[1]] & /@ parts), Missing["NotBuilt"]],
            <|"Rows" -> rows, "Source" -> src, "Pulls" -> pmode|>}]];
  pri = Lookup[o, "Priors", {}];
  If[!ListQ[pri], pri = {}];
  If[flavorStamp[o] =!= None, flavorNeed["BuildPullTable"]];
  (* a model: its rules must give numbers in this session (the likelihood
     underneath is replayed from the stamps, "Coefficients" = the left-hand sides) *)
  If[modelStamp[o] =!= None, modelReplayCheck["BuildPullTable", modelStamp[o], mScale]];
  withBuildEnvironment["BuildPullTable", getOpt,
    inp = replayShiftInputs[getOpt, dataset];
    tmp = buildArraysOrAbort["BuildPullTable", dataset, inp,
            getOpt["SMPredictions", "Best"], getOpt["PertOrder", "NLO"],
            TrueQ[getOpt["BSMKFactorLift", False]]];
    If[smInputStamp[o] =!= None, tmp = smInputsEliminate["BuildPullTable", tmp, smInputStamp[o]]];
    pa = buildPullArrays[dataset, tmp, pmode]];
  (* a symbolic high scale (Maeli's own running): the slot arrays just
     built become the scale arrays, with the stamped symmetry and selection *)
  If[nativeStampQ[o] && scaleSymbolQ[getOpt["HiScale", None]],
    tmp = scaleAssemble["BuildPullTable", tmp, Lookup[inp, "SlotPairs", <||>],
      <|"Scale" -> getOpt["HiScale", None], "RGLoopOrder" -> getOpt["RGLoopOrder", 2],
        "DataID" -> getOpt["EvolutionData", None], "FlavorSymmetry" -> flavorStamp[o],
        "Coefficients" -> coefficientStamp[o], If[mScale =!= None, "ScaleName" -> ToString[mScale, InputForm], {}]|>];
    pa = <|pa, "Rows" -> Join[pa["Rows"], pullPriorRows[pri]], "Source" -> tmp|>;
    (* the symbolic rows where a build writes them (small likelihoods) *)
    If[modelStamp[o] =!= None, Return[{If[symbolicQ,
      Last[modelSymbolic["BuildPullTable", tmp, modelStamp[o], mScale, pa["Rows"], getOpt["SymbolicChi2", Automatic]]],
      Missing["NotBuilt"]], pa}]];
    Return[{If[symbolicQ, Last[scaleSymbolic["BuildPullTable", tmp, pa["Rows"], getOpt["SymbolicChi2", Automatic]]],
               Missing["NotBuilt"]], pa}]];
  (* a stamped flavor symmetry: imposed on the rebuilt arrays, which are
     those of all coefficients (also with Maeli's own running: replayNative),
     as the build does. Then a stamped restriction to some coefficients:
     the others to zero. *)
  If[flavorStamp[o] =!= None,
    tmp = flavorProjectArrays["BuildPullTable", tmp, flavorStamp[o]]];
  If[coefficientStamp[o] =!= All,
    tmp = arraysProject["BuildPullTable", tmp, restrictRules[tmp["Variables"], coefficientStamp[o]]]];
  (* the stamped priors (AddPriors): their rows after the observable rows *)
  pa = <|pa, "Rows" -> Join[pa["Rows"], pullPriorRows[pri]], "Source" -> tmp|>;
  {Which[!symbolicQ, Missing["NotBuilt"],
     modelStamp[o] =!= None,
       Last[modelSymbolic["BuildPullTable", tmp, modelStamp[o], None, pa["Rows"], getOpt["SymbolicChi2", Automatic]]],
     True, arraysPullSymbolic[tmp, pa["Rows"]]], pa}];

(* Friendly error if the user passes a raw Association (i.e. an
   already-Normalised lik). Mirrors the EvalPullTable / ConstrainingObs
   pattern. *)
BuildPullTable[lik_Association, opts___?OptionQ] :=
  BuildPullTable[LikelihoodObject[lik], opts];
BuildPullTable[args___] := (
  Print["ERROR: BuildPullTable -- expected BuildPullTable[lik, options]; got arguments with heads ",
        ToString[Head /@ {args}, InputForm], "."];
  Abort[]);


(* ============================================================
   EvalPullTable[lik, evalPoint, "Reference" -> refPoint, opts]
   Numeric evaluation of the per-observable (and per-prior) chi^2 table
   between an EVALUATION point and a REFERENCE point.

   Each row's chi^2(theta) (theta = WCs + parametric-SM input shifts) is
   evaluated at:
     Chi2    = the point `evalPoint`, unmentioned parameters -> 0;
     Chi2Ref = every parameter at 0 (default), OR an explicit
               "Reference" -> refPoint.
   DeltaChi2 = Chi2 - Chi2Ref, DeltaPull = sqrt(Chi2) - sqrt(Chi2Ref)
   (for 1-bin observables |pull(point)| - |pull(reference)|; for an Asimov
   projection, Chi2Ref = 0, the square root of the row's chi^2), Shift =
   the move of the prediction in units of the error.
   Max[0., chi2] guards ~1e-20 round-off negatives.

   Returns one association per row, <|"Observable" -> label, "Bin" ->
   label (see pullRowsData), "Experiment", "Chi2", "Chi2Ref", "DeltaChi2",
   "DeltaPull", "Shift", "Name"|>, the largest value of the rule "RankBy"
   (default "DeltaChi2") first, unrounded; "Digits" -> n rounds the numbers
   to n significant figures.
   ============================================================ *)
Options[EvalPullTable] = {"Reference" -> Automatic, "AllowAbsent" -> False, "Bins" -> Automatic, "Digits" -> Automatic,
                          "RankBy" -> "DeltaChi2"};
(* the rule that ranks pull rows and the bins inside a row: "DeltaChi2" = chi2(point) -
   chi2(reference), "DeltaPull" = Sqrt[chi2(point)] - Sqrt[chi2(reference)], "Shift" = the move of the prediction
   in units of the error (the Delta chi2 on Asimov data, square-rooted); the largest value first *)
$rankRules = {"DeltaChi2", "DeltaPull", "Shift"};
rankByCheck[fn_String, v_] := If[!optionIsQ[v, $rankRules],    (* literal: a pattern such as _ is no rule *)
  Print["ERROR: ", fn, " -- \"RankBy\" must be \"DeltaChi2\", \"DeltaPull\" or \"Shift\"; got ", ToString[v, InputForm], "."];
  Abort[]];
(* indepHint[cat, c] -- " (did you mean X?)" with X the independent component that a component
   c of the symmetric basis equals (up to complex conjugation): indices (j i) or (j i l k), and
   for the operators of two identical currents also (k l i j), (l k j i); "" when none is in the
   catalogue (Clq1[2, 1, 1, 3] is Clq1[1, 2, 3, 1]*, not Clq1[1, 3, 2, 1]) *)
indepHint[cat_Association, c_] := Module[{key = coordKey[c], cand, idx},
  idx = key[[2]];
  cand = Which[Length[idx] === 2, {idx[[{2, 1}]]},
               Length[idx] === 4, Join[{idx[[{2, 1, 4, 3}]]},
                 If[MemberQ[{"Cll", "Cqq1", "Cqq3", "Cuu", "Cdd", "Cee"}, key[[1]]], {idx[[{3, 4, 1, 2}]], idx[[{4, 3, 2, 1}]]}, {}],
                 (* Cee also under the Fierz exchange (p t s r, s r p t, and their conjugates), for the hint on its 18 other
                    names *)
                 If[key[[1]] === "Cee", {idx[[{1, 4, 3, 2}]], idx[[{3, 2, 1, 4}]], idx[[{4, 1, 2, 3}]], idx[[{2, 3, 4, 1}]]}, {}]],
               True, {}];
  cand = Select[cand, KeyExistsQ[cat, {key[[1]], #}] &];
  If[cand === {}, "", " (did you mean " <> key[[1]] <> "[" <> StringRiffle[ToString /@ First[cand], ", "] <> "]?)"]];
(* pointNamesCheck[fn, lik, point, allowAbsent] -- each name of a point of
   EvalPullTable / ConstrainingObs (and of its "Reference") is a variable of
   the likelihood, or a Wilson coefficient, a flavor parameter or one of the
   five SM-input shifts, which another likelihood may have (one point for
   several likelihoods); anything else is an ERROR unless "AllowAbsent" ->
   True (ignored, a typo {CHDD -> 0.001} would give the rows of the SM
   point, silently). *)
pointNamesCheck[fn_String, lik_Association, point_, allowAbsent_,
    tail_String : "\"AllowAbsent\" -> True ignores them (the likelihood does not depend on them)."] :=
  Module[{names, known, unknown, hint},
  If[!BooleanQ[allowAbsent],
    Print["ERROR: ", fn, " -- \"AllowAbsent\" must be True or False; got ", ToString[allowAbsent, InputForm], "."];
    Abort[]];
  If[allowAbsent || point === Automatic, Return[Null]];
  names = DeleteDuplicates[First /@ Cases[Flatten[{point}], _Rule | _RuleDelayed]];
  smInputsGoneCheck[fn, lik, names];
  known = Union[Lookup[lik, "Variables", {}], If[MatchQ[Lookup[lik, "HiScale", None], _Symbol] &&
    !MemberQ[{None, Null}, Lookup[lik, "HiScale", None]], {lik["HiScale"]}, {}]];
  (* a name written like a variable of the likelihood but in another context (a file saved without
     DsixTools, read in a session with it: Global`CHD against DsixTools`CHD) *)
  With[{byKey = GroupBy[Select[known, coordLikeQ[#] || flavorInvariantQ[#] &], coordKey]},
    With[{clash = Select[Complement[names, known], (coordLikeQ[#] || flavorInvariantQ[#]) && KeyExistsQ[byKey, coordKey[#]] &]},
      If[clash =!= {},
        Print["ERROR: ", fn, " -- ", StringRiffle[(ToString[FullForm[#]] <> " is the likelihood's " <>
                ToString[FullForm[First[byKey[coordKey[#]]]]] & /@ clash), ", "],
              " in another context: the point would not reach it. Write the name as the likelihood's variables are ",
              "written (one session convention: DsixTools loaded before Maeli, or not at all)."];
        Abort[]]]];
  (* an absent coefficient must be an independent component (Cll[2, 1, 1, 2] is Cll[1, 2, 2, 1] of the
     symmetric basis and would be ignored); checked when the catalogue is there *)
  With[{cat = coefficientCatalogue[]},
    If[AssociationQ[cat],
      With[{dep = Select[Complement[names, known], coefficientNameQ[#] && !KeyExistsQ[cat, coordKey[#]] &]},
        If[dep =!= {},
          Print["ERROR: ", fn, " -- not independent components of the coefficients (DsixTools' symmetric basis): ",
                StringRiffle[(ToString[#, InputForm] <> indepHint[cat, #]) & /@ dep, ", "], "."];
          Abort[]]]]];
  unknown = Select[names, !(MemberQ[known, #] || coefficientNameQ[#] || flavorInvariantQ[#] ||
    MatchQ[#, SMP["dMZ" | "dmt" | "dMH" | "dalphas" | "dalphaMZ"]]) &];
  If[unknown =!= {},
    hint[v_] := If[known === {}, "",
      " (did you mean " <> ToString[First[Nearest[(ToString[#, InputForm] & /@ known) -> known,
        ToString[v, InputForm], DistanceFunction -> (EditDistance[ToLowerCase[#1], ToLowerCase[#2]] &)]],
        InputForm] <> "?)"];
    Print["ERROR: ", fn, " -- not variables of this likelihood, nor Wilson coefficients or SM-input shifts: ",
          StringRiffle[(ToString[#, InputForm] <> hint[#]) & /@ unknown, ", "], ". ", tail];
    Abort[]]];
(* pointShapeCheck[fn, point, what] -- a point is a list of rules (nested lists flattened); anything else is an
   ERROR (a bare list of numbers, e.g. the "BestFit" of HessianMarginalize, would give Part messages and
   rows with unevaluated parts, or a silent wrong answer) *)
pointShapeCheck[fn_String, point_, what_String] :=
  If[!(ListQ[point] && AllTrue[Flatten[{point}], MatchQ[#, _Rule | _RuleDelayed] &]),
    Print["ERROR: ", fn, " -- the ", what, " must be a list of rules, e.g. {CHD -> 0.01, CHWB -> -0.002}, or an ",
          "Association; got ", ToString[Short[point, 1]],
          ". For a list of values use Thread[{variables} -> {values}] (for HessianMarginalize: ",
          "Thread[hm[\"Variables\"] -> hm[\"BestFit\"]])."];
    Abort[]];
(* the values of a point: a number must be real and finite (an imaginary value would give a negative chi2 row) *)
pointValueCheck[fn_String, point_, what_String] := Module[{bad},
  bad = Select[Cases[Flatten[{point}], (Rule | RuleDelayed)[_, v_] :> v],
    !accessorRealQ[#] && (NumericQ[#] || MatchQ[#, _DirectedInfinity | Indeterminate | ComplexInfinity]) &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- the values of the ", what, " must be real, finite numbers; got ",
          ToString[First[bad], InputForm], "."];
    Abort[]]];
(* Auto-unwrap LikelihoodObject so callers can pass either form. *)
EvalPullTable[LikelihoodObject[asc_Association], args___] :=
  EvalPullTable[asc, args];
(* a point given as an Association or as one rule *)
EvalPullTable[lik_Association, p_Association, opts:OptionsPattern[]] := EvalPullTable[lik, Normal[p], opts];
EvalPullTable[lik_Association, r:(_Rule | _RuleDelayed), opts:OptionsPattern[]] := EvalPullTable[lik, {r}, opts];
EvalPullTable[lik_Association, evalPoint_List, opts:OptionsPattern[]] /;
  checkOptionNames[EvalPullTable, Hold[{opts}], Keys[Options[EvalPullTable]]] :=
  Module[{mode = OptionValue["Bins"], dig = OptionValue["Digits"], recs, rnd},
    binsModeCheck["EvalPullTable", mode]; rankByCheck["EvalPullTable", OptionValue["RankBy"]];
    If[!(dig === Automatic || (IntegerQ[dig] && dig > 0)),
      Print["ERROR: EvalPullTable -- \"Digits\" must be Automatic (unrounded) or a positive integer; got ",
            ToString[dig, InputForm], "."];
      Abort[]];
    recs = pullRowsData["EvalPullTable", lik, evalPoint, OptionValue["Reference"], OptionValue["AllowAbsent"], mode, All,
                        OptionValue["RankBy"]];
    If[recs === $Failed, Return[$Failed]];
    rnd = If[dig === Automatic, Identity, sigRound[#, dig] &];
    Map[Function[r, Join[<|"Observable" -> r["Observable"]|>,
        If[KeyExistsQ[r, "Bin"], <|"Bin" -> r["Bin"]|>, <||>],
        <|"Experiment" -> r["Experiment"], "Chi2" -> rnd[r["Chi2"]], "Chi2Ref" -> rnd[r["Chi2Ref"]],
          "DeltaChi2" -> rnd[r["DeltaChi2"]], "DeltaPull" -> rnd[r["DeltaPull"]],
          "Shift" -> If[NumericQ[r["Shift"]], rnd[r["Shift"]], r["Shift"]], "Name" -> r["Name"]|>]], recs]];
EvalPullTable[args___] := (
  Print["ERROR: EvalPullTable -- expected EvalPullTable[lik, point, opts], the point a list of rules or an ",
        "Association; got arguments with heads ", ToString[Head /@ {args}, InputForm], "."];
  Abort[]);
(* x to d significant figures, as a machine number *)
sigRound[x_, d_Integer] := If[x == 0, 0., N[dcRoundDigits[x, d]]];
(* x to d significant figures, as a string with its trailing zeros (99.0, 0.0300), as mantissa x 10^e
   below 1e-5 and above 1e6 (BoundTable) *)
sigString[x_, d_Integer] := Module[{r, e, k},
  If[x == 0, Return["0"]];
  r = N[dcRoundDigits[x, d]]; e = Floor[Log10[Abs[r]]]; k = d - 1 - e;
  Which[e < -5 || e > 5, sigString[r/10.^e, d] <> "\[Times]10^" <> ToString[e],
        k > 0, ToString[NumberForm[r, {Infinity, k}, NumberPadding -> {"", "0"}]],
        True, ToString[Round[r]]]];

(* pullRowsData[fn, lik, point, reference, allowAbsent, mode, which] -- the pull rows of lik at the point
   against the reference (Automatic: the stored reference, the SM point), ranked by the rule ("DeltaChi2",
   "DeltaPull" or "Shift"; largest first, among equal ones by name and experiment, then in their order), each
     <|"Observable" -> the observable's label (a prior row: its name),
       "Bin" -> the label of a bin (only when the label names one under mode): for a row of one bin
                ("Pulls" -> "bins") that bin, with its range when it is kinematic; for a row of several
                bins the bin that the rule ranks first (pullTopBin), found for the rows in `which` (All,
                or 1: the first row only, for ConstrainingObs),
       "Experiment", "Chi2", "Chi2Ref", "DeltaChi2", "DeltaPull", "Shift" (unrounded),
       "Obs" -> {observable, bin or None} or None, "Name" -> the observable or the row's name,
       "BinIndex" -> the bin or None|>;
   $Failed (after an ERROR) without pull rows. Rows are ranked by their exact values. *)
(* a pull row must be a real number at a real point (an imaginary override would give a complex row, and the ranking
   would compare complex numbers), as in Chi2Function *)
pullRealCheck[fn_String, names_List, vE_List, vR_List] := Module[{bad},
  bad = Select[Range[Length[vE]], !(accessorRealQ[vE[[#]]] && accessorRealQ[vR[[#]]]) &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- the chi2 of the row ", ToString[names[[First[bad]]]], " is not a real, finite number at this ",
          "point (", ToString[vE[[First[bad]]], InputForm], "): its prediction is not real there (an override that is not ",
          "real, or a coefficient that is)."];
    Abort[]]];
pullRowsData[fn_String, likIn_Association, evalPoint_List, refIn_, allowAbsent_, mode_, which_, rule_ : "DeltaChi2"] := Module[
  {lik, pa, src, srcR, refPt, rows, ids, vE, vR, dp, dc, sh, key, ord, rE, rR, needQ, at, pullTable,
   varsCache, atPoint, evalSyms, refSyms, names, i, ref = If[AssociationQ[refIn], Normal[refIn], refIn]},
  pointShapeCheck[fn, evalPoint, "point"]; pointValueCheck[fn, evalPoint, "point"];
  If[ref =!= Automatic, pointShapeCheck[fn, ref, "\"Reference\""]; pointValueCheck[fn, ref, "\"Reference\""]];
  pointNamesCheck[fn, likIn, evalPoint, allowAbsent];
  pointNamesCheck[fn, likIn, ref, allowAbsent];
  (* a model likelihood: the point (and an explicit reference point) in the coordinates of the likelihood
     underneath (block "MODELS"); the default reference is the SM point, as for every likelihood *)
  If[modelLikQ[likIn],
    at = modelAtPoint[fn, likIn, evalPoint];
    Return[pullRowsData[fn, at["Lik"], at["Point"],
      If[ref === Automatic, Automatic, modelAtPoint[fn, likIn, ref]["Point"]], True, mode, which, rule]]];
  assignedVariablesCheck[fn, likIn];
  (* a symbolic high scale: at the value the point gives it *)
  lik = scalePrep[fn, likIn, evalPoint];
  refPt = If[ref === Automatic, {}, ref];
  pa = Lookup[lik, "PullArrays", Missing["NotBuilt"]]; src = pullSource[lik];
  If[AssociationQ[pa] && AssociationQ[src],
    rows = pa["Rows"];
    (* a symbolic high scale: a reference point that names the scale is taken at its own scale;
       one that does not, at the scale of the point *)
    srcR = If[scaleLikQ[likIn] && ListQ[ref] &&
              MemberQ[First /@ Cases[Flatten[ref], _Rule | _RuleDelayed], likIn["Arrays"]["ScaleSymbol"]],
           pullSource[scalePrep[fn, likIn, ref]], src];
    (* the residuals once per point, for the rows and for their bins *)
    rE = arraysResidualsAt[src, evalPoint]; rR = arraysResidualsAt[srcR, refPt];
    vE = N[arraysPullValues[src, rows, evalPoint, rE]];
    vR = N[arraysPullValues[srcR, rows, refPt, rR]];
    pullRealCheck[fn, rows[[All, "Name"]], vE, vR];
    ids = pullRowIds[src, rows];
    dp = MapThread[Sqrt[Max[0., #1]] - Sqrt[Max[0., #2]] &, {vE, vR}];
    dc = vE - vR;
    sh = pullShifts[rows, rE, rR, evalPoint, refPt];
    key = Switch[rule, "DeltaChi2", dc, "DeltaPull", dp, _, sh];
    ord = SortBy[Range[Length[rows]], {-key[[#]] &, {rows[[#]]["Name"], rows[[#]]["Experiment"]} &}];
    needQ[j_] := ListQ[ids[[j]]] && Length[rows[[j]]["Bins"]] > 1 &&
      obsLabelNeedsBin[ids[[j]][[1]], obsLabelData[ids[[j]][[1]]]["NBins"], mode];
    Return[MapIndexed[Function[{j, pos}, Module[{row = rows[[j]], id = ids[[j]], r, bin = None},
        r = <|"Observable" -> If[ListQ[id], obsLabelString[id[[1]], None, mode], rowNameLabel[row]],
              "Experiment" -> row["Experiment"], "Chi2" -> vE[[j]], "Chi2Ref" -> vR[[j]], "DeltaChi2" -> dc[[j]],
              "DeltaPull" -> dp[[j]], "Shift" -> sh[[j]], "Obs" -> id, "Name" -> If[ListQ[id], id[[1]], row["Name"]]|>;
        Which[
          !ListQ[id], Null,
          IntegerQ[id[[2]]] && obsLabelData[id[[1]]]["NBins"] > 1,
            bin = id[[2]];
            If[mode =!= None, r["Bin"] = pullBinLabel[id[[1]], bin, If[mode === Automatic, All, mode]]],
          (which === All || First[pos] <= which) && needQ[j],
            bin = pullTopBin[row, rE, rR, rule];
            If[IntegerQ[bin], r["Bin"] = pullBinLabel[id[[1]], bin, mode]]];
        Append[r, "BinIndex" -> bin]]], ord]]];
  (* Else from the symbolic table (a likelihood without numerical pull rows). *)
  pullTable = lik["PullTable"];
  If[MissingQ[pullTable],
    Print["ERROR: ", fn, " -- this LikelihoodObject has no pull rows ",
          "(built with \"BuildPullTable\" -> False). Call BuildPullTable[lik] ",
          "first, or rebuild with default options."];
    Return[$Failed]];
  evalSyms = First /@ Cases[Flatten[evalPoint], _Rule | _RuleDelayed];
  refSyms  = First /@ Cases[Flatten[refPt], _Rule | _RuleDelayed];
  (* Variables of the full chi^2 column; unmentioned -> 0 (the SM / central-input truth point), so passing
     input shifts in the point / reference evaluates at shifted inputs. *)
  varsCache = likelihoodVariables[#[[3]]] & /@ pullTable;
  atPoint[expr_, vars_, point_, pSyms_] := N[expr /. point /. Thread[DeleteCases[vars, Alternatives @@ pSyms] -> 0]];
  vE = Table[atPoint[pullTable[[i, 3]], varsCache[[i]], evalPoint, evalSyms], {i, Length[pullTable]}];
  vR = Table[If[ref === Automatic, N[pullTable[[i, 4]]], atPoint[pullTable[[i, 3]], varsCache[[i]], refPt, refSyms]],
             {i, Length[pullTable]}];
  pullRealCheck[fn, pullTable[[All, 1]], vE, vR];
  dp = MapThread[Sqrt[Max[0., #1]] - Sqrt[Max[0., #2]] &, {vE, vR}];
  dc = vE - vR;
  (* the shift needs the predictions bin by bin: not in a file with the symbolic rows alone *)
  If[rule === "Shift",
    Print["ERROR: ", fn, " -- \"RankBy\" -> \"Shift\" needs numerical pull rows, which this likelihood does not have; ",
          "rebuild it with BuildLikelihood (or rank by \"DeltaChi2\" or \"DeltaPull\")."];
    Abort[]];
  names = pullTable[[All, 1]];
  ord = SortBy[Range[Length[pullTable]], {-If[rule === "DeltaPull", dp, dc][[#]] &, {names[[#]], pullTable[[#, 2]]} &}];
  Map[Function[j, With[{regQ = StringQ[names[[j]]] && AssociationQ[ObsRegistry] && KeyExistsQ[ObsRegistry, names[[j]]]},
      <|"Observable" -> If[regQ, obsLabelString[names[[j]], None, mode], labelString[Lookup[ObsDisplayNames, names[[j]], names[[j]]]]],
        "Experiment" -> pullTable[[j, 2]], "Chi2" -> vE[[j]], "Chi2Ref" -> vR[[j]], "DeltaChi2" -> dc[[j]],
        "DeltaPull" -> dp[[j]], "Shift" -> Missing["NotAvailable"],
        "Obs" -> If[regQ, {names[[j]], None}, None], "Name" -> names[[j]], "BinIndex" -> None|>]], ord]];

(* pullBinLabel[obs, k, mode] -- the "Bin" entry of a pull row: the label of bin k under mode, except that a
   kinematic bin without a group under All shows its range alone (the observable is the entry beside it) *)
pullBinLabel[obs_, k_Integer, mode_] := With[{d = obsLabelData[obs]},
  If[d["BinKind"] =!= "Channel" && mode === All && !ListQ[d["BinGroups"]] && ListQ[d["BinLabels"]],
    labelString[d["BinLabels"][[k]]], obsLabelString[obs, k, mode]]];

(* pullTopBin[row, rE, rR, rule] -- the bin of a pull row of several bins that the rule ranks first between the
   residuals rE (point) and rR (reference), with a = |rE_i|/sigma_i, b = |rR_i|/sigma_i (sigma_i^2 the variance
   of bin i in the row's own covariance): "DeltaChi2" a^2 - b^2, "DeltaPull" a - b, "Shift" |rE_i - rR_i|/sigma_i;
   the largest value, among equal ones the first; None when the covariance is not positive *)
pullTopBin[row_, rE_, rR_, rule_ : "DeltaChi2"] := Module[{bins = row["Bins"], sg, a, b, d},
  sg = Quiet[Check[Sqrt[Diagonal[Inverse[N[row["W"]]]]], $Failed]];
  If[!VectorQ[sg, Positive], Return[None]];
  a = Abs[N[rE[[bins]]]]/sg; b = Abs[N[rR[[bins]]]]/sg;
  d = Switch[rule, "DeltaChi2", a^2 - b^2, "DeltaPull", a - b, _, Abs[N[rE[[bins]] - rR[[bins]]]]/sg];
  First[Flatten[Position[d, Max[d], {1}, Heads -> False]]]];
(* pullShifts[rows, rE, rR, point, reference] -- per pull row the move of the prediction between the reference
   and the point in units of the error: Sqrt[d.W.d], d the difference of the residuals of its bins (the Delta
   chi2 on Asimov data); a prior row |x(point) - x(reference)|/sigma *)
pullShifts[rows_List, rE_, rR_, pt_List, ref_List] := With[
  {vE = Association[Reverse[Flatten[pt]]], v0 = Association[Reverse[Flatten[ref]]]},
  Map[Function[row, If[KeyExistsQ[row, "Prior"],
      With[{p = row["Prior"]}, N[Abs[(priorKeyValue[p[[1]], Lookup[vE, Key[#], 0.] &] -
                                       priorKeyValue[p[[1]], Lookup[v0, Key[#], 0.] &])/p[[2, 2]]]]],
      With[{d = N[rE[[row["Bins"]]] - rR[[row["Bins"]]]]}, Sqrt[Max[0., Re[d . N[row["W"]] . d]]]]]], rows]];


(* ============================================================
   OBSERVABLE LABELS (docs "Observable labels").
   ObsLabels[obs] = <|"Name" -> label,                  every observable
                      "BinKind" -> "Channel" | "Kinematic", several bins
                      "BinLabels" -> {label, ...},          one per bin
                      "BinGroups" -> {label, ...}|>         optional, kinematic
   from code/ObservableLabels.m (generated; do not edit by hand).
   A label is a string, or Row / Subscript / Superscript / Subsuperscript /
   OverBar of labels. The label of a CHANNEL bin stands alone (a production
   and decay mode, a measurement, an energy of a scan); that of a KINEMATIC
   bin is its range (an angle, a mass, a rapidity), shown after the name, or
   after the bin's group (e.g. the energy of a LEP2 angular distribution),
   only with "Bins" -> All. Without an entry: ObsDisplayNames, the registry's
   "BinLabels" (then "Channel") and the observable's name.
   Option "Bins" of ConstrainingObs, SingleOperatorBounds, BoundTable:
     Automatic (default): the bin of a channel observable (the one whose pull
       changes most, inside the observable that changes most), the group of a
       kinematic bin if it has one, else the observable;
     All: also the range of a kinematic bin;  None: the observable only.
   What these functions return is the label as a string that a notebook
   displays typeset (ToString[label, StandardForm]); ObservableLabel gives
   the label itself, as plain text or as TeX.
   ============================================================ *)
If[!AssociationQ[ObsLabels], ObsLabels = <||>];
$boundsBins = Automatic;
$boundsRankBy = "DeltaChi2";
$labelExprOf = <||>;

binsModeCheck[fn_String, mode_] := If[!MemberQ[{Automatic, All, None}, mode],
  Print["ERROR: ", fn, " -- \"Bins\" must be Automatic, All or None; got ", ToString[mode, InputForm], "."];
  Abort[]];

labelExprQ[_String] := True;
labelExprQ[Row[l_List]] := AllTrue[l, labelExprQ];
labelExprQ[(Subscript | Superscript)[a_, b_]] := labelExprQ[a] && labelExprQ[b];
labelExprQ[Subsuperscript[a_, b_, c_]] := labelExprQ[a] && labelExprQ[b] && labelExprQ[c];
labelExprQ[OverBar[a_]] := labelExprQ[a];
labelExprQ[_] := False;

obsLabelData[obs_] := Module[
  {e = If[AssociationQ[ObsLabels], Lookup[ObsLabels, obs, <||>], <||>],
   reg = If[AssociationQ[ObsRegistry], Lookup[ObsRegistry, obs, <||>], <||>], nb, old},
  (* without the registry entry (a class not loaded): the number of bins of the label entry *)
  nb = Lookup[reg, "NBins", If[ListQ[Lookup[e, "BinLabels", None]], Length[e["BinLabels"]], 1]];
  old = Lookup[reg, "BinLabels", Missing[]];
  <|"Name" -> Lookup[e, "Name", If[AssociationQ[ObsDisplayNames], Lookup[ObsDisplayNames, obs, obs], obs]],
    "NBins" -> nb,
    "BinKind" -> Lookup[e, "BinKind", If[ListQ[old], "Channel", "Kinematic"]],
    "BinLabels" -> Lookup[e, "BinLabels", If[ListQ[old] && Length[old] === nb, old, Missing[]]],
    "BinGroups" -> Lookup[e, "BinGroups", Missing[]]|>];

(* the label of bin k of obs under "Bins" -> mode; k = None: the observable *)
obsLabelExpr[obs_, k_, mode_] := Module[{d = obsLabelData[obs], base},
  If[mode === None || !IntegerQ[k] || d["NBins"] <= 1 || k < 1 || k > d["NBins"], Return[d["Name"]]];
  If[d["BinKind"] === "Channel",
    Return[If[ListQ[d["BinLabels"]], d["BinLabels"][[k]], Row[{d["Name"], " [" <> ToString[k] <> "]"}]]]];
  base = If[ListQ[d["BinGroups"]], d["BinGroups"][[k]], d["Name"]];
  If[mode === All, Row[{base, ", ", If[ListQ[d["BinLabels"]], d["BinLabels"][[k]], "bin " <> ToString[k]]}], base]];

(* must the bin be found for the label of obs (nb bins) under mode? *)
obsLabelNeedsBin[obs_, nb_Integer, mode_] := Module[{d},
  If[mode === None || nb <= 1, Return[False]];
  d = obsLabelData[obs];
  d["BinKind"] === "Channel" || mode === All || ListQ[d["BinGroups"]]];

(* the string that ConstrainingObs and the bounds return; the label behind it is
   remembered for the session (BoundTable outside a notebook, ObservableLabel of
   a returned string) *)
labelString[x_String] := ($labelExprOf[x] = x; x);
labelString[x_] := With[{s = "\!\(\*" <> ToString[labelBoxes[x], InputForm] <> "\)"}, $labelExprOf[s] = x; s];
(* the boxes of a label, the same as ToBoxes[x, StandardForm] makes in a plain kernel; made here
   because the kernel's own typesetting of Row came out as code ("Row[{...}]") when its first use
   in a session had $Notebooks True without a front end *)
labelBoxes[s_String] := ToBoxes[s, StandardForm];
labelBoxes[Row[l_List]] := TemplateBox[labelBoxes /@ l, "RowDefault"];
labelBoxes[Subscript[a_, b_]] := SubscriptBox[labelBoxes[a], labelBoxes[b]];
labelBoxes[Superscript[a_, b_]] := TemplateBox[{labelBoxes[a], labelBoxes[b]}, "Superscript", SyntaxForm -> SuperscriptBox];
labelBoxes[Subsuperscript[a_, b_, c_]] :=
  TemplateBox[{labelBoxes[a], labelBoxes[b], labelBoxes[c]}, "Subsuperscript", SyntaxForm -> SubsuperscriptBox];
labelBoxes[OverBar[a_]] := OverscriptBox[labelBoxes[a], "_"];
labelBoxes[x_] := ToBoxes[x, StandardForm];
obsLabelString[obs_, k_, mode_] := labelString[obsLabelExpr[obs, k, mode]];
labelShow[x_String] := If[TrueQ[$Notebooks], x,
  With[{t = labelText[x]},
    (* the plain text is a returned string too *)
    If[KeyExistsQ[$labelExprOf, x] && !KeyExistsQ[$labelExprOf, t], $labelExprOf[t] = $labelExprOf[x]]; t]];
labelShow[x_] := x;

(* plain text: sigma_ee, mu_ggF^gamma gamma, tbar with a combining macron *)
labelText[s_String] := If[KeyExistsQ[$labelExprOf, s] && !StringQ[$labelExprOf[s]], labelText[$labelExprOf[s]],
  StringReplace[StringDelete[s, Alternatives @@ (FromCharacterCode /@ Range[63424, 63441])],
    "\[ScriptCapitalO]" -> "O"]];
labelText[Row[l_List]] := StringJoin[labelText /@ l];
labelText[Subscript[a_, b_]] := labelText[a] <> "_" <> labelText[b];
labelText[Superscript[a_, b_]] := labelText[a] <> "^" <> labelText[b];
labelText[Subsuperscript[a_, b_, c_]] := labelText[a] <> "_" <> labelText[b] <> "^" <> labelText[c];
labelText[OverBar[a_]] := StringJoin[(# <> "\:0304") & /@ Characters[labelText[a]]];
labelText[x_] := ToString[x];

(* TeX: math in $...$, the qualifier " (...)" and the separator ", " as text *)
$labelTeXChars = {"\[Alpha]" -> "\\alpha ", "\[Beta]" -> "\\beta ", "\[Gamma]" -> "\\gamma ", "\[Delta]" -> "\\delta ",
  "\[Theta]" -> "\\theta ", "\[Mu]" -> "\\mu ", "\[Nu]" -> "\\nu ", "\[Sigma]" -> "\\sigma ", "\[Tau]" -> "\\tau ",
  "\[Phi]" -> "\\phi ", "\[Pi]" -> "\\pi ", "\[CapitalGamma]" -> "\\Gamma ", "\[CapitalDelta]" -> "\\Delta ",
  "\[CapitalLambda]" -> "\\Lambda ", "\[ScriptL]" -> "\\ell ", "\[ScriptCapitalO]" -> "\\mathcal{O}",
  "\[RightArrow]" -> "\\to ", "\[Element]" -> "\\in ", "\[LeftAngleBracket]" -> "\\langle ",
  "\[RightAngleBracket]" -> "\\rangle ", "\[Minus]" -> "-", "\[Prime]" -> "'", "*" -> "^{*}", "%" -> "\\%",
  "&" -> "\\&", "#" -> "\\#", "_" -> "\\_", "$" -> "\\$", "|" -> "\\vert "};
(* in a sub- or superscript every Latin letter is upright (particles, processes); on the line
   a single letter is italic (a symbol), a word upright *)
labelTeXMath[x_] := labelTeXMath[x, False];
labelTeXMath["*", _] := "*";
labelTeXMath[s_String, up_] := Module[{t = StringReplace[s, "cos" -> "\:E000"]},
  StringJoin[Map[Which[
      # === "\:E000", "\\cos ",
      StringMatchQ[#, RegularExpression["[A-Za-z]+"]] && (up || StringLength[#] > 1), "\\mathrm{" <> # <> "}",
      # === " ", "\\,",
      True, StringReplace[#, $labelTeXChars]] &,
    StringCases[t, RegularExpression["\:E000|[A-Za-z]+|[0-9.]+|."]]]]];
labelTeXMath[Row[l_List], up_] := StringJoin[labelTeXMath[#, up] & /@ l];
labelTeXMath[Subscript[a_, b_], up_] := "{" <> labelTeXMath[a, up] <> "}_{" <> labelTeXMath[b, True] <> "}";
labelTeXMath[Superscript[a_, b_], up_] := "{" <> labelTeXMath[a, up] <> "}^{" <> labelTeXMath[b, True] <> "}";
labelTeXMath[Subsuperscript[a_, b_, c_], up_] :=
  "{" <> labelTeXMath[a, up] <> "}_{" <> labelTeXMath[b, True] <> "}^{" <> labelTeXMath[c, True] <> "}";
labelTeXMath[OverBar[a_], up_] := "\\bar{" <> labelTeXMath[a, up] <> "}";
labelTeXMath[x_, up_] := labelTeXMath[ToString[x], up];
labelTeXText[s_String] := StringJoin[Map[If[StringMatchQ[#, RegularExpression["[\\x{0370}-\\x{03FF}\\x{2113}\\x{2192}]"]],
    "$" <> StringTrim[StringReplace[#, $labelTeXChars]] <> "$", StringReplace[#, {"%" -> "\\%", "&" -> "\\&",
      "#" -> "\\#", "_" -> "\\_", "$" -> "\\$"}]] &, Characters[s]]];
labelTeXFlat[Row[l_List]] := Join @@ (labelTeXFlat /@ l);
labelTeXFlat[x_] := {x};
labelTeXTextQ[s_String] := s === ", " || StringMatchQ[s, " (" ~~ ___ ~~ ")"];
labelTeXTextQ[_] := False;
labelTeX[x_] := StringJoin[Map[If[labelTeXTextQ[First[#]], StringJoin[labelTeXText /@ #],
      "$" <> StringJoin[labelTeXMath /@ #] <> "$"] &,
    SplitBy[labelTeXFlat[x], labelTeXTextQ]]];

(* ObservableLabel[obs], ObservableLabel[obs, bin] (a bin's full label, its
   range included), each with a form "Display" (the label, an expression),
   "Text" or "TeX"; ObservableLabel[string, form] also takes a label that
   ConstrainingObs, SingleOperatorBounds or BoundTable returned in this
   session -- PUBLIC *)
ObservableLabel[obs_String, form_String : "Display"] := observableLabel[obs, None, form];
ObservableLabel[obs_String, k_Integer, form_String : "Display"] := observableLabel[obs, k, form];
ObservableLabel[args___] := (
  Print["ERROR: ObservableLabel -- expected ObservableLabel[observable] or ObservableLabel[observable, bin], ",
        "each with an optional form \"Display\", \"Text\" or \"TeX\"; got ", ToString[{args}, InputForm], "."];
  Abort[]);
observableLabel[obs_String, k_, form_String] := Module[{nb, x, names = If[AssociationQ[ObsRegistry], Keys[ObsRegistry], {}]},
  If[!MemberQ[{"Display", "Text", "TeX"}, form],
    Print["ERROR: ObservableLabel -- the form must be \"Display\", \"Text\" or \"TeX\"; got ", ToString[form, InputForm], "."];
    Abort[]];
  If[k === None && !MemberQ[names, obs] && KeyExistsQ[$labelExprOf, obs],
    x = $labelExprOf[obs];
    Return[Switch[form, "Display", x, "Text", labelText[x], "TeX", labelTeX[x]]]];
  If[!MemberQ[names, obs],
    Print["ERROR: ObservableLabel -- ", ToString[obs, InputForm], " is not an observable of the registry",
          " nor a label returned in this session",
          If[names === {}, ".", " (did you mean " <> ToString[First[Nearest[names, obs]], InputForm] <> "?)."]];
    Abort[]];
  nb = Lookup[ObsRegistry[obs], "NBins", 1];
  If[k =!= None && !(1 <= k <= nb),
    Print["ERROR: ObservableLabel -- ", obs, " has ", nb, " bin", If[nb === 1, "", "s"], "; got bin ", k, "."];
    Abort[]];
  x = If[k === None || nb === 1, obsLabelData[obs]["Name"], obsLabelExpr[obs, k, All]];
  Switch[form, "Display", x, "Text", labelText[x], "TeX", labelTeX[x]]];


(* ============================================================
   ConstrainingObs[lik, evalPoint, "Reference" -> refPoint]
   Returns {label, experiment} of the first row of EvalPullTable under the same "RankBy" (default the
   largest rise of chi2), its label naming the bin under "Bins"; rows ranked by their exact values.
   ============================================================ *)
ConstrainingObs[lik_Association, p_Association, opts:OptionsPattern[]] := ConstrainingObs[lik, Normal[p], opts];
ConstrainingObs[lik_Association, r:(_Rule | _RuleDelayed), opts:OptionsPattern[]] := ConstrainingObs[lik, {r}, opts];
ConstrainingObs[LikelihoodObject[asc_Association], args___] :=
  ConstrainingObs[asc, args];

Options[ConstrainingObs] = {"Reference" -> Automatic, "AllowAbsent" -> False, "Bins" -> Automatic, "RankBy" -> "DeltaChi2"};
ConstrainingObs[lik_Association, evalPoint_List, opts:OptionsPattern[]] /;
  checkOptionNames[ConstrainingObs, Hold[{opts}], Keys[Options[ConstrainingObs]]] :=
  Module[{mode = OptionValue["Bins"], recs, top},
    binsModeCheck["ConstrainingObs", mode]; rankByCheck["ConstrainingObs", OptionValue["RankBy"]];
    recs = pullRowsData["ConstrainingObs", lik, evalPoint, OptionValue["Reference"], OptionValue["AllowAbsent"], mode, 1,
                        OptionValue["RankBy"]];
    If[recs === $Failed || recs === {}, Return[$Failed]];
    top = First[recs];
    {If[ListQ[top["Obs"]], obsLabelString[top["Obs"][[1]], top["BinIndex"], mode], top["Observable"]],
     top["Experiment"]}];
ConstrainingObs[args___] := (
  Print["ERROR: ConstrainingObs -- expected ConstrainingObs[lik, point, opts], the point a list of rules or an ",
        "Association; got arguments with heads ", ToString[Head /@ {args}, InputForm], "."];
  Abort[]);


(* ============================================================
   AddPriors[lik, rules]  --  layer Gaussian priors onto a built
   LikelihoodObject. THE entry point for priors (BuildLikelihood has
   no prior option by design: priors are pure post-processing, so the
   expensive object is built once and prior scenarios are derived in
   milliseconds).

   rules: a List of rules or an Association, each rule one of
     sym -> sigma         Gaussian centered at 0:  ((sym - 0)/sigma)^2
     sym -> {mu, sigma}   off-center Gaussian:     ((sym - mu)/sigma)^2
   sym = a WC (bare or integer-indexed symbol) or a parametric-SM input
   shift SMP["..."]; sigma numeric > 0. An invalid rule is an ERROR
   (skipped with a WARNING, a typo would give a fit without that prior).
   With the parametric SM tables loaded, the only valid SMP symbols are
   the five shifts in SMInputShifts. Ready-made fractional input-shift
   sets (SMP-keyed): SMInputPriorsPDG2025 / SMInputPriorsFCCee.

   Per accepted rule:
     - Chi2 += ((sym - mu)/sigma)^2  (exact symbolic term);
     - pull row appended:
         {"<sym>_prior", "prior", ((sym - mu)/sigma)^2, (mu/sigma)^2}
       (col 3 = the prior's full symbolic chi^2; col 4 = its value at
       the all-zero reference -- 0 for centered priors, (mu/sigma)^2 for
       off-center. Prior rows are EXACT additive contributions to Chi2
       -- unlike observable rows, which drop inter-observable
       correlations);
     - normalized rule accumulated into the "Priors" Options stamp
       (replayed by BuildPullTable; duplicate-symbol WARNs at merge).

   PullTable Missing["NotBuilt"]: rows are skipped now; a later
   BuildPullTable[lik] materializes observable AND prior rows from
   the stamp. Returns a NEW LikelihoodObject; the input is untouched
   (keep the unprimed object as the base for other scenarios).
   ============================================================ *)
(* A prior's key: one variable, or a linear combination of variables with real coefficients,
   e.g. SMP["dmt"] - 0.01736 SMP["dalphas"] (the potential-subtracted top mass). A combination is stored as the
   expanded sum of machine-number multiples of its variables (head Plus or Times); every other key is one variable.
   priorTerms: {{variable, coefficient}, ...}; priorVars: its variables; priorKeyValue[k, f]: its value when each
   variable v has the value f[v]. *)
priorComboQ[k_] := MatchQ[k, _Plus | _Times];
priorTerms[k_] := If[priorComboQ[k], With[{vs = Variables[k]}, Transpose[{vs, Coefficient[k, #] & /@ vs}]], {{k, 1}}];
priorVars[k_] := First /@ priorTerms[k];
priorAllVars[keys_List] := DeleteDuplicates[Join @@ (priorVars /@ keys)];
priorKeyValue[k_, f_] := If[priorComboQ[k], Total[#[[2]] f[#[[1]]] & /@ priorTerms[k]], f[k]];
(* clean row label: SMP["dmt"] -> "dmt", a WC -> its own ToString; a combination: its terms so written *)
priorTermName[v_] := If[MatchQ[v, SMP[_String]], First[v], ToString[v, InputForm]];
priorRowName[sym_] := If[priorComboQ[sym],
  StringReplace[StringRiffle[Map[With[{c = #[[2]], n = priorTermName[#[[1]]]},
      Which[c == 1, "+ " <> n, c == -1, "- " <> n, c < 0, "- " <> ToString[-c] <> " " <> n, True, "+ " <> ToString[c] <> " " <> n]] &,
    priorTerms[sym]], " "], {StartOfString ~~ "+ " -> "", StartOfString ~~ "- " -> "-"}] <> "_prior",
  (If[MatchQ[sym, SMP[_String]], First[sym], ToString[sym]]) <> "_prior"];
priorPullRows[normRules_List] :=
  Map[Function[r,
    {priorRowName[r[[1]]], "prior",
     ((r[[1]] - r[[2, 1]])/r[[2, 2]])^2,
     (r[[2, 1]]/r[[2, 2]])^2}],
    normRules];

(* valid prior LHS: a WC (bare/integer-indexed symbol) OR a parametric-SM
   input shift SMP["..."]. *)
priorSymbolQ[sym_] := isWCQ[sym] || flavorInvariantQ[sym] ||
  If[ListQ[SMInputShifts], MemberQ[SMInputShifts, sym],
     MatchQ[sym, SMP[_String]]];
(* mean and width must be real numbers: NumericQ alone also accepts I *)
priorRealQ[x_] := NumericQ[x] && TrueQ[Im[N[x]] == 0];
(* a linear combination of valid prior symbols with real, nonzero coefficients and no constant term *)
priorComboKeyQ[k_] := !priorSymbolQ[k] && With[{vs = Variables[k]},
  vs =!= {} && AllTrue[vs, priorSymbolQ] &&
    With[{cs = Coefficient[k, #] & /@ vs}, AllTrue[cs, priorRealQ[#] && N[#] != 0 &] &&
      TrueQ[Expand[k - cs . vs] == 0]]];
priorComboNorm[k_] := With[{vs = Variables[k]},
  Total[(With[{x = N[Re[Coefficient[k, #]]]}, Which[x == 1, 1, x == -1, -1, True, x]] #) & /@ vs]];
normalizePriorRule[(Rule | RuleDelayed)[k_, sigma_?priorRealQ]] /;
    priorComboKeyQ[k] && N[sigma] > 0 := priorComboNorm[k] -> {0, N[sigma]};
normalizePriorRule[(Rule | RuleDelayed)[k_, {mu_?priorRealQ, sigma_?priorRealQ}]] /;
    priorComboKeyQ[k] && N[sigma] > 0 := priorComboNorm[k] -> {N[mu], N[sigma]};
normalizePriorRule[(Rule | RuleDelayed)[sym_, sigma_?priorRealQ]] /;
    priorSymbolQ[sym] && N[sigma] > 0 := sym -> {0, N[sigma]};
normalizePriorRule[(Rule | RuleDelayed)[sym_, {mu_?priorRealQ, sigma_?priorRealQ}]] /;
    priorSymbolQ[sym] && N[sigma] > 0 := sym -> {N[mu], N[sigma]};
normalizePriorRule[r_] := (
  Print["ERROR: AddPriors -- invalid prior rule ", r,
        " (expected sym -> sigma or sym -> {mu, sigma} with real mu and sigma > 0, ",
        "sym a Wilson coefficient (bare or integer-indexed symbol), ",
        "an input shift",
        If[ListQ[SMInputShifts],
          " " <> ToString[SMInputShifts, InputForm], " SMP[\"d...\"]"],
        ", or a linear combination of them with real coefficients and no constant, e.g. ",
        "SMP[\"dmt\"] - 0.01736 SMP[\"dalphas\"] -> 0.001449)."];
  Abort[]);

Options[AddPriors] = {"AllowAbsent" -> False};
AddPriors[LikelihoodObject[asc_Association], rules_, opts:OptionsPattern[]] :=
  AddPriors[asc, rules, opts];

AddPriors[lik_Association, rulesRaw_, opts:OptionsPattern[]] /;
  checkOptionNames[AddPriors, Hold[{opts}], Keys[Options[AddPriors]]] := Module[
  {rules, norm, stamped, dupSyms, chi2, pulls, vars, missingSyms, arrays, pullArrays},
  assignedVariablesCheck["AddPriors", lik];
  If[!BooleanQ[OptionValue["AllowAbsent"]],
    Print["ERROR: AddPriors -- \"AllowAbsent\" must be True or False; got ", ToString[OptionValue["AllowAbsent"], InputForm], "."];
    Abort[]];
  rules = Which[
    AssociationQ[rulesRaw], Normal[rulesRaw],
    ListQ[rulesRaw],        rulesRaw,
    True,
      Print["ERROR: AddPriors -- rules must be a List of rules or an ",
            "Association; got ", Head[rulesRaw], "."];
      Return[$Failed]];
  norm = DeleteMissing[normalizePriorRule /@ rules];
  If[norm === {},
    Print["WARNING: AddPriors -- no valid prior rules; ",
          "returning lik unchanged."];
    Return[LikelihoodObject[lik]]];
  (* (their priors are part of the build: "SMInputPriors") *)
  smInputsGoneCheck["AddPriors", lik, priorAllVars[First /@ norm]];
  (* every name of a prior: a variable of the likelihood, an independent Wilson coefficient, a flavor parameter
     or an SM-input shift, as for a point of EvalPullTable (a typo such as CHDD, or the dependent component
     Cll[2, 1, 1, 2], would give a prior that constrains nothing) *)
  pointNamesCheck["AddPriors", lik, Thread[priorAllVars[First /@ norm] -> 0], OptionValue["AllowAbsent"],
    "A prior on a symbol that the likelihood does not have would be its only constraint: put it on a likelihood " <>
    "that has the symbol, or give \"AllowAbsent\" -> True to add it as a new variable."];
  (* a prior on a combination: on likelihoods whose arrays are in the coordinates *)
  With[{cmb = Select[First /@ norm, priorComboQ]}, If[cmb =!= {} && !modelLikQ[lik] &&
      AssociationQ[Lookup[lik, "Arrays", None]] && scaleArraysQ[lik["Arrays"]],
    Print["ERROR: AddPriors -- a prior on a combination (", ToString[First[cmb], InputForm], ") is not available for ",
          "a likelihood with a symbolic high scale in this version. Put priors on single variables, or build it at a ",
          "number for the scale."];
    Abort[]]];
  (* a model likelihood: priors on its parameters and SM input shifts, beside the arrays underneath *)
  If[modelLikQ[lik], Return[modelAddPriors[lik, norm]]];
  (* on a likelihood with a flavor symmetry: no prior on a coefficient
     that the symmetry ties to a parameter or forbids *)
  With[{st = flavorStamp[lik["Options"]]}, If[st =!= None,
    flavorNeed["AddPriors"]; flavorPriorCheck["AddPriors", st, priorAllVars[First /@ norm]];
    (* the new symbols and the coordinates together: one symbol per coefficient name *)
    With[{clash = flavorNameClash[Join[Lookup[lik, "Variables", {}], priorAllVars[First /@ norm]]]}, If[clash =!= {},
      Print["ERROR: AddPriors -- a prior names a coefficient or parameter with a symbol of another context than ",
            "the likelihood's: ", flavorClashText[clash], ". It would be a second coordinate for the same parameter."];
      Abort[]]]]];
  (* on a likelihood whose coordinates are the coefficients at the high
     scale (Maeli's own running, or "Coefficients"): one symbol per
     coefficient name, as with a symmetry (a prior on Other`CHD would make
     a second coordinate beside CHD) *)
  If[flavorStamp[lik["Options"]] === None &&
     (coefficientStamp[lik["Options"]] =!= All || nativeStampQ[lik["Options"]]),
    With[{clash = flavorNameClash[Join[Lookup[lik, "Variables", {}], priorAllVars[First /@ norm]]]}, If[clash =!= {},
      Print["ERROR: AddPriors -- a prior names a coefficient with a symbol of another context than ",
            "the likelihood's: ", flavorClashText[clash], ". It would be a second coordinate for the same coefficient."];
      Abort[]]]];
  (* on a likelihood restricted to some coefficients ("Coefficients"): no
     prior on a coefficient that is zero there *)
  With[{cs = coefficientStamp[lik["Options"]]}, If[cs =!= All,
    With[{out = Select[priorAllVars[First /@ norm], coordLikeQ[#] && !MemberQ[coordKey /@ cs, coordKey[#]] &]},
      If[out =!= {},
        Print["ERROR: AddPriors -- a prior on ", ToString[out, InputForm], ": this likelihood was built with ",
              "\"Coefficients\" -> ", ToString[Short[InputForm[cs], 2]], ", every other coefficient is zero at ",
              "the high scale, and a prior would bring it back as a coordinate."];
        Abort[]]]]];
  stamped = Lookup[lik["Options"], "Priors", {}];
  dupSyms = Select[Tally[First /@ Join[stamped, norm]], #[[2]] > 1 &];
  If[dupSyms =!= {},
    Print["WARNING: AddPriors -- multiple priors on: ",
          First /@ dupSyms,
          ". All terms are kept (chi^2 sums them)."]];
  vars = lik["Variables"];
  missingSyms = Select[priorAllVars[First /@ norm], !MemberQ[vars, #] &];
  If[missingSyms =!= {},
    Print["NOTE: AddPriors -- ", ToString[missingSyms, InputForm], " are not variables of this likelihood; the prior ",
          "is their only constraint here (it acts after a merge with a likelihood that has them)."]];
  (* each part that the likelihood has: the symbolic chi2 and pull table
     (a missing one stays missing), the arrays (the rules appended to their
     priors, a zero column for each new symbol) and the pull rows *)
  chi2 = likChi2[lik];
  If[!MissingQ[chi2],
    chi2 = chi2 + Total[((#[[1]] - #[[2, 1]])/#[[2, 2]])^2 & /@ norm]];
  pulls = lik["PullTable"];
  If[!MissingQ[pulls], pulls = Join[pulls, priorPullRows[norm]]];
  arrays = Lookup[lik, "Arrays", Missing["NotBuilt"]];
  If[AssociationQ[arrays],
    arrays = If[scaleArraysQ[arrays],
      (* a symbolic high scale: the priors are kept beside the slot arrays *)
      <|arrays, "Priors" -> Join[arrays["Priors"], norm],
        "Variables" -> Union[arrays["Variables"], First /@ norm], "ID" -> CreateUUID["scale-"]|>,
      arraysWiden[<|arrays, "Priors" -> Join[arrays["Priors"], norm]|>,
                  Union[arrays["Variables"], priorAllVars[First /@ norm]]]]];
  pullArrays = Lookup[lik, "PullArrays", Missing["NotBuilt"]];
  If[AssociationQ[pullArrays],
    pullArrays = <|pullArrays, "Rows" -> Join[pullArrays["Rows"], pullPriorRows[norm]]|>];
  If[MissingQ[chi2] && !AssociationQ[arrays],
    Print["ERROR: AddPriors -- this likelihood has neither a symbolic chi2 nor arrays."];
    Abort[]];
  LikelihoodObject @ <|
    lik,
    "Chi2"      -> chi2,
    "PullTable" -> pulls,
    "Variables" -> If[AssociationQ[arrays], arrays["Variables"], likelihoodVariables[chi2]],
    If[KeyExistsQ[lik, "Arrays"] || AssociationQ[arrays], "Arrays" -> arrays, {}],
    If[KeyExistsQ[lik, "PullArrays"], "PullArrays" -> pullArrays, {}],
    "Options"   -> <|Normal[lik["Options"]],
                     "Priors" -> Join[stamped, norm]|>
  |>];


(* ============================================================
   Block-selection API (4-level hierarchy)

       era in {"Current", "Future"}
       class in the classes present in code/ (e.g. "ZandWpole_ee",
                "Top_LHC", "Higgs_LHC", "AbovePole_ee")
       (* ZandWpole_ee = e+e- Z/W-pole data only. *)
       (* Higgs_LHC = signal strengths + di-Higgs. *)
       subclass in depends-on-class (e.g. tt, 4top, Z_pole, signal_strength)

   The accessor is GetObservables (below), with PrintObservables.
   ============================================================ *)

(* Scenario filter: kept iff Experiment NOT a Future Pole scenario
   (FCCee0-3) OR matches the requested scenario.
   Current-era blocks always pass (scenario only relevant for Future). *)
scenarioOK[block_, scenario_String] :=
  block["Era"] === "Current" ||
  !MemberQ[$futureScenarioExpts, block["Experiment"]] ||
  block["Experiment"] === scenario;

(* Internal: union of all blocks. The
   ZandWpole_ee data live in DatasetRegistry as named scenario bundles
   (keys "LEP", "FCCee0"-"FCCee3"); all other datasets
   live in DatasetSingletons and DatasetGroups. *)
unfilteredBlocks[] := Join[
  Flatten[Values[DatasetRegistry], 1],
  If[ValueQ[DatasetSingletons], DatasetSingletons, {}],
  If[ValueQ[DatasetGroups],     DatasetGroups,     {}]];

(* The synthetic singleton block for obsName taken out of origBlock
   (GetObservables' observable level). *)
isolatedBlock[origBlock_, obsName_String] := <|
  "Name"        -> obsName <> "@" <> origBlock["Experiment"] <> "_isolated",
  "Era"         -> Lookup[origBlock, "Era",      Missing[]],
  "Class"       -> Lookup[origBlock, "Class",    Missing[]],
  "Subclass"    -> Lookup[origBlock, "Subclass", Missing[]],
  "Subclasses"  -> Lookup[origBlock, "Subclasses",
                          {Lookup[origBlock, "Subclass", Missing[]]}],
  "Observables" -> {obsName},
  "Experiment"  -> origBlock["Experiment"]
|>;


(* ============================================================
   GetObservables[era, class, subclass, block, observable, opts]
   One accessor for the whole tree
       era -> class -> subclass -> block name -> observable.

   Each level takes a String, a List of Strings, or All (no filter).
   Names within a level are OR-ed, levels are AND-ed. Only the era is
   required; omitted levels are All. Always returns a List of blocks.

   - Subclass level matches a block's full "Subclasses" list, so a
     block spanning several subclasses (e.g. a luminosity group of two
     measurements) is returned WHOLE for either subclass (it cannot be
     split: shared correlated luminosity), with a NOTE naming its other
     observables.
   - Observable level: All (or omitted) keeps blocks intact; names return
     synthetic singleton blocks, with ONE warning
     per call when correlations with other observables are dropped
     (blocks with a block CorrMat or SharedSys).
   - Unknown names at any level stop with an ERROR + "did you mean";
     a valid but empty selection returns {} with a NOTE.
   Options (Future era only; Current blocks are unaffected):
     Collider   -> "FCCee" (the default and only value).
     EWPOTheory -> "S1" (default) | "S0" | "S2" | "S3"
         theory uncertainties of the future Z/W-pole data:
         S0 conservative SM prediction + conservative extraction errors,
         S1 aggressive SM prediction + conservative extraction, S2 both
         aggressive, S3 none (experimental errors only); it picks one of
         the four stored pole scenarios FCCee0-3 (FCCeeN = SN); the
         default = FCCee1.
   Option (both eras):
     "Experiment" -> All (default) | a String | a List of Strings
         keeps the blocks of those experiments: one experiment of an
         observable measured by several (AeLR and AtauLR: LEP, SLD), e.g.
         GetObservables["Current", All, All, All, "AeLR",
         "Experiment" -> "SLD"]. Unknown names stop with an ERROR.
   ============================================================ *)
Options[GetObservables] = {Collider -> "FCCee", EWPOTheory -> "S1", "Experiment" -> All};

$getObsTheoryIndex = <|"S0" -> "0", "S1" -> "1", "S2" -> "2", "S3" -> "3"|>;
poleScenarioName["FCCee", theory_] := "FCCee"  <> $getObsTheoryIndex[theory];
colliderOfExpt[e_String] := If[StringStartsQ[e, "FCCee"], "FCCee", None];
colliderOfExpt[_] := None;

(* each level: All | a String | a flat List of Strings -- so an option rule
   can never be taken for a level. A flat {} at a level is a level (it
   selects nothing): {___String}, not {__String}. An empty list among the
   options -- {{}} at a level, or {} after an option -- is refused (usage
   ERROR): OptionsPattern would read it as "no options", widening the level
   to All. *)
getObsEmptyListQ[l_List] := l === {} || AnyTrue[l, getObsEmptyListQ];
getObsEmptyListQ[_] := False;
GetObservables[era : (All | _String | {___String}),
               class    : (All | _String | {___String}) : All,
               subclass : (All | _String | {___String}) : All,
               block    : (All | _String | {___String}) : All,
               obs      : (All | _String | {___String}) : All,
               opts : OptionsPattern[]] /;
  !AnyTrue[{opts}, getObsEmptyListQ] &&
  checkOptionNames[GetObservables, Hold[{opts}], Keys[Options[GetObservables]]] :=
  getObservablesImpl[era, class, subclass, block, obs,
    OptionValue[GetObservables, {opts}, Collider],
    OptionValue[GetObservables, {opts}, EWPOTheory],
    OptionValue[GetObservables, {opts}, "Experiment"]];

GetObservables[args___] := (
  Print["ERROR: GetObservables -- expected GetObservables[era, class, subclass, ",
        "block, observable, opts], each level a String, a flat List of Strings or All ",
        "(only era required); got GetObservables[",
        StringRiffle[ToString[#, InputForm] & /@ {args}, ", "], "]."];
  Abort[]);

getObservablesImpl[era_, cls_, sub_, blk_, obs_, collider_, theory_, expt_] := Module[
  {lvl, check, fail, scen, tree, pool, eraL, clsL, subL, blkL, obsL, exptL, subsOf,
   named, droppedByOpts, kept, result, corr, extra, b, o},
  lvl[All] = All; lvl[s_String] := {s}; lvl[l_List] := DeleteDuplicates[l];
  fail[msg__] := (Print["ERROR: GetObservables -- ", msg]; Abort[]);
  (* unknown names -> ERROR with a did-you-mean; list the valid names
     only when the level is short *)
  (* everywhere: the names of that level in all blocks, so that a real name outside this selection is said to
     be one (and does not get an unrelated "did you mean"); names that
     contain the given string are suggested first ("CMS" -> CMS_138ifb, CMS_3000ifb, ...) *)
  check[what_, given_, valid_, everywhere_ : {}] := If[given =!= All,
    With[{bad = Select[given, !MemberQ[valid, #] &]},
      If[bad =!= {},
        fail["unknown ", what, " name(s): ",
          StringRiffle[Function[n, "\"" <> n <> "\"" <> Which[
              n === "All", " (use the symbol All, without quotes)",
              MemberQ[everywhere, n], " (it exists, but not in the blocks that the other arguments select)",
              valid === {}, "",
              StringQ[n] && Select[valid, StringContainsQ[#, n, IgnoreCase -> True] &] =!= {},
                " (did you mean " <> StringRiffle[("\"" <> # <> "\"") & /@
                  Take[Select[valid, StringContainsQ[#, n, IgnoreCase -> True] &], UpTo[3]], " or "] <> "?)",
              True, " (did you mean \"" <> First[Nearest[valid, n,
                DistanceFunction -> (EditDistance[ToLowerCase[#1], ToLowerCase[#2]] &)]] <> "\"?)"]] /@ bad, ", "],
          If[Length[valid] <= 12,
            ". Valid " <> what <> " names here: " <> StringRiffle[Sort[valid], ", "] <> ".",
            " (" <> ToString[Length[valid]] <> " valid names here; " <> Switch[what,
              "observable", "Union @@ Lookup[GetObservables[era, ...], \"Observables\"] lists those of a selection",
              "experiment", "Union[Lookup[GetObservables[era, ...], \"Experiment\"]] lists those of a selection",
              "block", "Lookup[GetObservables[era, ...], \"Name\"] lists those of a selection",
              _, "PrintObservables shows them"] <> ")."]]]]];

  If[!optionIsQ[collider, {"FCCee"}],
    fail["Collider -> ", ToString[collider, InputForm], " is not allowed; the only value is \"FCCee\" (the default)."]];
  If[!KeyExistsQ[$getObsTheoryIndex, theory],
    fail["EWPOTheory -> ", ToString[theory, InputForm], " is not allowed; use \"S0\" (conservative ",
         "SM prediction and extraction errors), \"S1\" (aggressive SM prediction, conservative ",
         "extraction; the default), \"S2\" (both aggressive) or \"S3\" (experimental errors only)."]];
  scen = poleScenarioName[collider, theory];
  If[!MatchQ[expt, All | _String | {__String}],
    fail["\"Experiment\" -> ", ToString[expt, InputForm], " is not allowed; use All, an experiment's name or a list of names."]];
  exptL = lvl[expt];

  eraL = lvl[era]; clsL = lvl[cls]; subL = lvl[sub]; blkL = lvl[blk]; obsL = lvl[obs];
  (* an empty list at a level selects nothing (OR over no names) *)
  With[{empty = Pick[{"era", "class", "subclass", "block", "observable"},
                     {eraL, clsL, subL, blkL, obsL}, {}]},
    If[empty =!= {},
      Print["NOTE: GetObservables -- empty selection: the ", StringRiffle[empty, ", "],
            " list is empty, so nothing is selected (use All for every name)."];
      Return[{}, Module]]];
  subsOf[b_] := Union[{b["Subclass"]}, Lookup[b, "Subclasses", {}]];

  (* Names are checked against the tree under the chosen parents in ANY
     era (tree = every block, before the era filter), so a real name that
     only exists in the other era gives an empty selection + NOTE, while a
     misspelt one is an ERROR. pool = the era-filtered selection. *)
  check["era", eraL, {"Current", "Future"}];
  tree = unfilteredBlocks[];
  pool = If[eraL === All, tree, Select[tree, MemberQ[eraL, #["Era"]] &]];
  check["class", clsL, Union[#["Class"] & /@ tree]];
  If[clsL =!= All, {tree, pool} = Select[#, MemberQ[clsL, #["Class"]] &] & /@ {tree, pool}];
  check["subclass", subL, Union @@ (subsOf /@ tree), Union @@ (subsOf /@ unfilteredBlocks[])];
  If[subL =!= All, {tree, pool} = Select[#, IntersectingQ[subL, subsOf[#]] &] & /@ {tree, pool}];
  check["block", blkL, #["Name"] & /@ tree, #["Name"] & /@ unfilteredBlocks[]];
  If[blkL =!= All, {tree, pool} = Select[#, MemberQ[blkL, #["Name"]] &] & /@ {tree, pool}];

  (* EWPOTheory: keep the chosen pole scenario (and only Future blocks of the
     chosen collider, FCC-ee). A block named explicitly but removed here is
     an ERROR naming the option that selects it. *)
  kept = Select[pool, scenarioOK[#, scen] &&
    (#["Era"] =!= "Future" || MemberQ[{None, collider}, colliderOfExpt[#["Experiment"]]]) &];
  If[blkL =!= All,
    droppedByOpts = Complement[#["Name"] & /@ pool, #["Name"] & /@ kept];
    If[droppedByOpts =!= {},
      fail["block(s) ", StringRiffle[droppedByOpts, ", "], " belong to another theory scenario ",
           "(experiment(s) ",
           StringRiffle[DeleteDuplicates[#["Experiment"] & /@
             Select[pool, MemberQ[droppedByOpts, #["Name"]] &]], ", "],
           ") than EWPOTheory -> \"", theory, "\"; set that option to select them."]]];
  pool = kept;
  (* "Experiment": the blocks of those experiments (names checked against the tree under the chosen parents) *)
  If[exptL =!= All,
    check["experiment", exptL, Union[#["Experiment"] & /@ tree], Union[#["Experiment"] & /@ unfilteredBlocks[]]];
    {tree, pool} = Select[#, MemberQ[exptL, #["Experiment"]] &] & /@ {tree, pool}];

  If[obsL === All,
    (* blocks intact; note mixed blocks that bring other subclasses along *)
    result = pool;
    If[subL =!= All,
      extra = Select[
        {#["Name"], Select[#["Observables"],
           !MemberQ[subL, Lookup[Lookup[ObsRegistry, #, <||>], "Subclass", None]] &]} & /@
          Select[result, !MemberQ[subL, #["Subclass"]] &],
        #[[2]] =!= {} &];
      If[extra =!= {},
        Print["NOTE: GetObservables -- returned whole (its observables share a correlated ",
              "uncertainty and cannot be split): ",
              StringRiffle[(#[[1]] <> " also contains " <> StringRiffle[#[[2]], ", "]) & /@ extra,
                "; "], "."]]],
    (* observable level: synthetic singleton blocks *)
    check["observable", obsL, Union @@ (#["Observables"] & /@ tree), Union @@ (#["Observables"] & /@ unfilteredBlocks[])];
    result = Flatten[Table[
      isolatedBlock[b, o], {b, pool}, {o, Select[obsL, MemberQ[b["Observables"], #] &]}], 1];
    corr = Flatten[Table[
      If[Length[b["Observables"]] > 1 && (KeyExistsQ[b, "CorrMat"] || KeyExistsQ[b, "SharedSys"]),
        {o <> " (" <> b["Name"] <> ")"}, {}],
      {b, pool}, {o, Select[obsL, MemberQ[b["Observables"], #] &]}]];
    If[corr =!= {},
      Print["WARNING: GetObservables -- isolated from correlated block(s): ",
            StringRiffle[corr, ", "], ".\n  Their correlations with the other ",
            "observables in those blocks are ignored."]]];

  (* Empty but valid: say why -- the other era, or EWPOTheory. *)
  If[result === {},
    Module[{match = If[obsL === All, tree, Select[tree, IntersectingQ[obsL, #["Observables"]] &]], inEra},
      inEra = If[eraL === All, match, Select[match, MemberQ[eraL, #["Era"]] &]];
      Print["NOTE: GetObservables -- empty selection: the names are valid, but ",
        Which[
          match === {}, "no block combines them",
          inEra === {}, "they exist only in era(s) " <> StringRiffle[Union[#["Era"] & /@ match], ", "],
          True, "EWPOTheory -> \"" <> theory <>
                "\" exclude them (experiment(s) " <>
                StringRiffle[Union[#["Experiment"] & /@ inEra], ", "] <> ")"],
        "."]]];
  result];

(* PrintObservables[lik]: the observables of a likelihood as an indented tree, era (when both),
   class, subclass; a block is named when it holds several observables or one of another name, a block of one
   observable of its own name shows that name alone (those on one line). *)
PrintObservables[lik_LikelihoodObject] := Module[{tree = lik["Observables"], ds = lik["Dataset"], twoEras, show},
  twoEras = ds =!= {} && Length[DeleteDuplicates[Lookup[ds, "Era", None]]] > 1;    (* {}: MergeLikelihoods[{}] *)
  show = Function[{t, ind}, KeyValueMap[Function[{cl, subs},
    Print[ind, cl];
    KeyValueMap[Function[{sb, blocks}, Module[{single, named},
      single = Select[Normal[blocks], #[[2]] === {#[[1]]} &][[All, 1]];
      named = Select[Normal[blocks], #[[2]] =!= {#[[1]]} &];
      Print[ind, "  ", sb];
      Scan[Print[ind, "    ", #[[1]], ": ", StringRiffle[ToString /@ #[[2]], ", "]] &, named];
      If[single =!= {}, Print[ind, "    ", StringRiffle[ToString /@ single, ", "]]]]], subs]], t]];
  Print["Observables of \"", lik["Name"], "\": ", likObservableCount[ds], " in ", Length[ds], " blocks"];
  If[twoEras, KeyValueMap[(Print[#1]; show[#2, "  "]) &, tree], show[tree, ""]];];

(* PrintObservables[...] -- same arguments and options as GetObservables;
   prints that selection grouped era / class / subclass. *)
PrintObservables[args___] := Module[{blocks, rules, byEra, e},
  blocks = GetObservables[args];
  rules  = Cases[Flatten[{args}], _Rule | _RuleDelayed];
  Print["\n--- GetObservables[", StringRiffle[ToString[#, InputForm] & /@ {args}, ", "], "] ---"];
  If[AnyTrue[blocks, #["Era"] === "Future" &],
    Print["  (Future: EWPOTheory -> \"", OptionValue[GetObservables, rules, EWPOTheory], "\")"]];
  Print["  Total blocks: ", Length[blocks]];
  byEra = GroupBy[blocks, #["Era"] &];
  Do[
    Module[{byClass = GroupBy[byEra[e], #["Class"] &], c},
      Do[
        Module[{bySub = GroupBy[byClass[c], #["Subclass"] &], s},
          Print["  ", e, " / ", c, "  (", Length[byClass[c]], " blocks)"];
          Do[Print["    ", StringPadRight[s, 18], "  ", Length[bySub[s]], " block(s):  ",
                   StringRiffle[#["Name"] & /@ bySub[s], ", "]],
             {s, Sort @ Keys[bySub]}]],
        {c, Sort @ Keys[byClass]}]],
    {e, Sort @ Keys[byEra]}];
];


(* ----- Startup summary: side-by-side Current / Future census ----- *)

PrintDatasetSummary[] := Module[
  {bar, currentBlocks, futureBlocks,
   currClassMap, futClassMap, allClasses, c},

  bar = StringRepeat["=", 72];

  (* explicit options: a SetOptions[GetObservables, ...] of the user must not change the census, whose title says S1 *)
  currentBlocks = GetObservables["Current", "Experiment" -> All];
  futureBlocks  = GetObservables["Future", Collider -> "FCCee", EWPOTheory -> "S1", "Experiment" -> All];
  currClassMap  = GroupBy[currentBlocks, #["Class"] &];
  futClassMap   = GroupBy[futureBlocks,  #["Class"] &];
  allClasses    = Sort @ DeleteDuplicates @ Join[
                    Keys[currClassMap], Keys[futClassMap]];

  Print["\nBy era / class / subclass  (Future: EWPOTheory S1 -- the default):"];
  Print["  ", StringPadRight["Class / Subclass", 30],
        StringPadLeft["Current", 10], "  ", StringPadLeft["Future", 10]];
  Print["  ", StringRepeat["-", 60]];
  Do[
    Module[{currC = Lookup[currClassMap, c, {}],
            futC  = Lookup[futClassMap,  c, {}],
            allSubs, s},
      Print["  ", StringPadRight[c, 30],
            StringPadLeft[ToString[Length[currC]], 10], "  ",
            StringPadLeft[ToString[Length[futC]],  10]];
      allSubs = Sort @ DeleteDuplicates @ Join[
        #["Subclass"] & /@ currC, #["Subclass"] & /@ futC];
      Do[
        Module[{nCur = Length[Select[currC, #["Subclass"] === s &]],
                nFut = Length[Select[futC,  #["Subclass"] === s &]]},
          Print["  " <> StringPadRight["    " <> s, 30],
                StringPadLeft[ToString[nCur], 10], "  ",
                StringPadLeft[ToString[nFut], 10]]],
        {s, allSubs}]
    ],
    {c, allClasses}];

  (* Options are NOT listed here (a copy went stale): Options[BuildLikelihood]
     is always current, the documentation has the semantics. *)
  Print[bar];
  Print["\nExample calls:"];
  Print["  BuildLikelihood[\"LEP\",       GetObservables[\"Current\", \"ZandWpole_ee\"]]"];
  Print["  BuildLikelihood[\"top now\",   GetObservables[\"Current\", \"Top_LHC\"]]"];
  Print["  BuildLikelihood[\"top+Higgs\", GetObservables[\"Current\", {\"Top_LHC\", \"Higgs_LHC\"}]]"];
  Print["  BuildLikelihood[\"top subs\",  GetObservables[\"Current\", \"Top_LHC\", {\"tt\", \"4top\"}]]"];
  Print["  BuildLikelihood[\"EWPO+HL-LHC top\", Join[GetObservables[\"Current\", \"ZandWpole_ee\"],"];
  Print["                                          GetObservables[\"Future\", \"Top_LHC\"]]]"];
  Print["  BuildLikelihood[\"MW alone\",  GetObservables[\"Current\", \"ZandWpole_ee\", All, All, \"MW\"]]"];
  Print["\n  Future only:  EWPOTheory -> \"S1\" (default) | \"S0\" | \"S2\" | \"S3\""];
  Print["  BuildLikelihood[\"FCC-ee S2\", GetObservables[\"Future\", \"ZandWpole_ee\", EWPOTheory -> \"S2\"]]"];
  Print["\nAll BuildLikelihood options: Options[BuildLikelihood]   \[CenterDot]   documentation: the Maeli guide in the Mathematica help, docs/UserGuide.pdf"];
  Print[bar];
];



(* ============================================================
   MergeLikelihoods[{lik1, lik2, ...}, opts]

   Combine pre-built likelihoods into one. Math is straightforward:
     Chi2_joint     = Sum_k lik_k["Chi2"]
     PullTable_joint = Flatten[lik_k["PullTable"], 1]
     Dataset_joint   = Flatten[lik_k["Dataset"],   1]

   Hard checks (always abort -- no override):
     1. Block-name overlap. If any block-name appears in more than one
        input, the data is being double-counted. Aborts.
     1b. The same observable under more than one future scenario
        (FCCee0-3), across the inputs (checkScenarioMixing).
     1g. LHC blocks of both eras across the inputs (checkLHCEraMixing):
        an HL-LHC projection contains the Run 2 events.
     The others (one measurement in two inputs, flavor symmetry, "Model",
     the coefficients at the high scale): likCombinationChecks.

   Soft checks (always print a warning, always proceed):
     2. HiScale mismatch of inputs with a running function of the user's
        own (with Maeli's own running it is an ERROR). Their coefficients
        are defined at different high scales, so the summed chi^2 may be
        physically meaningless. The merged result inherits the FIRST
        input's HiScale (deterministic), and a warning is printed listing
        all values seen.
     3. EFTtruncation mismatch. Mixing "Linear" and "Quadratic" inputs
        is mathematically fine but conceptually inconsistent. The merged
        likelihood inherits "Quadratic" if any input had it.

   Options:
     "Name"           Automatic    Joint label. Default = "A + B + ..."
     "Verbose"        -> True      Print a short merge summary.

   Examples:
     lik = MergeLikelihoods[{likLEP, likHLLHCtop}];
     lik = MergeLikelihoods[{lik1, lik2}, "Name" -> "joint"];
   ============================================================ *)

Options[MergeLikelihoods] = {
  "Name"           -> Automatic,
  "Verbose"        -> True,
  (* "BuildPullTable" semantics:
       Inherit (default): merge pulls if every input has them; if any
                          input has Missing["NotBuilt"], merged pulls
                          are also Missing (no rebuilds).
       True             : ensure pulls in output. For each input with
                          Missing pulls, call BuildPullTable[lik] to
                          materialise (using the input's own stamped
                          Overrides/DataOverrides; faithful by construction).
       False            : discard pulls; merged PullTable is Missing. *)
  "BuildPullTable" -> Inherit
};

(* likCombinationChecks[fn, liks]: the checks that a list of likelihoods
   can be summed into one chi2. ERRORs abort, WARNINGs only print. Used by
   MergeLikelihoods and by DeltaChi2 / DeltaChi2Plot with "Combine" -> True.
   CHECK 1a: the same (observable, experiment) in two inputs
   under different block names (a block and an observable isolated from it)
   is an ERROR, as the same block name in two inputs (CHECK 1) is. *)
likCombinationChecks[fn_String, liks_List] := Module[
  {mergeQ = fn === "MergeLikelihoods", names, hiScales, truncations, datasets, pertOrders, smPredictionsList,
   overridesList, dataOverridesList, allBlockNames, dups, pairs, dupPairs, d},
  names             = #["Name"]                                       & /@ liks;
  hiScales          = Lookup[#["Options"], "HiScale", None]           & /@ liks;
  (* "Quadratic" when the stamps lack EFTtruncation, as in a replay *)
  truncations       = Lookup[#["Options"], "EFTtruncation", "Quadratic"] & /@ liks;
  datasets          = #["Dataset"]                                    & /@ liks;
  pertOrders        = Lookup[#["Options"], "PertOrder", "NLO"]        & /@ liks;
  smPredictionsList = Lookup[#["Options"], "SMPredictions", "Best"]   & /@ liks;
  overridesList     = Lookup[#["Options"], "Overrides", {}]           & /@ liks;
  dataOverridesList = Lookup[#["Options"], "DataOverrides", {}]       & /@ liks;

  (* --- CHECK 1: block-name overlap -- HARD ERROR --- *)
  allBlockNames = Flatten[#["Name"] & /@ # & /@ datasets];
  dups = Select[Tally[allBlockNames], #[[2]] > 1 &];
  If[Length[dups] > 0,
    Print[fn, ": ERROR -- block name(s) appear in more than one input:"];
    Do[Print["    ", d[[1]], "  (", d[[2]], "x)"], {d, dups}];
    Print["This would double-count data. Aborting."];
    Abort[]];

  (* --- CHECK 1a: one measurement in two inputs under different block names -- HARD ERROR --- *)
  pairs = Flatten[DeleteDuplicates[Flatten[Function[b, {#, b["Experiment"]} & /@ b["Observables"]] /@ #, 1]] & /@
            datasets, 1];
  dupPairs = Select[Tally[pairs], #[[2]] > 1 &];
  If[dupPairs =!= {},
    Print[fn, ": ERROR -- the same measurement (observable, experiment) is in more than one input, under ",
          "different block names: ", StringRiffle[(#[[1, 1]] <> "@" <> #[[1, 2]] <> " (" <> ToString[#[[2]]] <> "x)") & /@
            Take[dupPairs, UpTo[5]], ", "], If[Length[dupPairs] > 5, ", ...", ""],
          ". This would count it twice (common cause: a block and an observable isolated from it). Aborting."];
    Abort[]];

  (* --- CHECK 1b: one observable under several future scenarios -- HARD ERROR --- *)
  checkScenarioMixing[fn, Flatten[datasets, 1]];

  (* --- CHECK 1g: LHC blocks of both eras across the inputs -- HARD ERROR --- *)
  checkLHCEraMixing[fn, Flatten[datasets, 1]];

  (* --- CHECK 1c: flavor symmetry (ImposeFlavorSymmetry) -- HARD ERROR ---
     the same stamp on every input, or none; and, with a stamp, one symbol
     per coefficient or parameter name (the same name in two contexts
     would be one parameter twice; flavorNameClash: recognised
     coefficients only, a user's own heads are left alone). *)
  Module[{st = flavorStamp[#["Options"]] & /@ liks, clash},
    If[Length[DeleteDuplicates[st]] > 1,
      Print[fn, ": ERROR -- the inputs do not carry the same flavor symmetry ",
            "(lik[\"Options\"][\"FlavorSymmetry\"]): ",
            MapThread[#1 -> If[#2 === None, "none", ToString[#2, InputForm]] &, {names, st}],
            ". Impose the same symmetry on every input", If[mergeQ, ", or merge first and impose it on the result", ""], "."];
      Abort[]];
    If[st[[1]] =!= None,
      clash = flavorNameClash[Flatten[#["Variables"] & /@ liks]];
      If[clash =!= {},
        Print[fn, ": ERROR -- the inputs name the same coefficient with symbols of different ",
              "contexts: ", flavorClashText[clash],
              ". They would be different coordinates of the summed chi2."];
        Abort[]]]];

  (* --- CHECK 1f: models -- HARD ERROR ---
     a likelihood with "Model" only with likelihoods of the same
     model: the same rules (here) and the same scale (CHECK 1d) *)
  Module[{mk = modelKey[#["Options"]] & /@ liks},
    If[Length[DeleteDuplicates[mk]] > 1,
      Print[fn, ": ERROR -- ",
            If[MemberQ[mk, None],
              "a likelihood with \"Model\" can only be combined with likelihoods of the same model (the same rules " <>
                "and the same \"HiScale\"), not with a likelihood in coefficients: ",
              "the inputs are not likelihoods of the same model (their \"Model\" rules differ): "],
            StringRiffle[MapThread[ToString[#1] <> If[#2 === None, " (no model)", " (a model)"] &, {names, mk}], ", "],
            "."];
      Abort[]]];

  (* --- CHECK 1d: the coefficients at the high scale -- HARD ERROR ---
     the same running ("Running",
     "RGLoopOrder", evolution data, and "HiScale" when Maeli ran itself)
     and the same "Coefficients" on every input. *)
  Scan[runningRulesCheck[fn, #["Options"]] &, liks];
  Module[{st = runningKey[#["Options"]] & /@ liks, clash, eff},
    If[Length[DeleteDuplicates[st]] > 1,
      Print[fn, ": ERROR -- the inputs do not have the same coefficients at the high scale: ",
            "{Maeli's own running, \"RGLoopOrder\", evolution data, \"HiScale\", \"Coefficients\"} = ",
            StringRiffle[MapThread[ToString[#1] <> " -> " <> runningKeyText[#2] &, {names, st}], ", "],
            ". Build every input with the same \"HiScale\", \"RGLoopOrder\" and \"Coefficients\"."];
      Abort[]];
    (* with Maeli's own running or "Coefficients" the coordinates are the
       coefficients at the high scale, matched by name: one symbol per
       name (a file from a session with DsixTools and a build without) *)
    If[st[[1, 1]] =!= None || st[[1, 5]] =!= All,
      clash = flavorNameClash[Flatten[#["Variables"] & /@ liks]];
      If[clash =!= {},
        Print[fn, ": ERROR -- the inputs name the same coefficient with symbols of different ",
              "contexts: ", flavorClashText[clash],
              ". They would be different coordinates of the summed chi2. Build the inputs in one ",
              "session (DsixTools loaded before Maeli in all of them, or in none)."];
        Abort[]]];
    (* --- CHECK 1e: running functions -- WARN ONLY ---
       inputs that depend on coefficients and were not run the same way
       through "RGEFunc" (two functions, or one input run and one not):
       the summed coordinates are then not the same coefficients. Maeli
       cannot compare two functions beyond their being the same
       expression. Two inputs whose observables are all overridden
       still warn when their stamped functions differ, although neither
       function was called (harmless). *)
    (* over the LEAVES of the inputs: an input that is itself a merge is
       looked at input by input (as a whole, merge(f, g) with f would be
       silent, and merge(no coefficient, f) with f would warn) *)
    eff = Map[Function[lf, With[{o = lf[[2]]},
        If[Lookup[o, "RGEFunc", None] =!= None && Lookup[o, "HiScale", None] =!= None &&
           !TrueQ[Lookup[o, "BypassRGE", False]], Lookup[o, "RGEFunc", None], None]]],
      Select[Join @@ (runningLeaves[AnyTrue[Lookup[likAssoc[#], "Variables", {}], coordLikeQ], #["Options"]] & /@ liks),
        TrueQ[#[[1]]] && !nativeStampQ[#[[2]]] &]];
    If[Length[DeleteDuplicates[eff]] > 1,
      Print[fn, ": WARNING -- the inputs were not run with the same running function (\"RGEFunc\"): ",
            Length[DeleteDuplicates[eff]], " different ones", If[MemberQ[eff, None], ", one of them no running", ""],
            ". A coefficient of the summed chi2 then stands for different things in different inputs."]]];

  (* --- CHECK 2: HiScale match -- WARN ONLY --- (as numbers: 3000 and 3000. are one scale) *)
  If[Length[DeleteDuplicates[If[NumericQ[#], N[#], #] & /@ hiScales]] > 1,
    Print[fn <> ": WARNING -- mixed HiScale: ", hiScales,
          ". The coefficients of these inputs are defined at different high",
          " scales, so the summed chi^2 may be physically meaningless.",
          If[mergeQ, " Inheriting HiScale = " <> ToString[First[hiScales]] <> " (first input's value).", ""]]];

  (* --- CHECK 3: EFTtruncation match -- WARN ONLY --- *)
  If[Length[DeleteDuplicates[truncations]] > 1,
    Print[fn <> ": WARNING -- mixed EFTtruncation: ", truncations, ".",
          If[mergeQ, " Merged result tagged as \"" <> If[MemberQ[truncations, "Quadratic"], "Quadratic", "Linear"] <>
            "\".", ""]]];

  (* --- CHECK 4: PertOrder match -- WARN ONLY --- *)
  If[Length[DeleteDuplicates[pertOrders]] > 1,
    Print[fn <> ": WARNING -- mixed PertOrder: ", pertOrders, ".",
          If[mergeQ, " Inheriting \"" <> ToString[First[pertOrders]] <> "\" (first input's value).", ""]]];

  (* --- CHECK 5: SMPredictions match -- WARN ONLY --- *)
  If[Length[DeleteDuplicates[smPredictionsList]] > 1,
    Print[fn <> ": WARNING -- mixed SMPredictions: ", smPredictionsList, ".",
          If[mergeQ, " Inheriting \"" <> ToString[First[smPredictionsList]] <> "\" (first input's value).", ""]]];

  (* --- CHECK 6: Overrides match (theory shifts) -- WARN ONLY ---
     Overrides are stored as the actual rule list (not boolean), so they
     can be compared across inputs. *)
  If[Length[DeleteDuplicates[overridesList]] > 1,
    Print[fn <> ": WARNING -- mixed Overrides across inputs. The summed chi^2 is the sum of each input's chi^2 ",
          "(with its own theory overrides baked in)",
          If[mergeQ, "; the merged likelihood inherits the first input's list (length " <>
            ToString[Length[First[overridesList]]] <> ") as metadata only.", "."]]];

  (* --- CHECK 7: DataOverrides match (data-side parameters) -- WARN ONLY --- *)
  If[Length[DeleteDuplicates[dataOverridesList]] > 1,
    Print[fn <> ": WARNING -- mixed DataOverrides across inputs. The summed chi^2 is the sum of each input's chi^2 ",
          "(with its own data overrides baked in)",
          If[mergeQ, "; the merged likelihood inherits the first input's list (length " <>
            ToString[Length[First[dataOverridesList]]] <> ") as metadata only.", "."]]];

  (* --- CHECK 8: ParametricSM consistency -- WARN ONLY; the SM inputs integrated out ("SMInputPriors"): the same
     priors on every input that depends on the SM inputs -- HARD ERROR --- *)
  Module[{pSMs = Lookup[#["Options"], "ParametricSM", False] & /@ liks,
          st = Replace[smInputStamp[#["Options"]], l_List :> Sort[l]] & /@ liks, dep},
    If[AnyTrue[st, # =!= None &],
      dep = smInputsDependQ /@ liks;
      If[Length[DeleteDuplicates[Pick[st, dep]]] > 1,
        Print[fn, ": ERROR -- the inputs do not treat the SM inputs in the same way: ",
              StringRiffle[MapThread[ToString[#1] <> If[#2 === None, " (held at their values or kept as variables)",
                  " (integrated out with the priors " <> ToString[Short[InputForm[#2], 2]] <> ")"] &, {Pick[names, dep], Pick[st, dep]}], ", "],
              ". Build every input that depends on them with the same \"SMInputPriors\"."];
        Abort[]];
      If[!mergeQ && Count[Pick[st, dep], _List] > 1,
        Print[fn, ": ERROR -- more than one of the likelihoods (", StringRiffle[ToString /@ Pick[names, dep], ", "],
              ") has the SM inputs integrated out, so the sum of their chi2 would count the priors more than once. ",
              "Merge them with MergeLikelihoods, which counts them once."];
        Abort[]]];
    If[AllTrue[st, # === None &] && Length[DeleteDuplicates[pSMs]] > 1,
      Print[fn <> ": WARNING -- mixed ParametricSM across ",
            "inputs: ", pSMs, ". Each input's chi^2 keeps its own ",
            "(symbolic or numeric) SM centrals; the shared input-offset ",
            "symbols only appear in the flagged inputs."]]];

  (* --- CHECK 9: duplicate priors across inputs -- WARN ONLY ---
     Priors are additive chi^2 terms; the same symbol primed in two
     inputs is double-counted in the sum. *)
  Module[{priorSyms = First /@ Flatten[Lookup[#["Options"], "Priors", {}] & /@ liks], dupPriors},
    dupPriors = Select[Tally[priorSyms], #[[2]] > 1 &];
    If[dupPriors =!= {},
      Print[fn, ": WARNING -- prior(s) on ",
            First /@ dupPriors, " appear in multiple inputs; the ",
            "summed chi^2 SUMS them (double-counted constraint)."]]];
  Null];

(* the Association of a likelihood given as a LikelihoodObject or as its
   Association (a function of its own, not a local one of
   MergeLikelihoods, where it was not removed when the Module ended) *)
likAssoc[l_] := If[Head[l] === LikelihoodObject, l[[1]], l];

MergeLikelihoods[liks_List, opts:OptionsPattern[]] /;
  checkOptionNames[MergeLikelihoods, Hold[{opts}], Keys[Options[MergeLikelihoods]]] := Module[
  {name           = OptionValue["Name"],
   verbose        = OptionValue["Verbose"],
   buildPullTable = OptionValue["BuildPullTable"],
   tell, names, hiScales, truncations, pertOrders, smPredictionsList,
   overridesList, dataOverridesList, datasets,
   allBlockNames, dups, finalHiScale, finalTrunc, finalPertOrder,
   finalSMPredictions, finalOverrides, finalDataOverrides,
   mergedChi2, mergedPulls, mergedDataset, materializedLiks,
   t0, tStart = AbsoluteTime[], jointName, missingPullsBefore, missingPullsAfter, mergeInputs,
   mergedArrays, mergedPullArrays, hasPulls, d},

  checkBooleanOptions["MergeLikelihoods", {"Verbose" -> verbose}];
  If[!optionIsQ[buildPullTable, {Inherit, True, False}],
    Print["ERROR: MergeLikelihoods -- \"BuildPullTable\" must be Inherit, True or False; got ",
          ToString[buildPullTable, InputForm], "."];
    Abort[]];
  tell = If[verbose, Print[##]&, Null&];
  (* the merge reads the symbolic fields and may replay the inputs: no variable of an input and no
     coefficient may have a value *)
  assignedCoefficientsCheck["MergeLikelihoods"];
  Scan[If[AssociationQ[likAssoc[#]], assignedVariablesCheck["MergeLikelihoods", likAssoc[#]]] &, liks];

  (* Edge case: empty list -> trivial likelihood. Useful as Fold base. *)
  If[liks === {},
    Return[LikelihoodObject @ <|
      "Name"      -> If[name === Automatic, "empty", name],
      "Chi2"      -> 0,
      "PullTable" -> {},
      "Dataset"   -> {},
      "Variables" -> {},
      "Arrays"    -> arraysEmpty[],
      "PullArrays" -> <|"Rows" -> {}, "Source" -> Automatic, "Pulls" -> "blocks"|>,
      "Options"   -> <|
        "RGEFunc"           -> None,
        "HiScale"           -> None,
        "BypassRGE"         -> False,
        "Overrides"         -> {},
        "DataOverrides"     -> {},
        (* a label only (no shifts), like the default *)
        "EFTtruncation"     -> "Linear",
        "PertOrder"         -> "NLO",
        "SMPredictions"     -> "Best",
        "Parallel"          -> False,
        "Verbose"           -> True,
        "BuildPullTable"    -> True,
        "MergeInputs"       -> {}
      |>
    |>]];

  names             = #["Name"]                                       & /@ liks;
  hiScales          = #["Options", "HiScale"]                         & /@ liks;
  (* "Quadratic" when the stamps lack EFTtruncation, as in the checks *)
  truncations       = Lookup[#["Options"], "EFTtruncation", "Quadratic"] & /@ liks;
  datasets          = #["Dataset"]                                    & /@ liks;
  pertOrders        = Lookup[#["Options"], "PertOrder", "NLO"]        & /@ liks;
  smPredictionsList = Lookup[#["Options"], "SMPredictions", "Best"]   & /@ liks;
  overridesList     = Lookup[#["Options"], "Overrides", {}]           & /@ liks;
  dataOverridesList = Lookup[#["Options"], "DataOverrides", {}]       & /@ liks;

  (* the checks of compatible inputs (CHECKs 1 to 9), shared with the
     planes of DeltaChi2 / DeltaChi2Plot with "Combine" -> True *)
  likCombinationChecks["MergeLikelihoods", liks];
  allBlockNames      = Flatten[#["Name"] & /@ # & /@ datasets];
  finalHiScale       = First[hiScales];
  finalTrunc         = If[MemberQ[truncations, "Quadratic"], "Quadratic", "Linear"];
  finalPertOrder     = First[pertOrders];
  finalSMPredictions = First[smPredictionsList];
  finalOverrides     = First[overridesList];
  finalDataOverrides = First[dataOverridesList];


  (* The pull rows of an input: a symbolic table and / or rows in the
     arrays ("PullArrays"). With "BuildPullTable" -> True, an input that
     has neither is materialised by BuildPullTable[lik] (a replay under
     its own stamped options). *)
  hasPulls[l_] := !MissingQ[l["PullTable"]] ||
    AssociationQ[Lookup[likAssoc[l], "PullArrays", Missing["NotBuilt"]]];
  missingPullsBefore = Count[liks, _?(!hasPulls[#] &)];

  (* Single-input fast path: relabel if requested, optionally materialise
     or discard pulls per "BuildPullTable". *)
  If[Length[liks] === 1,
    Module[{singleLik = liks[[1]]},
      Which[
        buildPullTable === True && !hasPulls[singleLik],
          singleLik = BuildPullTable[singleLik],
        buildPullTable === False && hasPulls[singleLik],
          singleLik = LikelihoodObject @ <|
            Normal[likAssoc[singleLik]],
            "PullTable" -> Missing["NotBuilt"],
            "PullArrays" -> Missing["NotBuilt"],
            "Options" -> <|singleLik["Options"], "BuildPullTable" -> False|>|>];
      If[singleLik === $Failed, Return[$Failed]];
      Return[LikelihoodObject @
        If[name === Automatic, likAssoc[singleLik], <|likAssoc[singleLik], "Name" -> name|>]]
    ]];

  jointName = If[name === Automatic, StringRiffle[names, " + "], name];

  tell["Merging ", Length[liks], " likelihoods into \"", jointName, "\" (", Length[allBlockNames], " blocks)",
       If[Length[DeleteDuplicates[truncations]] === 1, ": " <> ToString[finalTrunc], ""],
       If[finalHiScale =!= None, " \[CenterDot] running from " <> progressNumber[finalHiScale] <> " GeV", ""]];

  (* Each part of the result is merged when every input has it, and is
     Missing["NotBuilt"] otherwise: the symbolic chi2 (the sum), the arrays
     (re-indexed to the union of the coordinates), the symbolic pull table
     and the pull rows of the arrays. A result with neither a chi2 nor
     arrays is an ERROR. *)
  mergedChi2 = If[AllTrue[liks, !MissingQ[likChi2[#]] &],
    Total[likChi2 /@ liks], Missing["NotBuilt"]];
  mergedDataset = Flatten[datasets, 1];
  mergedArrays = With[{arrs = Lookup[likAssoc[#], "Arrays", Missing["NotBuilt"]] & /@ liks},
    If[AllTrue[arrs, AssociationQ], arraysMergeAny["MergeLikelihoods", arrs],
      Print["NOTE: MergeLikelihoods -- input(s) ",
            StringRiffle[MapThread[If[AssociationQ[#1], Nothing,
                "#" <> ToString[#3] <> " \"" <> ToString[#2] <> "\""] &,
              {arrs, names, Range[Length[liks]]}], ", "],
            " have no arrays (lik[\"Arrays\"]); the merged likelihood has ",
            "\"Arrays\" -> Missing[\"NotBuilt\"]. Rebuild them with BuildLikelihood."];
      Missing["NotBuilt"]]];
  (* the SM inputs integrated out in more than one input: the chi2 is not the sum (the priors count once) *)
  If[!MissingQ[mergedChi2] && Count[liks, _?(smInputsOf[Lookup[likAssoc[#], "Arrays", None]] =!= None &)] > 1,
    mergedChi2 = Which[
      !AssociationQ[mergedArrays], Missing["NotBuilt"],
      modelArraysQ[mergedArrays],
        With[{c = First[modelSymbolic["MergeLikelihoods", mergedArrays["Under"], mergedArrays["ModelRules"],
                          Lookup[mergedArrays, "Scale", None], None, True]]},
          If[MissingQ[c], c, c + Total[((#[[1]] - #[[2, 1]])/#[[2, 2]])^2 & /@ mergedArrays["Priors"]]]],
      scaleArraysQ[mergedArrays], First[scaleSymbolic["MergeLikelihoods", mergedArrays, None, True]],
      True, arraysSymbolicChi2[mergedArrays]]];
  If[MissingQ[mergedChi2] && !AssociationQ[mergedArrays],
    Print["ERROR: MergeLikelihoods -- some inputs have no symbolic chi2 and others no ",
          "arrays, so the merged likelihood would have neither. Without a chi2: ",
          Pick[names, MissingQ[likChi2[#]] & /@ liks], "; without arrays: ",
          Pick[names, !AssociationQ[Lookup[likAssoc[#], "Arrays", Missing["NotBuilt"]]] & /@ liks],
          ". Rebuild the latter with BuildLikelihood."];
    Abort[]];

  (* Pulls, per "BuildPullTable": Inherit (default) merges them when every
     input has them; True first materialises the inputs without; False
     discards them. *)
  materializedLiks = Switch[buildPullTable,
    True,
      If[missingPullsBefore > 0,
        maeliStep["making the pull rows of " <> ToString[missingPullsBefore] <> " input(s)"]];
      Map[If[hasPulls[#], #, BuildPullTable[#]] &, liks],
    _, liks];
  If[MemberQ[materializedLiks, $Failed], Return[$Failed]];
  (* Mixed forms: every input has pull rows, but some only the symbolic
     table and others only the numerical
     rows ("SymbolicChi2" -> False, or above the size cut). Neither form
     could then be merged. The inputs without numerical rows get them by
     a replay (their Dataset and stamped Options, the registry as it is
     now), and the numerical rows are merged. If a
     replay fails: $Failed under "BuildPullTable" -> True, and under
     Inherit a NOTE and a result without pull rows. *)
  Module[{numQ, n, conv},
    numQ[l_] := AssociationQ[Lookup[likAssoc[l], "PullArrays", Missing["NotBuilt"]]] &&
                AssociationQ[pullSource[likAssoc[l]]];
    If[buildPullTable =!= False && AllTrue[materializedLiks, hasPulls] &&
       !AllTrue[materializedLiks, !MissingQ[#["PullTable"]] &] &&
       !AllTrue[materializedLiks, numQ],
      n = Count[materializedLiks, _?(!numQ[#] &)];
      tell["Rebuilding the pull rows of ", n, " input(s) that have only a symbolic ",
           "pull table, from their stored data and options ..."];
      conv = Map[Function[l, If[numQ[l], l,
          With[{res = CheckAbort[replayPulls[l["Dataset"], Association[Normal[l["Options"]]],
                        {"Verbose" -> TrueQ[verbose]}, False], $Failed]},
            If[res === $Failed, $Failed,
              LikelihoodObject @ <|Normal[likAssoc[l]], "PullArrays" -> res[[2]]|>]]]],
        materializedLiks];
      If[MemberQ[conv, $Failed],
        If[buildPullTable === True, Return[$Failed]];
        Print["NOTE: MergeLikelihoods -- the pull rows of an input that has only a symbolic ",
              "pull table could not be rebuilt (see the ERROR above); the merged ",
              "likelihood has no pull rows. Its chi2 is not affected."],
        materializedLiks = conv]]];
  With[{ok = buildPullTable =!= False && AllTrue[materializedLiks, hasPulls]},
    mergedPulls = If[ok && AllTrue[materializedLiks, !MissingQ[#["PullTable"]] &],
      Flatten[#["PullTable"] & /@ materializedLiks, 1], Missing["NotBuilt"]];
    mergedPullArrays = If[ok && AllTrue[materializedLiks,
          AssociationQ[Lookup[likAssoc[#], "PullArrays", Missing["NotBuilt"]]] &&
            AssociationQ[pullSource[likAssoc[#]]] &],
      Module[{pas, srcs, auto, offs},
        pas  = likAssoc[#]["PullArrays"] & /@ materializedLiks;
        srcs = pullSource[likAssoc[#]] & /@ materializedLiks;
        (* the rows of every input refer to its own arrays: then to the merged ones *)
        auto = AllTrue[pas, #["Source"] === Automatic &] && AssociationQ[mergedArrays];
        offs = Most[FoldList[Plus, 0, arraysNBins /@ srcs]];
        <|"Rows" -> Join @@ MapThread[Function[{pa, off},
             Map[If[KeyExistsQ[#, "Bins"], <|#, "Bins" -> #["Bins"] + off|>, #] &, pa["Rows"]]],
             {pas, offs}],
          "Source" -> If[auto, Automatic, arraysMergeAny["MergeLikelihoods", srcs]],
          "Pulls"  -> pas[[1]]["Pulls"]|>],
      Missing["NotBuilt"]]];
  missingPullsAfter = MissingQ[mergedPulls] && !AssociationQ[mergedPullArrays];
  mergeInputs = Map[
    Function[lik,
      <|"Dataset" -> lik["Dataset"],
        "Options" -> lik["Options"],
        (* does the input depend on a coefficient? (CHECK 1e of a later merge) *)
        "CoefficientsQ" -> AnyTrue[Lookup[likAssoc[lik], "Variables", {}], coordLikeQ]|>],
    liks];

  tell["Done in ", progressSeconds[tStart], " s."];
  (* Inherit non-validated options from first input; override the four
     validated keys with their final (cross-input) values; reflect the
     pull-table presence in "BuildPullTable". *)
  LikelihoodObject @ <|
    "Name"      -> jointName,
    "Chi2"      -> mergedChi2,
    "PullTable" -> mergedPulls,
    "Dataset"   -> mergedDataset,
    "Variables" -> If[AssociationQ[mergedArrays], mergedArrays["Variables"],
                     likelihoodVariables[mergedChi2]],
    "Arrays"    -> mergedArrays,
    If[scaleArraysQ[mergedArrays], "HiScale" -> mergedArrays["ScaleSymbol"], {}],
    (* a model: its rules and scale, as on every input *)
    (* (lik["HiScale"] of the inputs: the scale as given, also under "BypassRGE") *)
    If[modelArraysQ[mergedArrays], {"Model" -> mergedArrays["ModelRules"],
      "HiScale" -> Lookup[likAssoc[liks[[1]]], "HiScale", finalHiScale]}, {}],
    "PullArrays" -> mergedPullArrays,
    "Options"   -> <| liks[[1]]["Options"],
      "HiScale"        -> finalHiScale,
      "EFTtruncation"  -> finalTrunc,
      "PertOrder"      -> finalPertOrder,
      "SMPredictions"  -> finalSMPredictions,
      "Overrides"      -> finalOverrides,
      "DataOverrides"  -> finalDataOverrides,
      (* the SM inputs integrated out: the stamps of the inputs that depend on them (the same on all of them) *)
      With[{d = SelectFirst[liks, smInputsDependQ, None]},
        If[d === None || AllTrue[liks, smInputStamp[#["Options"]] === None &], {},
          {"ParametricSM" -> Lookup[d["Options"], "ParametricSM", False], "SMInputPriors" -> smInputStamp[d["Options"]]}]],
      (* All inputs' priors are inside the summed chi^2; concatenate the
         stamps so the metadata describes the merged object. (Merged
         pull rebuilds go through MergeInputs, so this top-level stamp
         is never replayed -- metadata only.) *)
      "Priors"         -> Flatten[Lookup[#["Options"], "Priors", {}] & /@
                            liks, 1],
      "BuildPullTable" -> !missingPullsAfter,
      "MergeInputs"    -> mergeInputs
    |>
  |>
];


(* ============================================================
   ExportLikelihood[lik, path, opts]
   ImportLikelihood[path, opts]

   Save / load a built LikelihoodObject to / from a file. Useful when
   the build is slow (e.g. LHC data with a running function of your own)
   and the same likelihood is reused across many
   notebooks or fits.

   Saved object includes a FormatVersion tag so future schema changes
   can be detected and (eventually) auto-upgraded. The current
   FormatVersion is 1.

   Format auto-detection:
     .wxf            -> WXF (binary, portable, default)
     .m | .wl        -> Mathematica text (human-readable, slow on big polys)
   Override via "Format" -> "WXF" | "Mathematica".

   Options:
     "Format"   -> Automatic    "WXF" | "Mathematica" | Automatic (from extension)
     "Compress" -> False        Wrap chi2+PullTable in Compress[] before save.
                                Smaller file at the cost of an Uncompress step
                                on load.
     "Verbose"  -> True         Print path + size + timing.

   Example:
     ExportLikelihood[lik, "/tmp/mylik.wxf"];
     lik2 = ImportLikelihood["/tmp/mylik.wxf"];

   Bit-exact round trip is verified by the package's own test suite.
   ============================================================ *)

Options[ExportLikelihood] = {
  "Format"   -> Automatic,
  "Compress" -> False,
  "Verbose"  -> True
};

Options[ImportLikelihood] = {
  "Format"   -> Automatic,
  "Verbose"  -> True
};

(* Internal: pick a format based on the file's extension. *)
inferLikFormat[path_String] := Switch[ToLowerCase[FileExtension[path]],
  "wxf",     "WXF",
  "m"|"wl",  "Mathematica",
  _,         "WXF"     (* default *)
];

(* ExportLikelihood's ERROR: the temporary file (if any) removed, the target left as it was *)
exportFail[path_String, tmp_, why_String] := (If[StringQ[tmp], Quiet[DeleteFile[tmp]]];
  Print["ERROR: ExportLikelihood -- could not write ", path, ": ", why, ". Nothing was exported",
        If[FileExistsQ[path], "; the file that was there is unchanged.", "."]];
  Abort[]);

ExportLikelihood[lik_, path_String, opts:OptionsPattern[]] /;
  checkOptionNames[ExportLikelihood, Hold[{opts}], Keys[Options[ExportLikelihood]]] := Module[
  {format, compress, verbose, data, innerLik, t0, sizeBytes, lname},

  format   = OptionValue["Format"];
  compress = TrueQ[OptionValue["Compress"]];
  verbose  = TrueQ[OptionValue["Verbose"]];

  If[format === Automatic, format = inferLikFormat[path];
    If[!MemberQ[{"wxf", "m", "wl"}, ToLowerCase[FileExtension[path]]],
      Print["NOTE: ExportLikelihood -- the extension of ", path, " is not .wxf, .m or .wl: the file is written as WXF."]]];
  If[!optionIsQ[format, {"WXF", "Mathematica"}],
    Print["ERROR: ExportLikelihood -- unknown Format \"", format,
          "\". Use \"WXF\" or \"Mathematica\"."];
    Abort[]];

  innerLik = If[Head[lik] === LikelihoodObject, lik[[1]], lik];
  If[AssociationQ[innerLik], assignedVariablesCheck["ExportLikelihood", innerLik]];
  lname    = innerLik["Name"];

  data = <|
    "FormatVersion" -> 1,
    "PackageStamp"  -> "Maeli",
    "SavedAt"       -> DateString[],
    "Compressed"    -> compress,
    "Likelihood"    -> If[compress,
      <|innerLik,
        "Chi2"      -> Compress[likChi2[innerLik]],
        "PullTable" -> Compress[innerLik["PullTable"]]|>,
      innerLik]
  |>;

  (* written to a temporary file of its own next to the target, read back without evaluating it, and only then
     renamed over the target: a failed or short write (a full disk) is an ERROR and leaves an existing file
     intact. *)
  t0 = AbsoluteTime[];
  Module[{dir = DirectoryName[ExpandFileName[path]], tmp = None, res, back},
    If[!DirectoryQ[dir], exportFail[path, tmp, "the folder " <> dir <> " does not exist"]];
    tmp = FileNameJoin[{dir, "." <> FileNameTake[path] <> "." <> CreateUUID[] <> ".maeli-tmp"}];
    res = Quiet[Switch[format,
      "WXF",         Export[tmp, data, "WXF"],
      "Mathematica", Put[data, tmp]]];
    If[res === $Failed || !FileExistsQ[tmp], exportFail[path, tmp, "the folder cannot be written"]];
    back = Quiet[Check[Switch[format,
      "WXF",         BinaryDeserialize[ReadByteArray[tmp], HoldComplete],
      "Mathematica", ToExpression[ReadString[tmp], InputForm, HoldComplete]], $Failed]];
    If[!MatchQ[back, HoldComplete[Association[r___]] /; Length[Hold[r]] === Length[data]],
      exportFail[path, tmp, "the file written is incomplete (is the disk full?)"]];
    If[Quiet[RenameFile[tmp, path, OverwriteTarget -> True]] === $Failed, exportFail[path, tmp, "it cannot be replaced"]]];
  sizeBytes = FileByteCount[path];

  If[verbose,
    Print["Exported \"", lname, "\" -> ", path,
          "  (", format,
          If[compress, " + Compress", ""], ", ",
          Round[sizeBytes / 1024], " KB, ",
          ToString[NumberForm[AbsoluteTime[] - t0, {6, 2}]], " s)"]];

  path
];

(* the values of key k at any depth of a file read held (HoldComplete[...]), each as HoldComplete[value]. A WXF file
   read held has atomic associations, which Cases does not look into as rules: they are walked key by key with
   Extract (so that the likelihood under a model is seen too); lists are walked too;
   a text file read held has no atomic association, and Cases finds its rules at any depth *)
heldKeyValues[hh_HoldComplete, k_String] := Which[
  FreeQ[hh, _Association | HoldPattern[(Rule | RuleDelayed)[k, _]]], {},     (* arrays of numbers: nothing to walk *)
  MatchQ[hh, HoldComplete[a_ /; heldAtomicAssocQ[a]]],
    Join @@ Map[Function[key, With[{hv = Extract[hh, {1, Key[key]}, HoldComplete]},
      Join[If[key === k, {hv}, {}], heldKeyValues[hv, k]]]], Keys[First[hh]]],
  MatchQ[hh, HoldComplete[_List]],
    Join @@ Map[heldKeyValues[Extract[hh, {1, #}, HoldComplete], k] &,
      Range[Extract[hh, {1}, Function[e, Length[Unevaluated[e]], HoldAll]]]],
  True,
    Join[Cases[hh, HoldPattern[(Rule | RuleDelayed)[k, v_]] :> HoldComplete[v], Infinity],
         Join @@ (heldKeyValues[#, k] & /@ Cases[hh, a_ /; heldAtomicAssocQ[a] :> HoldComplete[a], Infinity])]];
SetAttributes[heldAtomicAssocQ, HoldAll];
heldAtomicAssocQ[a_] := AtomQ[Unevaluated[a]] && AssociationQ[Unevaluated[a]];
ImportLikelihood[path_String, opts:OptionsPattern[]] /;
  checkOptionNames[ImportLikelihood, Hold[{opts}], Keys[Options[ImportLikelihood]]] := Module[
  {format, verbose, data, fv, lik, t0},

  format  = OptionValue["Format"];
  verbose = TrueQ[OptionValue["Verbose"]];

  If[!FileExistsQ[path],
    Print["ERROR: ImportLikelihood -- file not found: ", path];
    Abort[]];

  If[format === Automatic, format = inferLikFormat[path]];

  t0 = AbsoluteTime[];
  (* the variables as the file has them, read before anything is evaluated: a symbol of the session with a
     value (yy = 0.75, or yy = zz) would replace them while the file is read *)
  Module[{held = Quiet[Check[Switch[format,
        "WXF",         BinaryDeserialize[ReadByteArray[path], HoldComplete],
        "Mathematica", ToExpression[ReadString[path], InputForm, HoldComplete],
        _, $Failed], $Failed]], bad},
    If[Head[held] === HoldComplete,
      bad = DeleteDuplicates[Join[
        Flatten[Cases[#, x : (_Symbol | _Symbol[___]) /; heldChangedQ[x] :> heldAssignment[x], {2}] & /@
          Cases[heldKeyValues[held, "Variables"], HoldComplete[_List]]],
        Flatten[Cases[#, x_Symbol /; heldChangedQ[x] :> heldAssignment[x], {1}] & /@ heldKeyValues[held, "ScaleSymbol"]]]];
      If[bad =!= {},
        Print["ERROR: ImportLikelihood -- variable(s) of the likelihood in ", path, " have a value in this session: ",
              StringRiffle[bad, ", "], ". Reading the file would put that value in place of the variable. Clear them ",
              "(Clear[name], or name[i, j] =.) and import again."];
        Abort[]]]];
  data = Switch[format,
    "WXF",         Import[path, "WXF"],
    "Mathematica", Get[path],
    _, Print["ERROR: ImportLikelihood -- unknown Format \"", format, "\"."]; Abort[]];

  If[!AssociationQ[data] || !KeyExistsQ[data, "FormatVersion"],
    Print["ERROR: ImportLikelihood -- the file does not look like a saved likelihood",
          " (no FormatVersion field)."];
    Abort[]];

  fv = data["FormatVersion"];
  If[fv > 1,
    Print["ERROR: ImportLikelihood -- the file was saved by a newer version of Maeli",
          " (FormatVersion = ", fv, "). MaeliCheckForUpdate[] installs the current release."];
    Abort[]];

  lik = data["Likelihood"];
  If[TrueQ[data["Compressed"]],
    lik = <|lik,
      "Chi2"      -> Uncompress[lik["Chi2"]],
      "PullTable" -> Uncompress[lik["PullTable"]]|>];
  (* WXF leaves a SparseArray inside an Association unevaluated (the
     expression, not the atomic object): evaluate those of the arrays, so
     that they are read back exactly as saved. *)
  Scan[Function[key, If[AssociationQ[Lookup[lik, key, None]],
      lik = <|lik, key -> (lik[key] /. s_SparseArray :> With[{e = s}, e /; True])|>]],
    {"Arrays", "PullArrays"}];
  (* read while one of its variables had a value *)
  assignedVariablesCheck["ImportLikelihood", lik];

  If[verbose,
    Print["Imported \"", lik["Name"], "\" <- ", path,
          "  (", format,
          If[TrueQ[data["Compressed"]], " + Uncompress", ""], ", ",
          "saved ", data["SavedAt"], ", ",
          ToString[NumberForm[AbsoluteTime[] - t0, {6, 2}]], " s)"]];

  LikelihoodObject @ lik
];


(* the load banner. In a notebook: the logo (code/MaeliLogo.m, vector graphics; 220 points wide), then the
   version line in small grey type. In a script or a terminal, or without the logo file: the version line
   alone, bold. $MaeliBanner = "Logo" | "Text", set before loading, forces one of the two ("Logo" e.g. when
   the cells of a notebook are evaluated in a script kernel). Other scripts read the version from this line:
   keep its wording. The lines after it (a link to the guide and one example)
   are printed at the end of Maeli.m, in the same form: maeliBannerLogoQ says which. *)
With[{logo = With[{f = FileNameJoin[{DirectoryName[$InputFileName], "MaeliLogo.m"}]},
               If[($MaeliBanner === "Logo" || ($MaeliBanner =!= "Text" && TrueQ[$Notebooks])) && StringQ[$InputFileName] &&
                  FileExistsQ[f], Quiet[Check[Get[f], $Failed]], $Failed]],
      line = "Maeli " <> If[StringQ[$MaeliVersion], $MaeliVersion <> " ", ""] <> "-- A Mathematica EFT Likelihood."},
  maeliBannerLogoQ = Head[logo] === Graphics;
  If[maeliBannerLogoQ,
    Print[Show[logo, ImageSize -> 220]]; Print[Style[line, FontSize -> 13, GrayLevel[0.3]]],
    Print[Style[line, Bold, FontSize -> 20]]]];

(* scanObsRegistrySchema -- walk every Observable, per-Measurement,
   and emit one INFO line per ambiguous (vector, matrix) combination
   so users see schema oddities at load instead of silently getting
   surprising Sigma assembly. Resolution rules in getObsExpCov.

   Hard error (Abort) on the no-vectors case; INFO otherwise. *)
scanObsRegistrySchema[] := Module[
  {issues = 0, fatal = 0, shapeErrors = 0, obs, measurements, nBin,
   hasCorrMat, hasStatCM, hasSystCM, hasExpErr, hasStatErr, hasSystErr,
   vec, mat, asym, expt, leaf, obsName},
  Do[
    obs = ObsRegistry[obsName];
    nBin = obs["NBins"];
    hasCorrMat = KeyExistsQ[obs, "CorrMat"];
    hasStatCM  = KeyExistsQ[obs, "StatCorrMat"];
    hasSystCM  = KeyExistsQ[obs, "SystCorrMat"];

    (* ---- Shape / dim / symmetry validation. Hard errors are
       collected and reported at end of scan, then Abort.            *)
    Do[  (* per-obs matrix dims + symmetry *)
      mat = Lookup[obs, leaf, Missing[]];
      If[!MissingQ[mat],
        If[Dimensions[mat] =!= {nBin, nBin},
          Print["ERROR [schema] ", obsName, ": ", leaf, " dimensions ",
                Dimensions[mat], " != {", nBin, ", ", nBin, "}"];
          shapeErrors++,
          With[{asymMax = Max[Abs[N[mat] - Transpose[N[mat]]]], pr = corrMatUnitsProblem[mat]},
            If[asymMax > 1.*^-12,
              Print["ERROR [schema] ", obsName, ": ", leaf,
                    " not symmetric (max |M - M^T| = ", asymMax,
                    " > 1e-12)"];
              shapeErrors++];
            (* correlations, not covariances *)
            If[pr =!= "",
              Print["ERROR [schema] ", obsName, ": ", leaf, " is not a correlation matrix: ", pr, "."];
              shapeErrors++]]]],
      {leaf, {"CorrMat", "StatCorrMat", "SystCorrMat", "ThCorrMat"}}];

    (* Matrix-level ambiguity (per-obs, expt-independent). *)
    If[hasCorrMat && (hasStatCM || hasSystCM),
      Print["[schema] ", obsName, ": both Combined CorrMat and Split ",
            "Stat/SystCorrMat present -> CorrMat wins, Split matrices ignored."];
      issues++];

    measurements = Lookup[obs, "Measurements", <||>];
    Do[
      hasExpErr  = KeyExistsQ[measurements[expt], "ExpErr"];
      hasStatErr = KeyExistsQ[measurements[expt], "StatErr"];
      hasSystErr = KeyExistsQ[measurements[expt], "SystErr"];

      (* Per-expt vector-length checks. Hard errors. *)
      Do[
        vec = Lookup[measurements[expt], leaf, Missing[]];
        If[!MissingQ[vec] && Length[vec] =!= nBin,
          Print["ERROR [schema] ", obsName, " (expt ", expt, "): ",
                leaf, " length ", Length[vec], " != NBins ", nBin];
          shapeErrors++],
        {leaf, {"Central", "ExpErr", "StatErr", "SystErr", "ThErr"}}];

      Which[
        (* Case 13: no vectors at all -- hard error *)
        !hasExpErr && !hasStatErr && !hasSystErr,
          Print["ERROR [schema] ", obsName, " (expt ", expt, "): no ",
                "experimental error specified. Provide ExpErr, or ",
                "StatErr/SystErr."];
          fatal++,
        (* Case 10: both Combined and Split vectors present.
           With ExpErr winning the vector axis, Split CMs (if any) also
           become unusable -- they cannot be applied to a Combined
           sigma. So Split inputs are fully ignored in this case. *)
        hasExpErr && (hasStatErr || hasSystErr),
          Print["[schema] ", obsName, " (expt ", expt, "): both Combined ",
                "ExpErr and Split Stat/SystErr present -> ExpErr wins, ",
                "Split vectors and (any) Split CMs ignored. Matrix axis ",
                "uses CorrMat if present, else identity."];
          issues++,
        (* Case 11/12: only one Split vector present *)
        !hasExpErr && hasStatErr && !hasSystErr,
          Print["[schema] ", obsName, " (expt ", expt, "): SystErr missing ",
                "-> defaulted to zero vector."];
          issues++,
        !hasExpErr && !hasStatErr && hasSystErr,
          Print["[schema] ", obsName, " (expt ", expt, "): StatErr missing ",
                "-> defaulted to zero vector."];
          issues++,
        True, Null
      ];

      (* Cross-axis cases (independent of the vector-only warnings above). *)
      Which[
        (* Case 2: Split vectors + Combined CorrMat (no Split CMs) -> promote
           CorrMat to diag(sqrt(stat^2+syst^2)).CorrMat.diag(...). EXPECTED by
           design (FCC-ee EWPO, CMS ttbar, CMS Higgs mu) and chi^2-neutral,
           so silent. *)
        (hasStatErr || hasSystErr) && !hasExpErr && hasCorrMat && !hasStatCM && !hasSystCM,
          Null,
        (* Case 7: ExpErr only + Split CMs (no CorrMat) -> unusable *)
        hasExpErr && !hasStatErr && !hasSystErr && !hasCorrMat && (hasStatCM || hasSystCM),
          Print["[schema] ", obsName, " (expt ", expt, "): Split ",
                "Stat/SystCorrMat with only Combined ExpErr (no Split ",
                "vectors) -> Split matrices unusable, falling back to ",
                "identity correlation."];
          issues++
      ];

      , {expt, Keys[measurements]}];
    , {obsName, AllObsNames}];

  If[shapeErrors > 0,
    Print["scanObsRegistrySchema: ", shapeErrors, " shape/dim/symmetry ",
          "error(s) found above. Aborting load."];
    Abort[]];
  If[fatal > 0,
    Print["scanObsRegistrySchema: ", fatal, " observable(s) have ",
          "no experimental error specified. Aborting load."];
    Abort[]];
  If[issues > 0,
    Print["[schema] ", issues, " observable-schema diagnostic(s) printed ",
          "above; resolution per the error-schema table in the documentation."]];
];

scanObsRegistrySchema[];

(* PrintDatasetSummary[] prints a census of the data on request; the load ends with a link to the guide and one
   example (end of Maeli.m). *)

(* calls that matched no definition: an ERROR instead of coming back unevaluated *)
MergeLikelihoods[args___] := (
  Print["ERROR: MergeLikelihoods -- expected MergeLikelihoods[{lik1, lik2, ...}, opts] (the likelihoods in a list); ",
        "got arguments with heads ", ToString[Head /@ {args}, InputForm], "."];
  Abort[]);
AddPriors[args___] := (
  Print["ERROR: AddPriors -- expected AddPriors[lik, {var -> sigma, var -> {mu, sigma}, ...}, opts] (the rules a list ",
        "or an Association); got arguments with heads ", ToString[Head /@ {args}, InputForm], "."];
  Abort[]);
PrintDatasetSummary[args__] := (
  Print["ERROR: PrintDatasetSummary -- it takes no arguments and prints the census of everything loaded; ",
        "for a selection use PrintObservables[era, class, ...]."];
  Abort[]);

(* ============================================================
   THE VALUES OF THE COEFFICIENTS IN THE WCxf CONVENTION:
   FromWCxf, ToWCxf.

   Maeli's coefficients are those of DsixTools' SYMMETRIC basis: the
   Lagrangian sums over every flavor index, and the components that an
   index symmetry of the operator relates are equal (Cll[2, 1, 1, 2] =
   Cll[1, 2, 2, 1]); one of them, the independent component, is the name
   in Maeli. WCxf (arXiv:1712.05298; wilson, flavio, smelli) keeps one
   representative per set of related components and sums over the
   representatives only, so the VALUE differs by the number m of
   components in the set:  C_WCxf = m C_Maeli. The names do not differ:
   the representatives of WCxf's Warsaw basis are Maeli's independent
   components, all 1356 of them (compared with the basis file of the
   wcxf package, smeft.warsaw.basis.json of wilson 2.5.2). The
   hermitian conjugate enters both conventions in the same way and does
   not change m. m = 1 for every operator but six:
     Cll, Cqq1, Cqq3, Cuu, Cdd  two identical currents, C[p,r,s,t] =
                                C[s,t,p,r]: m = 2 unless (p,r) = (s,t);
     Cee                        also the Fierz identity of right-handed
                                singlets, C[p,r,s,t] = C[p,t,s,r]: m = the
                                number of distinct tuples among prst,
                                stpr, ptsr, srpt (1, 2 or 4).
   (Color or isospin forbids the Fierz identity for the other five.)
   FromWCxf divides the value by m, ToWCxf multiplies it; nothing else is
   done to the value. A left-hand side that is no coefficient (an SM-input
   shift SMP["dmt"], a symbol of one's own) is passed on unchanged.
   tests/test_wcxf.wl counts m by brute force over the 24 permutations of
   the four indices.
   ============================================================ *)
$wcxfTwoCurrentHeads = {"Cll", "Cqq1", "Cqq3", "Cuu", "Cdd"};
(* m of a component of the catalogue (wcxfConvert checks the name first) *)
wcxfMultiplicity[c_] := Module[{nm, idx},
  If[AtomQ[c], Return[1]];
  nm = SymbolName[Head[c]]; idx = List @@ c;
  Which[
    MemberQ[$wcxfTwoCurrentHeads, nm], If[idx[[{1, 2}]] === idx[[{3, 4}]], 1, 2],
    nm === "Cee", Length[DeleteDuplicates[{idx, idx[[{3, 4, 1, 2}]], idx[[{1, 4, 3, 2}]], idx[[{3, 2, 1, 4}]]}]],
    True, 1]];
(* written like a coefficient, by NAME (any context): one of the 15 names without a flavor index or of the 44 fermionic
   heads, as a symbol or with any arguments; such a name must be a component of the catalogue (a bare Cll is not) *)
wcxfCoefficientLikeQ[x_] := Which[
  MatchQ[x, _Symbol], MemberQ[$flavorBosonicNames, SymbolName[x]] || KeyExistsQ[$flavorOperatorIndices, SymbolName[x]],
  MatchQ[x, (_Symbol)[___]], With[{nm = SymbolName[Head[x]]}, MemberQ[$flavorBosonicNames, nm] || KeyExistsQ[$flavorOperatorIndices, nm]],
  (* a coefficient with arguments after it (Cll[1, 2, 2, 1][1000.]) must not pass through unconverted *)
  MatchQ[x, (_[___])[___]], wcxfCoefficientLikeQ[Head[x]],
  True, False];
(* the reason why a name written like a coefficient is no component, for the ERROR *)
wcxfNotComponentText[cat_, c_] := Module[{nm, n},
  If[!AtomQ[c] && !AtomQ[Head[c]], Return[ToString[c, InputForm] <> " (a coefficient is written without arguments after " <>
    "its indices)", Module]];
  nm = SymbolName[If[AtomQ[c], c, Head[c]]];
  n = Lookup[$flavorOperatorIndices, nm, 0];
  ToString[c, InputForm] <> Which[
    n === 0, " (" <> nm <> " has no flavor index)",
    !coefficientNameQ[c], " (" <> nm <> " has " <> ToString[n] <> " flavor indices, each 1, 2 or 3)",
    True, With[{h = indepHint[cat, c]}, If[h === "", " (not an independent component)", h]]]];
wcxfConvert[fn_String, input_, dir_Integer] := Module[{assoc = False, single = False, rules, cat, lhs, bad, kinds, keys, dup, out, f},
  assignedCoefficientsCheck[fn, "Its left-hand side in the rules would be that value, and its value would not be converted."];
  If[!FreeQ[If[AssociationQ[input], Normal[input], input], _RuleDelayed, {0, 1}],
    Print["ERROR: ", fn, " -- a delayed rule (:>) is not converted: give each value with -> (coefficient -> value)."];
    Abort[]];
  Which[
    AssociationQ[input], assoc = True; rules = Normal[input],
    MatchQ[input, _Rule], single = True; rules = {input},
    ListQ[input] && AllTrue[input, MatchQ[#, _Rule] &], rules = input,
    True,
      Print["ERROR: ", fn, " -- expected a list of rules coefficient -> value (or an Association); got ",
            ToString[Short[input, 1]], ". For several points map it over them: ", fn, " /@ {point1, point2}."];
      Abort[]];
  lhs = First /@ rules;
  (* a left-hand side is evaluated before it gets here: a name with a value in the session is a number *)
  bad = Select[lhs, NumericQ[#] || StringQ[#] &];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- left-hand side(s) ", StringRiffle[ToString[#, InputForm] & /@ bad, ", "], " are not names: ",
          "a coefficient is written as in Maeli (CHD, Cll[1, 2, 2, 1]; the WCxf name ll_1221 is Cll[1, 2, 2, 1]), and a ",
          "number stands where a name had a value in this session (clear it, e.g. Clear[g1])."];
    Abort[]];
  bad = Select[lhs, flavorInvariantQ];
  If[bad =!= {},
    Print["ERROR: ", fn, " -- ", StringRiffle[ToString[#, InputForm] & /@ bad, ", "], ": the parameters of a flavor ",
          "symmetry are not converted (the factor can differ between the components they stand for). Convert the components ",
          "(FlavorRules gives them) and impose the symmetry afterwards."];
    Abort[]];
  kinds = wcxfCoefficientLikeQ /@ lhs;
  If[MemberQ[kinds, True],
    cat = coefficientCatalogue[];
    If[cat === None,
      Print["ERROR: ", fn, " -- the names cannot be checked in this copy of Maeli: the list of the independent ",
            "components comes from evolution/ or from code/FlavorSymmetry.m, and neither is loaded."];
      Abort[]];
    bad = Select[Pick[lhs, kinds], !(coefficientNameQ[#] && KeyExistsQ[cat, coordKey[#]]) &];
    If[bad =!= {},
      Print["ERROR: ", fn, " -- not components of the Wilson coefficients: ",
            StringRiffle[wcxfNotComponentText[cat, #] & /@ bad, ", "], ". WCxf and Maeli name a coefficient by the same ",
            "component of each set of equal ones (Cll[1, 2, 2, 1], not Cll[2, 1, 1, 2]); a component that equals the ",
            "complex conjugate of the one suggested takes the conjugate value."];
      Abort[]]];
  (* tagged, so that a user's own key that looks like a coefficient's key ({"CHD", {}}) is not taken for a second
     CHD *)
  keys = MapThread[If[#2, {"coefficient", coordKey[#1]}, {"other", #1}] &, {lhs, kinds}];
  dup = Select[Tally[keys], #[[2]] > 1 &][[All, 1]];
  If[dup =!= {},
    Print["ERROR: ", fn, " -- named more than once: ", StringRiffle[Function[d,
            ToString[SelectFirst[Transpose[{keys, lhs}], First[#] === d &][[2]], InputForm]] /@ dup, ", "], "."];
    Abort[]];
  out = MapThread[Function[{r, k}, If[!k, r,
      f = wcxfMultiplicity[First[r]]^dir;
      If[f === 1, r, First[r] -> f Last[r]]]],
    {rules, kinds}];
  Which[assoc, Association[out], single, First[out], True, out]];
FromWCxf[input_] := wcxfConvert["FromWCxf", input, -1];
ToWCxf[input_] := wcxfConvert["ToWCxf", input, 1];
FromWCxf[args___] := (
  Print["ERROR: FromWCxf -- expected FromWCxf[{coefficient -> value, ...}] (one argument, a list of rules or an ",
        "Association; no options); got ", Length[{args}], " arguments."];
  Abort[]);
ToWCxf[args___] := (
  Print["ERROR: ToWCxf -- expected ToWCxf[{coefficient -> value, ...}] (one argument, a list of rules or an ",
        "Association; no options); got ", Length[{args}], " arguments."];
  Abort[]);

(* ============================================================
   USAGE MESSAGES (?name). One line per public symbol; the full
   description, options and examples are the reference pages of the
   Documentation Center (select the name, Help > Find Selected Function).
   The functions of the running (MaeliEvolve...) and MaeliCheckForUpdate
   carry their own usage messages.
   ============================================================ *)
BuildLikelihood::usage = "BuildLikelihood[name, blocks, opts] builds the \[Chi]\.b2 likelihood of a list of measurement blocks (from GetObservables) as a function of the Wilson coefficients.";
GetObservables::usage = "GetObservables[era, class, subclass, block, observable, opts] selects measurement blocks; each level is a string, a list of strings or All, and only the era is required.";
PrintObservables::usage = "PrintObservables[era, ...] prints the blocks GetObservables would select, grouped by era, class and subclass; PrintObservables[lik] prints those of a likelihood.";
PrintDatasetSummary::usage = "PrintDatasetSummary[] prints a census of the data loaded in this kernel.";
SMPrediction::usage = "SMPrediction[obs, opts] gives the Standard Model prediction of an observable, one value per bin.";
BSMShift::usage = "BSMShift[obs, \"PertOrder\" -> \"LO\" | \"NLO\"] gives the stored SMEFT shift of an observable, one polynomial per bin, as <|\"Linear\" -> ..., \"Quadratic\" -> ...|>.";
LikelihoodObject::usage = "LikelihoodObject[data] is a likelihood built by BuildLikelihood; lik[\"Chi2\"], lik[\"Variables\"], lik[\"Observables\"] and Keys[lik] give its parts.";
MaeliFunction::usage = "MaeliFunction[data] is the numerical function that Chi2Function and Chi2Gradient return when no point is given, and Chi2Hessian when the Hessian depends on the point; f[x1, ...] or f[{x1, ...}] evaluates it.";
Chi2Function::usage = "Chi2Function[lik, vars, point] gives \[Chi]\.b2 at the point (a list with one value per variable, the other coordinates at zero); Chi2Function[lik, vars] gives the function of the variables.";
Chi2Gradient::usage = "Chi2Gradient[lik, vars, point] gives the gradient of \[Chi]\.b2 in the listed variables at the point; Chi2Gradient[lik, vars] gives it as a function.";
Chi2Hessian::usage = "Chi2Hessian[lik, vars, point] gives the Hessian of \[Chi]\.b2 in the listed variables at the point; Chi2Hessian[lik, vars] gives the matrix when \[Chi]\.b2 is quadratic in vars, else a function.";
Chi2Slice::usage = "Chi2Slice[lik, vars] gives \[Chi]\.b2 as an expression in the listed variables, the other coordinates at zero; elements may be rules var -> expression.";
Chi2QuadraticForm::usage = "Chi2QuadraticForm[lik, vars] writes \[Chi]\.b2 as c0 + b.v + v.F.v in the listed variables; an ERROR unless \[Chi]\.b2 is quadratic in them.";
SingleOperatorBounds::usage = "SingleOperatorBounds[lik, coefficients, opts] gives the allowed interval of each coefficient varied on its own, its effective scale in TeV and the observable at each edge.";
BoundTable::usage = "BoundTable[lik or {liks}, coefficients, opts] tabulates the single-coefficient limits, strongest first; BoundTable[hm] tabulates a HessianMarginalize result.";
HessianMarginalize::usage = "HessianMarginalize[lik, vars, opts] gives the bounds on each listed variable of a Gaussian likelihood with the others marginalized, the best fit, the covariance, the flat directions and the constrained ones.";
DeltaChi2::usage = "DeltaChi2[lik or {liks}, {x, xmin, xmax}, {y, ymin, ymax}, opts] gives the minimum and the rise of \[Chi]\.b2 above it in the plane of two variables; in a plane of coefficients the ranges may be left out, {x, y}.";
DeltaChi2Plot::usage = "DeltaChi2Plot[lik or {liks}, {x, xmin, xmax}, {y, ymin, ymax}, opts] draws the allowed region in the plane of two variables; in a plane of coefficients the ranges may be left out, {x, y}.";
MergeLikelihoods::usage = "MergeLikelihoods[{lik1, lik2, ...}] adds the \[Chi]\.b2 of independent likelihoods; it stops with an ERROR when they share a measurement (also one observable selected under two future scenarios), mix the eras of LHC data, or differ in Maeli's own running, flavor symmetry, \"Coefficients\" or \"Model\"; different observables under different scenarios give a NOTE, and some other differences a WARNING (e.g. \"EFTtruncation\", a running function of your own).";
AddPriors::usage = "AddPriors[lik, {var -> \[Sigma], var -> {\[Mu], \[Sigma]}, ...}] adds independent Gaussian priors on variables, Wilson coefficients, SM-input shifts or linear combinations of them; \"AllowAbsent\" -> True also accepts other symbols as new variables.";
SMP::usage = "SMP[name] denotes a Standard Model input; SMP[\"dMZ\"], SMP[\"dmt\"], SMP[\"dMH\"], SMP[\"dalphas\"], SMP[\"dalphaMZ\"] are the fractional input shifts of \"ParametricSM\".";
ObservableLabel::usage = "ObservableLabel[obs] gives the label of an observable; ObservableLabel[obs, bin] the label of one bin; ObservableLabel[label, \"Text\" | \"TeX\"] converts a returned label.";
FromWCxf::usage = "FromWCxf[{coefficient -> value, ...}] converts values of Wilson coefficients from the WCxf convention (wilson, flavio, smelli) to Maeli's symmetric one: each value is divided by the number of equal components it stands for (2 for Cll[1, 2, 2, 1], 4 for Cee[1, 1, 2, 2], 1 for most).";
ToWCxf::usage = "ToWCxf[{coefficient -> value, ...}] converts values of Wilson coefficients from Maeli's symmetric convention to the WCxf one: each value is multiplied by the number of equal components it stands for.";
BuildPullTable::usage = "BuildPullTable[lik, opts] gives the likelihood with its pull rows: unchanged when it has them and no option is given, otherwise with rows made by replaying its build (\"Pulls\" -> \"blocks\" or \"bins\").";
EvalPullTable::usage = "EvalPullTable[lik, point, opts] lists the pull rows at a point (a list of rules), largest rise of \[Chi]\.b2 from the reference first.";
ConstrainingObs::usage = "ConstrainingObs[lik, point, opts] gives {label, experiment} of the first pull row of EvalPullTable at the point.";
ExportLikelihood::usage = "ExportLikelihood[lik, path, opts] saves a likelihood, with the settings of its build, to a .wxf or .m file.";
ImportLikelihood::usage = "ImportLikelihood[path] reads a likelihood saved with ExportLikelihood.";
FlavorSymmetry::usage = "FlavorSymmetry[name] gives the factors of a preset flavor symmetry (\"U3^5\", \"U2^5\", \"U2^2xU3^3\", \"MFPcore\", \"U1^14\", \"None\").";
FlavorInvariants::usage = "FlavorInvariants[sym] describes a flavor symmetry: its CP-even parameters, counts, components and tensors.";
FlavorRules::usage = "FlavorRules[sym, components] gives each coefficient component as a combination of the parameters of the symmetry (0 when forbidden).";
ImposeFlavorSymmetry::usage = "ImposeFlavorSymmetry[lik, sym] rewrites a likelihood in the CP-even parameters of a flavor symmetry.";
FlavorU::usage = "FlavorU[field, gens] is a U(n) flavor factor acting on the listed generations of field \"q\", \"u\", \"d\", \"l\" or \"e\".";
FlavorSU::usage = "FlavorSU[field, gens] is an SU(n) flavor factor acting on two or three generations of a field.";
FlavorU1::usage = "FlavorU1[{{field, gen} -> charge, ...}] is a U(1) flavor factor given by the charges of fields and generations.";
SMInputsPDG2025::usage = "SMInputsPDG2025 gives the reference values of the five SM inputs (PDG 2025), as rules.";
$ParametricSMInputs::usage = "$ParametricSMInputs is a second name of SMInputShifts.";
SMInputShifts::usage = "SMInputShifts lists the five fractional SM-input shifts of \"ParametricSM\" in their standard order.";
SMInputPriorsPDG2025::usage = "SMInputPriorsPDG2025 gives priors on the fractional SM-input shifts for current data (PDG 2025), for AddPriors.";
SMInputPriorsFCCee::usage = "SMInputPriorsFCCee gives priors on the fractional SM-input shifts for FCC-ee projections, for AddPriors.";
$MaeliVersion::usage = "$MaeliVersion is the version of the loaded Maeli package.";
$SymbolicChi2MaxTerms::usage = "$SymbolicChi2MaxTerms is the largest number of terms (estimated from above) for which BuildLikelihood writes the symbolic \[Chi]\.b2 by default; with \"Model\" or a symbolic \"HiScale\" its size is also limited to 2 MB.";
$MaeliThreads::usage = "$MaeliThreads is the largest number of threads Maeli uses to build, fit and plot likelihoods (MaeliEvolve and the other functions of the running, called directly, are not limited). The default, 4 (or half the number of cores if that is less), was the best choice in our tests: more threads gave no further gain, and on a busy computer they can slow Maeli down a lot. Automatic removes the limit. Your own calculations are not affected.";
RegisterObs::usage = "RegisterObs[name, <|...|>] adds an observable of your own to the registry (User Guide, \"Adding your own data\").";
$ScaleArrayMaxBytes::usage = "$ScaleArrayMaxBytes limits the memory kept for the running of a likelihood whose high scale is a symbol.";
loadEras::usage = "loadEras, set before loading Maeli.m, selects the eras to load (e.g. {\"Current\"}).";
loadClasses::usage = "loadClasses, set before loading Maeli.m, selects the classes of data to load (All by default).";

(* the functions that do matrix work run with at most $MaeliThreads threads (ImposeFlavorSymmetry: FlavorSymmetry.m) *)
maeliThreadsFor /@ {BuildLikelihood, BuildPullTable, MergeLikelihoods, AddPriors, Chi2Function, Chi2Gradient, Chi2Hessian, Chi2Slice,
  Chi2QuadraticForm, HessianMarginalize, SingleOperatorBounds, BoundTable, DeltaChi2, DeltaChi2Plot, EvalPullTable, ConstrainingObs};
