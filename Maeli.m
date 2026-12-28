(* ============================================================
   Maeli.m  --  Maeli, a Mathematica EFT Likelihood.
   Single entry point: symbolic chi^2 likelihoods for global SMEFT fits.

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

   Usage: Get["Maeli.m"]

   Project layout:
     Maeli.m                             (this file)
     code/
       Functions.m                       (chi^2 builder + diagnostics)
       Observables/{Current,Future}/<Class>/<Subclass>/<obs>.m
       BSMtheory/  {Current,Future}/<Class>/<Subclass>/<obs>.m
       Datasets/   {Current,Future}/<Class>/<Subclass>.m

   Load order (enforced here):
     1. BSMtheory/  -- defines BSMShiftTable[obsName] = vector of polynomials
     2. Observables/-- defines ObsRegistry[obsName] using the shifts
     3. Datasets/   -- defines block lists referencing observable names
     4. code/Functions.m -- builders and diagnostics (loaded last)

   Within each of the three trees, files are loaded in alphabetical order
   per (era, class, subclass), so observable definitions in the same
   subclass file are ordered as written by the file's author.

   Filtering:
     Set `loadEras` to a subset of {"Current", "Future"} before Get'ing
     this file to load only one tree. Default: load both.

       loadEras = {"Current"};                         (* current only *)
       loadEras = {"Current", "Future"};               (* both -- default *)

     Set `loadClasses` to restrict which physics classes are loaded.
     Class names must match the actual on-disk directory names under
     code/{Observables,BSMtheory,Datasets}/{Current,Future}/ (PrintDatasetSummary[]
     lists them), e.g.
       "ZandWpole_ee", "Top_LHC", "Higgs_LHC", "AbovePole_ee"
     A loaded block that measures an observable defined in a class NOT
     loaded (no shipped class does this; tests/test_loadclasses.wl checks
     it with a fixture) gets
     that observable loaded too -- all loaded eras, as a full load would --
     with a NOTE.

       loadClasses = {"ZandWpole_ee"};                  (* EWPOs only *)
       loadClasses = {"ZandWpole_ee", "Top_LHC"};       (* EWPOs + top *)
       loadClasses = All;                               (* every class -- default *)
   ============================================================ *)

(* The version of Maeli, printed in the load banner; equal to the version of CITATION.cff and of the User Guide. *)
$MaeliVersion = "0.5.4";

If[!ValueQ[loadEras],    loadEras    = {"Current", "Future"}];
If[!ValueQ[loadClasses], loadClasses = All];

(* The names of the Wilson coefficients (DsixTools' Warsaw basis): the 15
   without a flavor index and the heads of the 44 with indices (equal to
   $flavorBosonicNames and the keys of $flavorOperatorIndices of
   code/Functions.m; tests/test_guards.wl checks it). A coefficient that
   has a value in the session (CHD = 0.1, CHl3[1, 1] = 0.02) would be read
   into the registry, and into a build, as that number, and the coefficient
   would silently not be a coordinate: an ERROR here and in BuildLikelihood. *)
maeliCoefficientHeads = {"CG", "CW", "CH", "CHbox", "CHD", "CHG", "CHW", "CHB", "CHWB",
  "CGtilde", "CWtilde", "CHGtilde", "CHWtilde", "CHBtilde", "CHWtildeB",
  "CeH", "CuH", "CdH", "CeW", "CeB", "CuG", "CuW", "CuB", "CdG", "CdW", "CdB",
  "CHl1", "CHl3", "CHe", "CHq1", "CHq3", "CHu", "CHd", "CHud",
  "Cll", "Cqq1", "Cqq3", "Clq1", "Clq3", "Cee", "Cuu", "Cdd", "Ceu", "Ced", "Cud1", "Cud8",
  "Cle", "Clu", "Cld", "Cqe", "Cqu1", "Cqu8", "Cqd1", "Cqd8", "Cledq", "Cquqd1", "Cquqd8", "Clequ1", "Clequ3"};
(* the heads with two flavour indices; the other fermionic heads have four, the first 15 none *)
maeliTwoIndexHeads = {"CeH", "CuH", "CdH", "CeW", "CeB", "CuG", "CuW", "CuB", "CdG", "CdW", "CdB",
  "CHl1", "CHl3", "CHe", "CHq1", "CHq3", "CHu", "CHd", "CHud"};
(* the coefficients that do not evaluate to themselves, as the registry files and a build would read them:
   CHD = 0.1, CHl3[1, 1] = 0.02, a definition by a pattern CHl3[i_, j_] := ..., a flavor parameter
   CHq1["ii"] = 0.01, and the five SM-input shifts SMP["dmt"] = 0.001. Every index 1 to 3 of a head is evaluated;
   a definition of a head that the coefficients never call (a cached function CHD[mu_?NumberQ] := ...) is left
   alone. *)
maeliHeldChangedQ[h_Hold] := (Hold @@ {ReleaseHold[h]}) =!= h;
maeliAssignedCoefficients[] := Module[{out = {}, idx, src, hl, ev, nm, k},
  Do[If[Names[nm] =!= {},
      If[!MemberQ[maeliTwoIndexHeads, nm] && Position[maeliCoefficientHeads, nm][[1, 1]] <= 15,
        If[maeliHeldChangedQ[ToExpression[nm, InputForm, Hold]], AppendTo[out, nm]],
        idx = Tuples[Range[3], If[MemberQ[maeliTwoIndexHeads, nm], 2, 4]];
        src = (nm <> "[" <> StringRiffle[ToString /@ #, ", "] <> "]") & /@ idx;
        hl = ToExpression["{" <> StringRiffle[src, ","] <> "}", InputForm, Hold]; ev = ReleaseHold[hl];
        out = Join[out, Pick[src, Table[(Hold @@ {ev[[k]]}) =!= Extract[hl, {1, k}, Hold], {k, Length[src]}]]];
        out = Join[out, ToExpression[nm, InputForm, Function[sy,
          Cases[DownValues[sy], Verbatim[RuleDelayed][Verbatim[HoldPattern][e : _[_String]], _] :>
            ToString[Unevaluated[e], InputForm]], HoldAll]]]]], {nm, maeliCoefficientHeads}];
  If[Names["SMP"] =!= {},
    src = "SMP[\"" <> # <> "\"]" & /@ {"dMZ", "dmt", "dMH", "dalphas", "dalphaMZ"};
    hl = ToExpression["{" <> StringRiffle[src, ","] <> "}", InputForm, Hold]; ev = ReleaseHold[hl];
    out = Join[out, Pick[src, Table[(Hold @@ {ev[[k]]}) =!= Extract[hl, {1, k}, Hold], {k, Length[src]}]]]];
  DeleteDuplicates[out]];
With[{a = maeliAssignedCoefficients[]},
  If[a =!= {},
    Print["ERROR: Maeli -- coefficient(s) or SM-input shift(s) have a value in this session: ", StringRiffle[a, ", "],
          ". The data would be read with that value in place of the symbol. Clear them (Clear[CHD], CHl3[1, 1] =., ",
          "Clear[CHl3] for a definition by a pattern) and load Maeli again. Nothing was loaded."];
    Abort[]]];

(* loadEras and loadClasses are checked before anything is reset, so that a wrong value stops the load and an
   earlier load stays as it was (unchecked, loadClasses = {"ZandWpole_ee", "Top_LCH"} would load the pole data
   alone, silently). A class is a folder under code/<section>/<era>/ of a loaded era, so a class of one's own
   counts. *)
Module[{root = DirectoryName[$InputFileName], avail, bad, sec, era, near},
  If[!(ListQ[loadEras] && loadEras =!= {} && SubsetQ[{"Current", "Future"}, loadEras]),
    Print["ERROR: Maeli -- loadEras must be a non-empty list of \"Current\" and \"Future\"; got ",
          ToString[loadEras, InputForm], ". Nothing was loaded."];
    Abort[]];
  (* a name given twice counts once ({"Current", "Current"} would load every block twice) *)
  loadEras = DeleteDuplicates[loadEras];
  If[ListQ[loadClasses], loadClasses = DeleteDuplicates[loadClasses]];
  If[loadClasses =!= All,
    If[!(ListQ[loadClasses] && AllTrue[loadClasses, StringQ]),
      Print["ERROR: Maeli -- loadClasses must be All or a list of class names (strings); got ",
            ToString[loadClasses, InputForm], ". Nothing was loaded."];
      Abort[]];
    avail = Union @@ Flatten[Table[FileNameTake /@ Select[FileNames["*", FileNameJoin[{root, "code", sec, era}]], DirectoryQ],
                                   {sec, {"BSMtheory", "Observables", "Datasets"}}, {era, loadEras}], 1];
    bad = Complement[loadClasses, avail];
    near[s_] := If[avail === {}, "",
      " (did you mean \"" <> First[Nearest[avail, s, DistanceFunction -> (EditDistance[ToLowerCase[#1], ToLowerCase[#2]] &)]] <> "\"?)"];
    If[bad =!= {},
      Print["ERROR: Maeli -- unknown class name(s) in loadClasses: ",
            StringRiffle[("\"" <> # <> "\"" <> near[#]) & /@ bad, ", "], ". The classes of the era(s) ",
            StringRiffle[loadEras, ", "], " are: ", StringRiffle[avail, ", "], ". Nothing was loaded."];
      Abort[]]]];

Module[{root, classDirs, sectionLoad, classFilter},

  root = DirectoryName[$InputFileName];

  classFilter = If[loadClasses === All,
    True &,
    Function[c, MemberQ[loadClasses, c]]];

  (* Load every .m file under code/<section>/<era>/<class>/ recursively
     (to pick up the per-observable layout under <class>/<subclass>/),
     in alphabetical-by-path order. Sections must be loaded in the
     right order (BSMtheory before Observables before Datasets) because
     Observables reads from BSMShiftTable and Datasets references
     observable names.

     The Datasets/ tree stays one-file-per-subclass (no per-observable
     split), so the same recursive walk subsumes both layouts. *)
  sectionLoad[section_String] :=
    Module[{sectionDir = FileNameJoin[{root, "code", section}], eras},
      eras = Select[loadEras, DirectoryQ[FileNameJoin[{sectionDir, #}]] &];
      Do[
        Module[{eraDir = FileNameJoin[{sectionDir, era}], classes},
          classes = Sort @ Select[
            FileNames["*", eraDir],
            DirectoryQ[#] && classFilter[FileNameTake[#]] &];  (* FileNameTake: a folder MyClass.v2 keeps its suffix *)
          Do[
            Module[{files = Sort @ FileNames["*.m", classDir, Infinity]},
              Do[Get[f], {f, files}]
            ],
            {classDir, classes}]
        ],
        {era, eras}]
    ];

  (* Tables and registries that get populated by the section files.
     Initialise empty so leftover state from a prior kernel session
     (or a re-Get of this loader in the same session) doesn't leak in.

     DatasetSingletons / DatasetGroups are reset here too because the
     auto-generated Datasets/.../*.m files use the lazy idiom
       If[!ValueQ[DatasetSingletons], DatasetSingletons = {}];
       AppendTo[DatasetSingletons, ...]
     which never clears prior state on re-load. Without this reset a
     second Get["Maeli.m"] in the same kernel doubles the
     singletons/groups counts. (BuildLikelihood deduplicates by block
     name so chi^2 stays correct, but printDatasetSummary and the
     load banner would show inflated numbers.) *)
  ClearAll[BSMShiftTable, ObsRegistry, RegisterObs];
  (* presets and prior sets of an older version loaded before in this session *)
  Scan[ClearAll, Join[Names["Global`DatasetLEP*"], Names["Global`SMInputPriorsLEP*"]]];
  (* The optional parametric-SM layer (code/SMPredictions/) defines these;
     clear them, so that tables loaded earlier in the same kernel from an
     installation that has them cannot survive a load of one without. *)
  ClearAll[SMShiftTable, EWPOSMPrediction, SMInputsPDG2025,
           SMInputErrorsPDG2025, SMInputPriorsPDG2025, SMInputPriorsFCCee,
           $SMInputParams, SMInputShifts, $ParametricSMInputs,
           $ParametricSMRunningMasses];
  (* The display names are cleared too: after a load of all classes, a load of fewer would keep the old
     names. The pole
     blocks are stored under the keys "LEP", "FCCee0", ... of DatasetRegistry, reset here. *)
  ObsDisplayNames   = <||>;
  ObsLabels         = <||>;   (* the labels of code/ObservableLabels.m *)
  BSMShiftTable     = <||>;
  ObsRegistry       = <||>;
  AllObsNames       = {};
  DatasetRegistry   = <||>;   (* name -> block Association; populated by Datasets/ *)
  DatasetSingletons = {};     (* per-dataset singleton blocks; auto-gen Datasets/*.m append *)
  DatasetGroups     = {};     (* lumi-group / FCC-ee bundle blocks; auto-gen Datasets/*.m append *)

  (* RegisterObs is the registration helper used by every Observables/*.m
     file. If `name` is new, store the entry verbatim. If `name` already
     exists (e.g., Current registered MW with LEP measurement, then Future
     registers MW with FCC-ee measurements), MERGE: prefer the new entry's
     non-Measurements fields, but UNION the Measurements Associations so
     both eras' measurement entries coexist. AllObsNames stays unique. *)
  RegisterObs[name_String, entry_Association] := Module[{existing, merged},
    If[!KeyExistsQ[ObsRegistry, name],
      ObsRegistry[name] = entry;
      AppendTo[AllObsNames, name];
      Return[Null]];
    existing = ObsRegistry[name];
    merged = <|
      existing,
      entry,
      "Measurements" -> <|
        Lookup[existing, "Measurements", <||>],
        Lookup[entry,    "Measurements", <||>]
      |>
    |>;
    ObsRegistry[name] = merged;
  ];

  sectionLoad["BSMtheory"];
  sectionLoad["Observables"];
  sectionLoad["Datasets"];

  (* Cross-class observables: under a loadClasses subset, a loaded block can
     measure an observable whose file (in the block's era) sits in a class
     not loaded. Load that observable's BSMtheory + Observables files, and
     its class's display names, for EVERY loaded era in the order a full
     load uses (all BSM files, then the observable files era by era;
     re-loading an already loaded file is harmless), so its registry entry
     -- the measurements of all eras -- equals the full-load one. *)
  If[loadClasses =!= All,
    Module[{blocks, find, needQ, need, loaded = {}},
      blocks = Join[Flatten[Values[DatasetRegistry], 1], DatasetSingletons, DatasetGroups];
      find[section_, era_, obs_] :=
        FileNames[obs <> ".m", FileNameJoin[{root, "code", section, era}], Infinity];
      needQ[era_, obs_] := AnyTrue[find["Observables", era, obs], !classFilter[FileNameTake[#, {-3}]] &];
      need = GroupBy[Flatten[Function[b,
        {#, b["Name"]} & /@ Select[b["Observables"], needQ[b["Era"], #] &]] /@ blocks, 1],
        First -> Last, DeleteDuplicates];
      KeyValueMap[Function[{obs, blockNames},
        Module[{bsm, obsFiles},
          bsm      = Flatten[find["BSMtheory",   #, obs] & /@ loadEras];
          obsFiles = Flatten[find["Observables", #, obs] & /@ loadEras];
          Do[Get[f], {f, bsm}];
          Do[Get[f], {f, DeleteDuplicates @ Flatten[Sort @ FileNames["_*.m",
            {ParentDirectory[DirectoryName[#]], DirectoryName[#]}] & /@ obsFiles]}];
          Do[Get[f], {f, obsFiles}];
          AppendTo[loaded, obs <> " (class " <>
            StringRiffle[DeleteDuplicates[FileNameTake[#, {-3}] & /@ obsFiles], ", "] <>
            ", for block(s) " <> StringRiffle[blockNames, ", "] <> ")"]]], need];
      If[loaded =!= {},
        Print["NOTE: loadClasses -- also loaded observable(s) defined in a class not loaded: ",
              StringRiffle[loaded, "; "], "."]]]];

  (* Optional parametric-SM layer: generated parametric SM-prediction
     tables (SMShiftTable, mirroring BSMShiftTable), one file per class
     under code/SMPredictions/<class>/, loaded if present (recursively,
     sorted) after the registries, before Functions.m. Consumed by
     BuildLikelihood's "ParametricSM" option, which stops with an ERROR
     when they are absent. *)
  Module[{smpDir = FileNameJoin[{root, "code", "SMPredictions"}]},
    If[DirectoryQ[smpDir],
      Do[Get[f], {f, Sort @ FileNames["*.m", smpDir, Infinity]}]]];

  (* Maeli's own running: the evolution matrix of the dimension-six
     coefficients at one and two loops, package MaeliEvolve` with its data files, loaded if present.
     MaeliEvolve[c, lo, hi] is a public function; BuildLikelihood uses it when "HiScale" is given
     without "RGEFunc". Two-loop anomalous dimensions: arXiv:2601.19974. *)
  With[{ev = FileNameJoin[{root, "evolution", "MaeliEvolve.wl"}]},
    If[FileExistsQ[ev], Get[ev]]];

  (* The labels of the observables: ObsLabels[obs] = <|"Name", "BinKind", "BinLabels",
     "BinGroups"|>, generated files (do not edit by hand), loaded if present (without them the
     display names of the registry are used). Shown by ConstrainingObs, SingleOperatorBounds,
     BoundTable and ObservableLabel. *)
  Do[With[{lf = FileNameJoin[{root, "code", f}]}, If[FileExistsQ[lf], Get[lf]]],
    {f, {"ObservableLabels.m", "ObservableLabels_dev.m"}}];

  Get[FileNameJoin[{root, "code", "Functions.m"}]];
  (* exact flavor symmetries (the generator): loaded if present *)
  With[{fs = FileNameJoin[{root, "code", "FlavorSymmetry.m"}]}, If[FileExistsQ[fs], Get[fs]]];
  (* MaeliCheckForUpdate: defines the function only; nothing is read from the internet at load *)
  With[{up = FileNameJoin[{root, "code", "MaeliUpdate.m"}]}, If[FileExistsQ[up], Get[up]]];
];

(* the oldest version Maeli is made for; an older one loads it with a NOTE and without the help, which needs 12.1 *)
If[$VersionNumber < 12.1,
  Print["NOTE: Maeli is made for Mathematica 12.1 or later; this is version ", ToString[NumberForm[$VersionNumber, {4, 1}]], ". Some functions may not work."]];

(* The native help (the paclet MaeliHelp: PacletInfo.wl and Documentation/ beside this file; nothing is done
   when they are missing). Mathematica finds a paclet only in
   the Applications folder, so a copy loaded by its path from another folder registers its help here, after a
   successful load. The help of another copy registered by an earlier load is unloaded, so that F1
   opens this copy's pages; a copy installed in the Applications folder cannot be unloaded and is left, with a NOTE. *)
Module[{root = DirectoryName[$InputFileName], canon, others, left},
  (* one spelling of a folder: absolute, without a final separator (DirectoryName ends with one, a paclet's
     "Location" does not) *)
  canon[p_] := FileNameJoin[FileNameSplit[ExpandFileName[p]]];
  If[$VersionNumber >= 12.1 && StringQ[root] && root =!= "" && FileExistsQ[FileNameJoin[{root, "PacletInfo.wl"}]],
    root = canon[root];
    others = Select[PacletFind["MaeliHelp"], canon[#["Location"]] =!= root &];
    Scan[Quiet[PacletDirectoryUnload[#["Location"]]] &, others];
    PacletDirectoryLoad[root];
    left = Select[PacletFind["MaeliHelp"], canon[#["Location"]] =!= root &];
    If[left =!= {},
      Print["NOTE: Maeli -- the help of another Maeli copy is also registered (", StringRiffle[#["Location"] & /@ left, ", "],
            "): F1 may ask which page to open. The help of this copy (", root, ") is registered too."]]]];

(* After a successful load: where to start (PrintDatasetSummary[] prints a census of the data on
   request). In a notebook (the form of the banner, maeliBannerLogoQ of code/Functions.m) a link to the
   guide page of the help, when this copy has its help, and one example to copy; in a script or a terminal the same as
   text. The example is left out when the data it selects were not loaded (loadEras, loadClasses). *)
Module[{root = DirectoryName[$InputFileName], helpQ, guide, grey, example, exampleQ},
  helpQ = $VersionNumber >= 12.1 && StringQ[root] && root =!= "" && FileExistsQ[FileNameJoin[{root, "PacletInfo.wl"}]];
  guide = SelectFirst[{FileNameJoin[{"docs", "UserGuide.pdf"}], FileNameJoin[{"release", "docs", "UserGuide.pdf"}]},
            FileExistsQ[FileNameJoin[{root, #}]] &, FileNameJoin[{"docs", "UserGuide.pdf"}]];
  example = "likLEP = BuildLikelihood[\"LEP\", GetObservables[\"Current\", \"ZandWpole_ee\"]]";
  exampleQ = MemberQ[loadEras, "Current"] && (loadClasses === All || MemberQ[loadClasses, "ZandWpole_ee"]);
  grey = Style[#, FontSize -> 13, GrayLevel[0.3]] &;
  If[TrueQ[maeliBannerLogoQ],
    Print[Row[If[helpQ,
      {grey["Getting started: "], Hyperlink[Style["the Maeli guide", FontSize -> 13], "paclet:MaeliHelp/guide/Maeli"],
       grey[" (or select any Maeli function and choose Find Selected Function in the Help menu)"]},
      {grey["Getting started: ?BuildLikelihood and the User Guide, " <> guide]}]]];
    If[exampleQ, Print[Row[{grey["Try:  "], Style[example, FontFamily -> "Source Code Pro", FontSize -> 12, Bold]}]]],
    If[exampleQ, Print["Try:  " <> example]];
    Print["Documentation: the User Guide, " <> guide <>
      If[helpQ, "; in a notebook also the Maeli guide in the Documentation Center and ?BuildLikelihood.",
        "; in a notebook also ?BuildLikelihood."]]]];
