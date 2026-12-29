(* ============================================================
   install.wl -- installs or updates Maeli, a Mathematica EFT Likelihood.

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
   Usage, in a notebook or a script:

     Import["https://raw.githubusercontent.com/Maeli-EFT/Maeli/main/install.wl"]

   What it does:
     1. downloads the current release of Maeli from GitHub (about 90 MB);
     2. checks every file against the fingerprints (SHA-256) listed in FILES.sha256, which is part of the release
        (this finds a damaged or incomplete download; the list comes in the same archive, so it does not prove who
        made the archive);
     3. puts Maeli into the folder Maeli of the Wolfram Applications folder, so that << Maeli` loads it.
        An installed copy is replaced only after a question, and kept beside it as Maeli.previous. The copy kept
        there before is removed file by file: only the files its own FILES.sha256 lists, with the same fingerprint,
        are deleted; anything else in it (a notebook saved in it, an edited file) is kept in Maeli.previous-<date>.
        A folder that is a git clone, a symbolic link, or a folder that does not hold Maeli is never changed;
     4. loads the new copy in a separate kernel, as a test, and says which of the optional helpers of the plots (LaTeX,
        Ghostscript, the font CMU Serif) are missing. It never installs any of them.
   Nothing is changed unless steps 1 and 2 succeed. The result is the folder of Maeli, or $Failed.
   Keep your own notebooks outside the folder of Maeli.

   Options, set before the Import:
     MaeliInstaller`$Options = {"Overwrite" -> True};            replace an installed copy without asking
                                                                 (needed in a script, which cannot ask)
     MaeliInstaller`$Options = {"Directory" -> "/path/Maeli"};   install into this folder instead
     MaeliInstaller`$Options = {"Check" -> False};               skip step 4
   ("Expect" -> version, used by MaeliCheckForUpdate: refuse an archive that holds another version.)
   ============================================================ *)

(* The installer's own names are read with System` alone on the context path, so that no symbol of the session that
   imports it (defaults, install, ...) is used or changed; the caller's context path is put back before it runs. *)
MaeliInstaller`Private`callerPath = $ContextPath;
$ContextPath = {"System`"};
Begin["MaeliInstaller`Private`"];

(* "Source": the archive GitHub makes of the public repository, or a local zip of the same form (tests) *)
defaults = <|"Source" -> "https://github.com/Maeli-EFT/Maeli/archive/refs/heads/main.zip",
  "Directory" -> Automatic, "Overwrite" -> Automatic, "Check" -> True, "Expect" -> None|>;

say[x___] := Print["Maeli installer: ", x];
stop[x___] := (Print["Maeli installer: ERROR -- ", x]; Throw[$Failed, stopTag]);

(* the version of the Maeli in a folder: a string, or None when the folder holds no Maeli (no Maeli.m with a version) *)
versionOf[dir_] := Module[{f = FileNameJoin[{dir, "Maeli.m"}], v},
  If[!FileExistsQ[f], None,
    v = StringCases[ReadString[f], "$MaeliVersion = \"" ~~ x : Except["\""] .. ~~ "\"" :> x, 1];
    If[v === {}, None, First[v]]]];

gitQ[dir_] := FileExistsQ[FileNameJoin[{dir, ".git"}]];
(* a symbolic link: its absolute name is not that of its parent joined with its own name *)
linkQ[d_] := FileExistsQ[d] && Quiet[ToLowerCase[AbsoluteFileName[d]] =!=
  ToLowerCase[FileNameJoin[{AbsoluteFileName[FileNameDrop[d, -1]], FileNameTake[d]}]]];

(* the entries below a folder, one level at a time and never through a symbolic link: {files, folders, links}. A link (to a
   file or to a folder, or broken) is listed among the links only: it is never entered, hashed or deleted *)
walk[d_] := Module[{files = {}, dirs = {}, links = {}, rec},
  rec[x_] := Scan[Which[linkQ[#] || (!FileExistsQ[#] && !DirectoryQ[#]), AppendTo[links, #],
      DirectoryQ[#], AppendTo[dirs, #]; rec[#],
      True, AppendTo[files, #]] &, FileNames[All, x]];
  rec[d]; {files, dirs, links}];

(* the files of a folder that do not agree with its list FILES.sha256: {} when all do, $Failed without a list *)
damaged[dir_] := Module[{list = FileNameJoin[{dir, "FILES.sha256"}], lines, want, have, name, files, links},
  If[!FileExistsQ[list], Return[$Failed, Module]];
  lines = Select[StringSplit[ReadString[list], {"\r\n", "\n"}], # =!= "" &];
  want = Association[StringCases[#, StartOfString ~~ h : Repeated[HexadecimalCharacter, {64}] ~~ "  " ~~ p__ ~~ EndOfString :> (p -> ToLowerCase[h])] & /@ lines];
  If[lines === {} || Length[want] =!= Length[lines], Return[$Failed, Module]];
  name[f_] := StringRiffle[FileNameSplit[FileNameDrop[f, FileNameDepth[dir]]], "/"];
  {files, links} = walk[dir][[{1, 3}]];
  have = KeyDrop[Association[(name[#] -> #) & /@ files], "FILES.sha256"];
  Union[name /@ links, Complement[Keys[want], Keys[have]], Complement[Keys[have], Keys[want]],
    Select[Intersection[Keys[want], Keys[have]], FileHash[have[#], "SHA256", All, "HexString"] =!= want[#] &]]];

(* the folders of a folder that are empty, deepest first, one at a time (a folder that is not empty stays; a symbolic link is
   never entered or removed), then the folder. DeleteContents -> False is given explicitly: a user's SetOptions of
   DeleteDirectory must not make these deletions recursive *)
pruneEmpty[d_] := (Scan[Quiet[DeleteDirectory[#, DeleteContents -> False]] &, SortBy[walk[d][[2]], -FileNameDepth[#] &]];
  If[!linkQ[d], Quiet[DeleteDirectory[d, DeleteContents -> False]]]);

(* remove a displaced copy of Maeli without ever deleting what is not Maeli's own: each file its FILES.sha256 lists, with the
   same fingerprint (PacletInfo.wl.off counted as PacletInfo.wl), the .DS_Store files and the help index's write.lock files,
   then the list itself and the empty folders. Whatever else is in it stays, and so does every symbolic link and whatever is
   behind it (walk never goes through a link). True when the folder is gone *)
removeOwn[d_] := Module[{list = FileNameJoin[{d, "FILES.sha256"}], want = <||>, name, rel, file},
  If[FileExistsQ[list],
    want = Association[StringCases[#, StartOfString ~~ h : Repeated[HexadecimalCharacter, {64}] ~~ "  " ~~ p__ ~~ EndOfString :> (p -> ToLowerCase[h])] & /@
      Select[StringSplit[ReadString[list], {"\r\n", "\n"}], # =!= "" &]]];
  name[f_] := StringRiffle[FileNameSplit[FileNameDrop[f, FileNameDepth[d]]], "/"];
  Do[rel = name[file];
    If[StringMatchQ[rel, ".DS_Store" | (___ ~~ "/.DS_Store") | RegularExpression["Documentation/English/(Index|SpellIndex|SearchIndex/[0-9]+)/write\\.lock"]] ||
        With[{key = Replace[rel, "PacletInfo.wl.off" -> "PacletInfo.wl"]}, KeyExistsQ[want, key] && FileHash[file, "SHA256", All, "HexString"] === want[key]],
      Quiet[DeleteFile[file]]],
    {file, Select[walk[d][[1]], name[#] =!= "FILES.sha256" &]}];
  If[FileExistsQ[list] && !linkQ[list], Quiet[DeleteFile[list]]];
  pruneEmpty[d];
  !FileExistsQ[d]];

(* Mathematica finds a help paclet in every subfolder of Applications: the help of a kept copy is switched off.
   No file is overwritten: when both files exist nothing is renamed (helpOnQ then reports it) *)
switchHelp[dir_, from_, to_] := With[{f = FileNameJoin[{dir, from}], t = FileNameJoin[{dir, to}]},
  If[FileExistsQ[f] && !FileExistsQ[t], Quiet[RenameFile[f, t]] =!= $Failed, False]];
helpOnQ[dir_] := FileExistsQ[FileNameJoin[{dir, "PacletInfo.wl"}]];
helpNote[dir_] := say["NOTE -- the help of ", dir, " could not be switched off (rename its PacletInfo.wl to PacletInfo.wl.off): ",
  "Mathematica may offer two Maeli help pages."];

(* the folders the installer would change, checked before the question and again just before the change;
   the version installed in dir, or None *)
inspect[dir_, prev_] := Module[{v = None},
  If[linkQ[dir], stop[dir, " is a symbolic link: give the folder it points to as \"Directory\", or remove the link. Nothing was changed."]];
  If[FileExistsQ[dir],
    Which[
      !DirectoryQ[dir], stop[dir, " is a file. Nothing was changed."],
      gitQ[dir], stop[dir, " is a git clone: update it with git pull. Nothing was changed."],
      (v = versionOf[dir]) =!= None, Null,
      FileNames[All, dir] =!= {}, stop[dir, " exists but does not hold Maeli. Move it away first. Nothing was changed."]]];
  If[FileExistsQ[prev],
    Which[
      linkQ[prev], stop[prev, " is a symbolic link. Move it away first. Nothing was changed."],
      !DirectoryQ[prev] || versionOf[prev] === None, stop[prev, " exists but does not hold Maeli. Move it away first. Nothing was changed."],
      gitQ[prev], stop[prev, " is a git clone. Move it away first. Nothing was changed."]]];
  v];

(* the highest folder of a path that does not exist yet (created by the installer, removed again on a failure) *)
firstMissing[p_] := Module[{q = p}, While[!DirectoryQ[FileNameDrop[q, -1]], q = FileNameDrop[q, -1]]; q];

(* download the archive; gives the HTTP status, or None without an answer. Options that a version of Mathematica does not
   know make URLDownload fail (ProgressReporting is not in 12.1), so only known ones are given, and the plain call follows
   when there is no status within a few seconds (not after a time limit was reached: the plain call has none). The progress is shown in a notebook only (in a script it would be hundreds of lines).
   For the same reason the cleanup below uses Internal`WithLocalSettings: WithCleanup exists from 12.2 on. *)
download[url_, file_] := Module[{ask, r, t = AbsoluteTime[]},
  ask[o___] := Replace[Quiet[URLDownload[url, file, {"StatusCode"}, o]], {a_Association :> Lookup[a, "StatusCode", None]}];
  r = ask @@ FilterRules[{TimeConstraint -> <|"Connecting" -> 30, "Reading" -> 3600|>, ProgressReporting -> TrueQ[$Notebooks]}, Options[URLDownload]];
  If[!IntegerQ[r] && AbsoluteTime[] - t < 5, r = ask[]];
  If[IntegerQ[r], r, None]];

(* step 4: load the new copy in a kernel of its own and build the LEP likelihood. {True or what went wrong, {LaTeX found,
   Ghostscript found}}: the new copy looks for the programs itself, as its plots do *)
loadTest[dir_, version_] := Module[{k, r},
  k = Cases[{Quiet[LaunchKernels[1]]}, _KernelObject, Infinity];
  If[k === {}, Return[{"no second kernel could be started", {}}, Module]];
  k = First[k];
  r = Quiet[With[{f = FileNameJoin[{dir, "Maeli.m"}]}, ParallelEvaluate[
    Block[{Print}, Get[f];
      ToExpression["{$MaeliVersion, With[{lik = BuildLikelihood[\"test\", GetObservables[\"Current\", \"ZandWpole_ee\"], \"BuildPullTable\" -> False]}, NumberQ[Chi2Function[lik, {}][]]], {dcPdflatex[] =!= None, dcGhostscript[] =!= None}}"]], k]]];
  Quiet[CloseKernels[k]];
  If[MatchQ[r, {version, True, {_, _}}], {True, r[[3]]}, {"it gave " <> StringTake[ToString[r, InputForm], UpTo[200]], {}}]];

(* is the font CMU Serif installed? None without a notebook (only the front end knows the fonts) *)
fontQ[] := If[!TrueQ[$Notebooks], None,
  With[{names = Cases[Quiet[Check[TimeConstrained[
        MathLink`CallFrontEnd[FrontEnd`Value[FEPrivate`GetPopupList["MenuListFonts"]]], 5], {}]], (Rule | RuleDelayed)[n_String, _] :> n]},
    If[names === {}, None, MemberQ[names, "CMU Serif"]]]];

(* what to say about the optional helpers of the plots: a list of texts, {} when nothing is known to be missing.
   programs: {LaTeX found, Ghostscript found} or {}; font: True, False or None; version: that of Mathematica *)
advice[programs_, font_, version_, os_, dir_] := With[
  {gs = "Ghostscript (https://ghostscript.com" <> If[os === "Windows", "; its folder bin must be on the PATH)", ")"]},
  Join[
    Switch[programs,
      {False, _}, {"optional: LaTeX was not found, so Mathematica sets the labels of plots. For labels set by LaTeX, install LaTeX (https://www.latex-project.org/get)" <>
        If[programs[[2]] === False, " and " <> gs, ""] <> "."},
      {True, False}, {If[version < 12.2,
        "optional: LaTeX was found but Ghostscript was not, so Mathematica sets the labels of plots. For labels set by LaTeX, install " <> gs <> ".",
        "optional: LaTeX was found and sets the labels of plots. Without Ghostscript a formula of your own is shown as an image, not as outlines. To change that, install " <> gs <> "."]},
      _, {}],
    If[font === False,
      {"optional: the font CMU Serif is not installed, so the numbers in plots are in Times. To install it, open the two .otf files in " <>
        FileNameJoin[{dir, "fonts"}] <> " and restart Mathematica."}, {}]]];

install[opts_] := Catch[Module[
  {o = Join[defaults, Association[opts]], dir, parent, prev, vOld, work, zip, status, roots, root, bad, vNew, oldPrev = None,
   kept = None, made = None, emptied = False, done = False, test, programs, entry},

  If[Complement[Keys[o], Keys[defaults]] =!= {},
    stop["unknown option(s) ", Complement[Keys[o], Keys[defaults]], "; the options are ", Keys[defaults], "."]];
  dir = If[o["Directory"] === Automatic, FileNameJoin[{$UserBaseDirectory, "Applications", "Maeli"}],
    FileNameJoin[FileNameSplit[ExpandFileName[o["Directory"]]]]];
  parent = FileNameDrop[dir, -1];
  prev = FileNameJoin[{parent, FileNameTake[dir] <> ".previous"}];
  If[$VersionNumber < 12.1,
    say["NOTE -- Maeli is made for Mathematica 12.1 or later; this is version ", NumberForm[$VersionNumber, {4, 1}], ". Some functions may not work."]];

  (* what is in the target folder now *)
  vOld = inspect[dir, prev];
  If[vOld =!= None && o["Overwrite"] =!= True,
    If[TrueQ[$Notebooks],
      If[ChoiceDialog["Maeli " <> vOld <> " is installed in\n" <> dir <> "\n\nReplace it with the current release? The installed copy is kept as " <>
            FileNameTake[prev] <> (If[FileExistsQ[prev], ", in place of the copy kept there now (Maeli's own files in it are deleted, anything else in it is kept under a dated name).", "."]),
          {"Replace" -> True, "Cancel" -> False}, WindowTitle -> "Maeli"] =!= True,
        say["canceled; nothing was changed."]; Throw[dir, stopTag]],
      stop["Maeli ", vOld, " is installed in ", dir, ". To replace it from a script, set MaeliInstaller`$Options = {\"Overwrite\" -> True} first. Nothing was changed."]]];

  Internal`WithLocalSettings[Null,
    If[!DirectoryQ[parent],
      made = firstMissing[parent];
      If[Quiet[CreateDirectory[parent, CreateIntermediateDirectories -> True]] === $Failed,
        stop["the folder ", parent, " cannot be created. Nothing was changed."]]];
    (* everything is prepared in a hidden folder beside the target (the same disk, so that the last step is a rename) *)
    work = FileNameJoin[{parent, ".maeli-install-" <> CreateUUID[]}];
    If[Quiet[CreateDirectory[work]] === $Failed, stop["no folder can be created in ", parent, ". Nothing was changed."]];
    Internal`WithLocalSettings[Null,
      (* 1. download *)
      zip = FileNameJoin[{work, "maeli.zip"}];
      If[StringMatchQ[o["Source"], "http" ~~ ("s" | "") ~~ "://" ~~ __],
        say["downloading Maeli from ", o["Source"], " (about 90 MB) ..."];
        status = download[o["Source"], zip];
        If[status =!= 200 || !FileExistsQ[zip],
          stop["the download failed (", If[IntegerQ[status], "HTTP status " <> ToString[status], "no connection, or Mathematica could not download the file"], "). Nothing was changed. The README says how to install Maeli by hand."]],
        If[!FileExistsQ[o["Source"]] || Quiet[CopyFile[o["Source"], zip]] === $Failed,
          stop["the file ", o["Source"], " cannot be read. Nothing was changed."]]];
      If[Quiet[ExtractArchive[zip, FileNameJoin[{work, "x"}]]] === $Failed,
        stop["the downloaded archive cannot be unpacked. Nothing was changed."]];
      roots = DirectoryName /@ FileNames["Maeli.m", FileNameJoin[{work, "x"}], {2}];
      If[Length[roots] =!= 1, stop["the downloaded archive does not hold Maeli. Nothing was changed."]];
      root = First[roots];
      (* 2. fingerprints *)
      bad = damaged[root];
      If[bad === $Failed, stop["the downloaded archive has no valid list of fingerprints (FILES.sha256). Nothing was changed."]];
      If[bad =!= {}, stop["the download is damaged or incomplete: ", Length[bad], " file(s) do not agree with their fingerprints (",
        StringRiffle[Take[bad, UpTo[3]], ", "], If[Length[bad] > 3, ", ...", ""], "). Nothing was changed. Try again later."]];
      vNew = versionOf[root];
      If[o["Expect"] =!= None && vNew =!= o["Expect"],
        stop["the downloaded archive holds Maeli ", vNew, ", not the offered ", o["Expect"], " (a release made during the update?). Nothing was changed. Try again."]];
      (* 3. put it in place. The folders are checked again (another installation may have run meanwhile). The copy kept
         before goes into the work folder; on a failure everything is put back *)
      If[inspect[dir, prev] =!= vOld, stop["the folder ", dir, " changed while the installer ran. Nothing was changed. Try again."]];
      oldPrev = FileNameJoin[{work, "previous"}];
      AbortProtect[
        If[vOld =!= None,
          If[FileExistsQ[prev] && Quiet[RenameDirectory[prev, oldPrev]] === $Failed, stop[prev, " cannot be moved. Nothing was changed."]];
          If[Quiet[RenameDirectory[dir, prev]] === $Failed,
            If[DirectoryQ[oldPrev], RenameDirectory[oldPrev, prev]];
            stop["the installed copy ", dir, " cannot be moved: a file of it may be open. Quit Wolfram and try again. Nothing was changed."]];
          switchHelp[prev, "PacletInfo.wl", "PacletInfo.wl.off"],
          If[DirectoryQ[dir], DeleteDirectory[dir, DeleteContents -> False]; emptied = True]];
        If[Quiet[RenameDirectory[root, dir]] === $Failed,
          If[vOld =!= None,
            switchHelp[prev, "PacletInfo.wl.off", "PacletInfo.wl"]; RenameDirectory[prev, dir];
            If[DirectoryQ[oldPrev], RenameDirectory[oldPrev, prev]],
            If[emptied, CreateDirectory[dir]]];
          stop["the new copy cannot be put into ", dir, ". The folder is as it was before."]];
        done = True],
      (* the copy kept before is removed only when the installation is complete, file by file and only Maeli's own files
         (removeOwn), after the swap; whatever else is in it (a file saved meanwhile, even by another installation's
         kernel) is kept under a dated name. Nothing is deleted recursively but the archive and its unpacked folder *)
      If[DirectoryQ[oldPrev] && !(done && removeOwn[oldPrev]),
        kept = NestWhile[# <> "-1" &, prev <> "-" <> DateString[{"Year", "Month", "Day", "-", "Hour", "Minute", "Second"}], FileExistsQ];
        If[Quiet[RenameDirectory[oldPrev, kept]] === $Failed, kept = oldPrev];
        say[If[done, Row[{"files in the copy kept before in ", prev, " that are not Maeli's own (", StringRiffle[Take[
              StringRiffle[FileNameSplit[FileNameDrop[#, FileNameDepth[kept]]], "/"] & /@ Join @@ walk[kept][[{1, 3}]],
              UpTo[3]], ", "], ") are kept in ", kept, "."}],
          Row[{"the copy kept before in ", prev, " could not be put back; it is kept as ", kept, "."}]]];
        switchHelp[kept, "PacletInfo.wl", "PacletInfo.wl.off"]; If[helpOnQ[kept], helpNote[kept]]];
      Quiet[DeleteFile[FileNameJoin[{work, "maeli.zip"}]]];
      Quiet[DeleteDirectory[FileNameJoin[{work, "x"}], DeleteContents -> True]];
      If[kept === None || kept =!= oldPrev, Quiet[DeleteDirectory[work, DeleteContents -> False]]]],
    (* folders the installer created for a first installation are removed again when it failed *)
    If[!done && made =!= None, pruneEmpty[made]]];

  say["installed Maeli ", vNew, " in ", dir, If[vOld =!= None, Row[{" (the copy before, Maeli ", vOld, ", is in ", prev, ")"}], ""], "."];
  If[vOld =!= None && helpOnQ[prev], helpNote[prev]];
  (* 4. test *)
  If[TrueQ[o["Check"]],
    say["loading the new copy in a separate kernel, as a test ..."];
    {test, programs} = loadTest[dir, vNew];
    say[If[test === True, "the test passed.", Row[{"NOTE -- the load test did not pass: ", test, ". Maeli is installed; try to load it in a fresh kernel."}]]];
    say /@ advice[programs, fontQ[], $VersionNumber, $OperatingSystem, dir]];
  (* << Maeli` only when it finds this copy (another folder on $Path may hold a Maeli) *)
  entry = Quiet[FindFile["Maeli`"]];
  say["load it in a fresh kernel with  ",
    If[Quiet[StringQ[entry] && ToLowerCase[AbsoluteFileName[entry]] === ToLowerCase[AbsoluteFileName[FileNameJoin[{dir, "Kernel", "init.m"}]]]],
      "<< Maeli`", "Get[" <> ToString[FileNameJoin[{dir, "Maeli.m"}], InputForm] <> "]"]];
  dir], stopTag];

End[];
$ContextPath = MaeliInstaller`Private`callerPath;

CheckAbort[MaeliInstaller`Private`install[If[ValueQ[MaeliInstaller`$Options], MaeliInstaller`$Options, {}]], $Aborted]
