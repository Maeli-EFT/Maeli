(* ============================================================
   code/MaeliUpdate.m -- MaeliCheckForUpdate: is there a newer release of Maeli, and install it on request.
   Loaded by Maeli.m after code/Functions.m, if present. Nothing here runs at load: Maeli uses the internet only
   when MaeliCheckForUpdate is called.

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

   MaeliCheckForUpdate[]                      compares $MaeliVersion with the release on GitHub and prints what is
                                              new. In a notebook it asks whether to install it; in a script it says
                                              how. Result: <|"Loaded", "Latest", "Updated"|>, $Failed without the
                                              release's version (no connection).
   MaeliCheckForUpdate["Install" -> True]     installs a newer release without asking; "Install" -> False never does.

   The installation is done by install.wl of that release: it replaces the folder of the LOADED copy and keeps it
   beside as <folder>.previous (the copy kept there before: see install.wl). A git clone is never changed. The
   running kernel keeps the old version until it is restarted; when the release is already in the folder (an
   update earlier in this session) nothing is installed again. The caller's MaeliInstaller`$Options are kept.
   ============================================================ *)

MaeliCheckForUpdate::usage = "MaeliCheckForUpdate[] compares the loaded Maeli with the current release and offers to install it.";

(* where the release is read from, the folder of this copy, and extra installer options: own context, set by the tests *)
MaeliUpdate`$Base = "https://raw.githubusercontent.com/Maeli-EFT/Maeli/main/";
MaeliUpdate`$Directory = FileNameJoin[FileNameSplit[ExpandFileName[ParentDirectory[DirectoryName[$InputFileName]]]]];
MaeliUpdate`$InstallerOptions = {};

Options[MaeliCheckForUpdate] = {"Install" -> Automatic};
MaeliCheckForUpdate[opts : OptionsPattern[]] /;
  checkOptionNames[MaeliCheckForUpdate, Hold[{opts}], Keys[Options[MaeliCheckForUpdate]]] := Module[
  {inst = OptionValue["Install"], base = MaeliUpdate`$Base, dir = MaeliUpdate`$Directory, read, parts, olderQ, version, text,
   latest, a, b, onDisk, news, saved, res = None, result},
  If[!MemberQ[{Automatic, True, False}, inst],
    Print["ERROR: MaeliCheckForUpdate -- \"Install\" must be Automatic, True or False; got ", ToString[inst, InputForm], "."];
    Abort[]];
  read[f_] := Module[{r},
    If[StringStartsQ[base, "http"],
      r = Quiet[TimeConstrained[URLRead[HTTPRequest[base <> f], {"StatusCode", "BodyByteArray"}], 30, $Failed]];
      If[AssociationQ[r] && r["StatusCode"] === 200 && ByteArrayQ[r["BodyByteArray"]], ByteArrayToString[r["BodyByteArray"]], $Failed],
      If[FileExistsQ[base <> f], ReadString[base <> f], $Failed]]];
  parts[v_] := If[StringQ[v] && StringMatchQ[v, DigitCharacter .. ~~ ("." ~~ DigitCharacter ..) ...], FromDigits /@ StringSplit[v, "."], $Failed];
  (* numbers are compared, not strings: 0.3.10 is newer than 0.3.9 *)
  olderQ[x_, y_] := Order[PadRight[x, Max[Length[x], Length[y]]], PadRight[y, Max[Length[x], Length[y]]]] === 1;
  version[t_] := If[StringQ[t], First[StringCases[t, "$MaeliVersion = \"" ~~ v : Except["\""] .. ~~ "\"" :> v, 1], None], None];
  result[up_] := <|"Loaded" -> $MaeliVersion, "Latest" -> latest, "Updated" -> up|>;

  latest = version[read["Maeli.m"]];
  a = parts[$MaeliVersion]; b = parts[latest];
  If[a === $Failed || b === $Failed,
    Print["NOTE: MaeliCheckForUpdate -- the current release could not be read (no internet connection, or GitHub does not answer). The loaded version is ",
      $MaeliVersion, "; nothing was changed."];
    Return[$Failed, Module]];
  If[!olderQ[a, b],
    Print["Maeli ", $MaeliVersion, " is up to date (the current release is ", latest, ")."];
    Return[result[False], Module]];

  Print["Maeli ", latest, " is available; the loaded version is ", $MaeliVersion, "."];
  (* the section "New in <version>" of the release's README, if it has one *)
  text = read["README.md"];
  news = If[StringQ[text], StringCases[text, ("## New in " <> latest) ~~ ("\n" | "\r\n") ~~ Shortest[x___] ~~ ("\n## " | EndOfString) :> StringTrim[x], 1], {}];
  If[news =!= {}, Print["New in ", latest, ":\n\n", First[news]]];
  Which[
    FileExistsQ[FileNameJoin[{dir, ".git"}]],
      Print["The loaded copy, ", dir, ", is a git clone: update it with git pull."];
      Return[result[False], Module],
    (onDisk = parts[version[Quiet[ReadString[FileNameJoin[{dir, "Maeli.m"}]]]]]) =!= $Failed && !olderQ[onDisk, b],
      Print["Maeli ", version[Quiet[ReadString[FileNameJoin[{dir, "Maeli.m"}]]]], " is already in ", dir,
        " (installed earlier): restart the kernel (Evaluation, Quit Kernel) and load Maeli again."];
      Return[result[False], Module],
    inst === Automatic && TrueQ[$Notebooks],
      inst = TrueQ[ChoiceDialog["Install Maeli " <> latest <> " in\n" <> dir <> "\n\nin place of Maeli " <> $MaeliVersion <>
        "? The loaded copy is kept beside it as " <> FileNameTake[dir] <> ".previous.", {"Install" -> True, "Not now" -> False}, WindowTitle -> "Maeli"]],
    inst === Automatic,
      inst = False];
  If[!inst,
    Print["To install it: MaeliCheckForUpdate[\"Install\" -> True]."];
    Return[result[False], Module]];
  (* the installer reads its options from MaeliInstaller`$Options: the caller's value is put back afterwards *)
  saved = OwnValues[MaeliInstaller`$Options];
  res = Internal`WithLocalSettings[   (* WithCleanup exists from Mathematica 12.2 on *)
    MaeliInstaller`$Options = Join[{"Directory" -> dir, "Overwrite" -> True, "Expect" -> latest}, MaeliUpdate`$InstallerOptions],
    Quiet[Check[Import[base <> "install.wl", "Package"], $Failed, Import::nffil, Import::fmterr]],
    OwnValues[MaeliInstaller`$Options] = saved];
  If[StringQ[res],
    Print["Restart the kernel (Evaluation, Quit Kernel) and load Maeli again: this kernel still runs Maeli ", $MaeliVersion, "."],
    Print["NOTE: MaeliCheckForUpdate -- Maeli ", latest, " was not installed; see the messages above."]];
  result[StringQ[res]]];
