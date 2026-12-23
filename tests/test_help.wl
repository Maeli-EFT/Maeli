(* ::Package:: *)
(* ============================================================
   tests/test_help.wl -- Maeli.m registers the native help of the copy it is loaded from.

   Run:  WolframKernel -script tests/test_help.wl      (under a minute)
   Exit code 1 on any FAIL or an unexpected abort. Public data only (the current Z- and W-pole data).

   The help is the paclet MaeliHelp: PacletInfo.wl and Documentation/ beside Maeli.m, which a
   release includes. Mathematica finds a paclet only in the Applications folder,
   so Maeli.m registers the help of a copy loaded by its path. The checks use throwaway copies in a
   temporary folder: links to this copy's Maeli.m, code/ and evolution/, with or without a small
   PacletInfo.wl and one help page of their own. What is checked:
   - a copy with help: after its load exactly one MaeliHelp, at its folder, and the link of the
     BuildLikelihood page resolves to its page; a second load leaves one;
   - a second copy loaded after it: its help replaces the first's;
   - a copy without help: nothing is registered and the help registered
     before stays;
   - another copy's help that cannot be unloaded (a copy installed in the Applications folder; here
     simulated): both stay registered and the load prints one NOTE naming the other folder;
   - this copy itself, when it has the help (a release): its own pages; SKIP in a copy without help.
   Without symbolic links (the ln command) the file prints SKIP and exits 0.
   ============================================================ *)
root = ParentDirectory[DirectoryName[$InputFileName]];
tmp = CreateDirectory[];
link[src_, dst_] := RunProcess[{"ln", "-s", src, dst}]["ExitCode"] === 0;
(* a throwaway copy: links to Maeli.m, code/ and evolution/; with help: a PacletInfo.wl and one page *)
makeCopy[name_, withHelp_] := Module[{dir = FileNameJoin[{tmp, name}], ok, page},
  CreateDirectory[dir];
  ok = And @@ (link[FileNameJoin[{root, #}], FileNameJoin[{dir, #}]] & /@
    Select[{"Maeli.m", "code", "evolution"}, FileExistsQ[FileNameJoin[{root, #}]] &]);
  If[withHelp,
    Export[FileNameJoin[{dir, "PacletInfo.wl"}],
      "PacletObject[<|\"Name\" -> \"MaeliHelp\", \"Version\" -> \"0.0.1\", \"Extensions\" -> " <>
      "{{\"Documentation\", \"Language\" -> \"English\"}}|>]", "Text"];
    page = FileNameJoin[{dir, "Documentation", "English", "ReferencePages", "Symbols", "BuildLikelihood.nb"}];
    CreateDirectory[DirectoryName[page], CreateIntermediateDirectories -> True];
    Put[Notebook[{Cell[name, "Title"]}], page]];
  If[ok, dir, $Failed]];
printed = {};
load[dir_, unload_ : Automatic] := (printed = {}; loadEras = {"Current"}; loadClasses = {"ZandWpole_ee"};
  If[unload === Automatic,
    Block[{Print = (AppendTo[printed, StringJoin[ToString /@ {##}]]; Null) &}, Get[FileNameJoin[{dir, "Maeli.m"}]]],
    Block[{Print = (AppendTo[printed, StringJoin[ToString /@ {##}]]; Null) &, PacletDirectoryUnload = unload},
      Get[FileNameJoin[{dir, "Maeli.m"}]]]]);
help[] := ExpandFileName[#["Location"]] & /@ PacletFind["MaeliHelp"];
page[] := Quiet[Documentation`ResolveLink["paclet:MaeliHelp/ref/BuildLikelihood", "English", False]];
pageIn[dir_] := StringQ[page[]] && StringStartsQ[ExpandFileName[page[]], ExpandFileName[dir]];
clean[] := (Quiet[PacletDirectoryUnload[#]] & /@ help[]);

CheckAbort[
fails = 0; count = 0;
report[name_, ok_, info___] := (count++; If[!TrueQ[ok], fails++];
  Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name, If[TrueQ[ok] || {info} === {}, "", {"  ", info}]]);
clean[];
{a, b, c} = {makeCopy["A", True], makeCopy["B", True], makeCopy["C", False]};
If[MemberQ[{a, b, c}, $Failed],
  Print["SKIP  test_help: no symbolic links (ln) on this system"]; DeleteDirectory[tmp, DeleteContents -> True]; Exit[0]];

load[a];
report["a copy with help: one MaeliHelp, at its folder", help[] === {ExpandFileName[a]}, help[]];
report["... and the BuildLikelihood page is its own", pageIn[a], page[]];
report["... the load printed no NOTE of the help", !AnyTrue[printed, StringStartsQ[#, "NOTE: Maeli"] &], printed];
load[a];
report["a second load of the same copy leaves one MaeliHelp", help[] === {ExpandFileName[a]}, help[]];
load[b];
report["a second copy: its help replaces the first's", help[] === {ExpandFileName[b]}, help[]];
report["... and the BuildLikelihood page is the second copy's", pageIn[b], page[]];
load[c];
report["a copy without help registers nothing, and the help before stays", help[] === {ExpandFileName[b]}, help[]];
PacletDirectoryLoad[a];
load[b, Function[Null]];
report["another copy's help that cannot be unloaded: both registered",
  Sort[help[]] === Sort[{ExpandFileName[a], ExpandFileName[b]}], help[]];
report["... with one NOTE naming the other folder",
  Count[printed, s_String /; StringStartsQ[s, "NOTE: Maeli -- the help of another Maeli copy"] && StringContainsQ[s, a]] === 1, printed];
clean[];
If[FileExistsQ[FileNameJoin[{root, "PacletInfo.wl"}]],
  load[root];
  report["this copy: its own help is registered", help[] === {ExpandFileName[root]}, help[]];
  report["... and F1 on BuildLikelihood opens its page", pageIn[root], page[]];
  clean[],
  Print["SKIP  this copy has no help: its own pages are not checked"]];
DeleteDirectory[tmp, DeleteContents -> True];

Print[];
Print[If[fails === 0, "ALL " <> ToString[count] <> " CHECKS PASS", ToString[fails] <> " of " <> ToString[count] <> " CHECKS FAIL"]];
Exit[If[fails === 0, 0, 1]],
Print["FAIL  unexpected abort"]; Exit[1]]
