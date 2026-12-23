(* ::Package:: *)
(* ============================================================
   tests/regression.wl -- reference chi^2 values of standard likelihoods.

   Run from anywhere (calling the kernel directly is the most robust):
     WolframKernel -script tests/regression.wl
   Prints PASS / FAIL per row and a summary; exit code 1 on any FAIL.

   Each row: chi^2 at the SM point and with every Wilson coefficient = 1,
   and the number of variables, at full precision. Tolerance: relative 1e-12
   (term reordering can move the last bits), absolute 1e-9 near zero.
   ============================================================ *)
(* The whole run sits in one CheckAbort: -script exits 0 after an Abort[],
   so an unexpected abort anywhere must turn into exit code 1 explicitly. *)
CheckAbort[
root = ParentDirectory[DirectoryName[$InputFileName]];
SetDirectory[root];
Block[{Print}, Get["Maeli.m"]];
(* a row without the option "EFTtruncation" is a quadratic one: "Quadratic" is set as the default here (the default of
   Maeli is "Linear"; a load of Maeli.m resets it) *)
SetOptions[BuildLikelihood, "EFTtruncation" -> "Quadratic"];

(* A copy with development-only data also holds classes that this release does
   not include (Diboson_LHC, the ttV subclass of Top_LHC); the rows built from them are in a
   file of their own, which only such a copy has. Which kind of copy this is comes from its
   layout (a copy with development-only data has an export folder), not from what loaded: there
   a missing rows file is a FAIL. The class inventory is checked against the kind of copy. *)
dev = DirectoryQ[FileNameJoin[{root, "export"}]];
publicClasses = {"AbovePole_ee", "Higgs_LHC", "Top_LHC", "ZandWpole_ee"};
classesHere = Union[#["Class"] & /@ unfilteredBlocks[]];
inventoryOK = If[dev, SubsetQ[classesHere, Join[publicClasses, {"Diboson_LHC"}]],
                      classesHere === publicClasses];
pub[era_] := Join[GetObservables[era, "Top_LHC", {"tt", "4top"}], GetObservables[era, "Higgs_LHC"]];
sets = <|
  "DatasetLEP"     -> GetObservables["Current", "ZandWpole_ee"],
  "DatasetFCCee1"  -> GetObservables["Future", "ZandWpole_ee", EWPOTheory -> "S1"],
  "DatasetFCCee0"  -> GetObservables["Future", "ZandWpole_ee", EWPOTheory -> "S0"],
  "DatasetFCCee3"  -> GetObservables["Future", "ZandWpole_ee", EWPOTheory -> "S3"],
  "AngularRatios_S3" -> GetObservables["Future", "ZandWpole_ee", "angular_ratios", EWPOTheory -> "S3"],
  "TTbarThreshold_S0" -> GetObservables["Future", "AbovePole_ee", "tt_threshold", EWPOTheory -> "S0"],
  "TTbarThreshold_S3" -> GetObservables["Future", "AbovePole_ee", "tt_threshold", EWPOTheory -> "S3"],
  "PublicLHC_Current" -> pub["Current"],
  "PublicLHC_Future"  -> pub["Future"],
  "HiggsMu_SS"       -> GetObservables["Current", "Higgs_LHC", "signal_strength"],
  "HiggsLHC_Current" -> GetObservables["Current", "Higgs_LHC"],
  "HiggsLHC_Future"  -> GetObservables["Future", "Higgs_LHC"],
  "EEff_S1" -> GetObservables["Future", "AbovePole_ee", "difermion"],
  "EEff_S0" -> GetObservables["Future", "AbovePole_ee", "difermion", EWPOTheory -> "S0"],
  "TTbar_Current" -> GetObservables["Current", "Top_LHC", "tt"],
  "FourTop_Current" -> GetObservables["Current", "Top_LHC", "4top"],
  "FourTop_Future"  -> GetObservables["Future", "Top_LHC", "4top"],
  "EEWW_Current" -> GetObservables["Current", "AbovePole_ee", {"eeWW", "W_branching"}],
  "WBranching_Future" -> GetObservables["Future", "AbovePole_ee", "W_branching"],
  "EEWW_FCC_S1" -> GetObservables["Future", "AbovePole_ee", "eeWW"],
  "EEWW_FCC_S0" -> GetObservables["Future", "AbovePole_ee", "eeWW", EWPOTheory -> "S0"],
  "EEWW_FCC_ang240" -> GetObservables["Future", "AbovePole_ee", "eeWW", All, "FCCee_WW_angular_240GeV"],
  "LEP2ff_Current" -> GetObservables["Current", "AbovePole_ee", "difermion"],
  "TTbb_Current" -> GetObservables["Current", "Top_LHC", "ttbb"],
  "TTbb_Future"  -> GetObservables["Future", "Top_LHC", "ttbb"],
  "SingleTop_Current" -> GetObservables["Current", "Top_LHC", "single_top"],
  "SingleTop_Future"  -> GetObservables["Future", "Top_LHC", "single_top"],
  "EEZH_FCC_S1" -> GetObservables["Future", "AbovePole_ee", "Higgs"],
  "EEZH_FCC_S0" -> GetObservables["Future", "AbovePole_ee", "Higgs", EWPOTheory -> "S0"],
  "EEZH_FCC_S2" -> GetObservables["Future", "AbovePole_ee", "Higgs", EWPOTheory -> "S2"],
  "EEZH_FCC_S3" -> GetObservables["Future", "AbovePole_ee", "Higgs", EWPOTheory -> "S3"],
  "DatasetLEP_Legacy" -> GetObservables["Current", "ZandWpole_ee"]|>;

(* {set, options, chi2(SM), chi2(all WCs = 1), number of variables}. The rows with "EFTtruncation" -> "Linear" pin the
   default of Maeli. The set names say what a row selects (sets, above). *)
reference = {
  {"DatasetLEP", {"PertOrder" -> "NLO", "SMPredictions" -> "Best"}, 20.1229657943963, 644294.3232130753, 196},
  {"DatasetFCCee1", {"PertOrder" -> "NLO", "SMPredictions" -> "Best"}, 0., 4.400373294079171*^8, 196},
  {"DatasetLEP", {"PertOrder" -> "NLO", "SMPredictions" -> "OrderMatched"}, 20.1229657943963, 644294.3232130753, 196},
  {"DatasetFCCee1", {"PertOrder" -> "NLO", "SMPredictions" -> "OrderMatched"}, 0., 4.400373294079171*^8, 196},
  {"DatasetLEP", {"PertOrder" -> "LO", "SMPredictions" -> "Best"}, 20.1229657943963, 590946.5658971209, 41},
  {"DatasetFCCee1", {"PertOrder" -> "LO", "SMPredictions" -> "Best"}, 0., 3.989477293052182*^8, 41},
  {"DatasetLEP", {"PertOrder" -> "LO", "SMPredictions" -> "OrderMatched"}, 20.1229657943963, 590946.5658971209, 41},
  {"DatasetFCCee1", {"PertOrder" -> "LO", "SMPredictions" -> "OrderMatched"}, 0., 3.989477293052182*^8, 41},
  (* Higgs signal strengths (HiggsMu_SS), and with the di-Higgs blocks (HiggsLHC) *)
  {"HiggsMu_SS", {}, 63.727454540328324, 4.1987402782625234*^8, 69},
  {"HiggsMu_SS", {"EFTtruncation" -> "Linear"}, 63.727454540328324, 723653.3837252209, 53},
  {"HiggsLHC_Current", {}, 63.79384458182211, 4.213430744071549*^8, 70},
  {"HiggsLHC_Future", {}, 0., 5.089640704019579*^9, 70},
  {"HiggsLHC_Current", {"EFTtruncation" -> "Linear"}, 63.7938445818221, 725115.2694082649, 54},
  {"HiggsLHC_Future", {"EFTtruncation" -> "Linear"}, 0., 7.429674799992446*^6, 54},
  {"DatasetLEP_Legacy", {"EWPOSMSet" -> "Legacy"}, 20.402747279685695, 645557.0967567464, 196},
  (* FCC-ee scenario S0, all-conservative theory errors *)
  {"DatasetFCCee0", {"PertOrder" -> "NLO"}, 0., 1.0254451151153463*^8, 196},
  {"DatasetFCCee0", {"PertOrder" -> "LO"}, 0., 9.246046116006611*^7, 41},
  (* FCC-ee with the older theory errors of FCCeeThErr2025 *)
  {"DatasetFCCee1", {"DataOverrides" -> FCCeeThErr2025}, 0., 3.315238524228576*^8, 196},
  (* Top_LHC tt + 4top with Higgs_LHC *)
  {"PublicLHC_Current", {"PertOrder" -> "NLO", "SMPredictions" -> "Best"}, 71.16587005777532, 4.224169786971421*^8, 111},
  {"PublicLHC_Current", {"PertOrder" -> "NLO", "SMPredictions" -> "OrderMatched"}, 153.45936188108502, 4.224177966873848*^8, 111},
  {"PublicLHC_Future", {"PertOrder" -> "NLO", "SMPredictions" -> "Best"}, 0., 5.090922947946355*^9, 111},
  {"PublicLHC_Future", {"PertOrder" -> "NLO", "SMPredictions" -> "OrderMatched"}, 156.79853786960498, 5.0909204121956005*^9, 111},
  {"PublicLHC_Current", {"PertOrder" -> "NLO", "SMPredictions" -> "Best", "EFTtruncation" -> "Linear"}, 71.16587005777532, 725914.2999988929, 77},
  {"PublicLHC_Future", {"PertOrder" -> "NLO", "SMPredictions" -> "Best", "EFTtruncation" -> "Linear"}, 0., 7.430559678589847*^6, 77},
  (* FCC-ee top threshold scan: a measurement of (m_t^pole, alpha_s), no WCs.
     Without ParametricSM it is inert; with it the two variables are the input shifts. *)
  {"TTbarThreshold_S0", {}, 0., 0., 0},
  {"TTbarThreshold_S0", {"ParametricSM" -> "Linear"}, 0., 4.1931286249350645*^7, 2},
  {"TTbarThreshold_S3", {"ParametricSM" -> "Linear"}, 0., 6.913366664216316*^8, 2},
  (* S3 = no theory errors; it also holds the Z-pole angular ratios
     (Zpole_Rel_angular_ratios, 40 bins), which exist in S3 only. The LO row has 48
     variables, not 41: the ratios add the four-lepton contact terms. *)
  {"DatasetFCCee3", {"PertOrder" -> "NLO"}, 0., 8.255968909332508*^9, 196},
  {"DatasetFCCee3", {"PertOrder" -> "LO"}, 0., 6.911248669763187*^9, 48},
  {"AngularRatios_S3", {}, 0., 1.6844290569988797*^9, 178},
  {"DatasetFCCee3", {"ParametricSM" -> "Linear", "EFTtruncation" -> "Linear"}, 0., 1.0805190418461035*^12, 183},
  (* FCC-ee e+e- -> f fbar in bins of cos theta:
     the 8 blocks of S1 and of S0 (theory errors in S0 only), Asimov *)
  {"EEff_S1", {}, 0., 3.96823420557552*^9, 87},
  {"EEff_S0", {}, 0., 5.1203537614697117*^8, 87},
  {"EEff_S1", {"EFTtruncation" -> "Linear"}, 0., 1.3889822050612464*^9, 59},
  {"EEff_S0", {"EFTtruncation" -> "Linear"}, 0., 1.0300566452941409*^8, 59},
  (* the four-top block alone (one observable with a CMS and an ATLAS bin), with and without the K-factor lift *)
  {"FourTop_Current", {}, 3.426999703923501, 2252.9183973247455, 99},
  {"FourTop_Current", {"BSMKFactorLift" -> True}, 3.426999703923501, 9663.886054268049, 99},
  {"FourTop_Future", {}, 0., 10230.915228532567, 99},
  {"FourTop_Current", {"EFTtruncation" -> "Linear"}, 3.426999703923501, 8.502348288047068, 64},
  {"FourTop_Future", {"EFTtruncation" -> "Linear"}, 0., 5.002330132742868, 64},
  (* the CMS t tbar block alone with the K-factor lift: m_tt lifted bin by bin, the two normalized shapes
     with their "Lifted" tables (the absolute shifts lifted, then normalized) *)
  {"TTbar_Current", {"BSMKFactorLift" -> True}, 3.945025772029718, 1.4105571921043675*^6, 96},
  {"TTbar_Current", {"EFTtruncation" -> "Linear"}, 3.945025772029718, 790.5282423400702, 61},
  (* W pairs:
     Current = the LEP2 total rate (8 energies), the shape of the W- angular distribution (4 energies,
     9 bins each) and the three leptonic W branching fractions; Future = the FCC-ee branching fractions. *)
  {"EEWW_Current", {}, 59.545000169215086, 375.0651257671286, 22},
  {"EEWW_Current", {"EFTtruncation" -> "Linear"}, 59.545000169215086, 477.3600739170116, 11},
  {"WBranching_Future", {}, 0., 1114.7240592152707, 17},
  (* the systematic error doubled: sees an exchange of the statistical and the systematic error, which leaves
     every row with unscaled errors unchanged *)
  {"WBranching_Future", {"SystErrScale" -> 2}, 0., 497.43824599157176, 17},
  (* the statistical error halved: no other row pins "StatErrScale", which acts on split-schema errors only; and
     "ExpErrScale" on the combined errors of the LEP pole data *)
  {"WBranching_Future", {"StatErrScale" -> 0.5}, 0., 1989.752983966287, 17},
  {"DatasetLEP", {"ExpErrScale" -> 2, "PertOrder" -> "LO"}, 5.111498113997435, 171823.2023131321, 41},
  (* LEP2 e+e- -> f fbar: the LEP combination (totals,
     normalized mu/tau shapes, Bhabha) and the heavy-flavor results of the four experiments; 79 of the 87
     real coefficients enter (the top ones do not), 54 linearly *)
  {"LEP2ff_Current", {}, 400.96231277077493, 99578.63069147829, 79},
  {"LEP2ff_Current", {"EFTtruncation" -> "Linear"}, 400.96231277077493, 35072.154440268256, 54},
  (* W pairs at FCC-ee: the total rate at
     240, 345, 365 GeV and the averages of our optimal observables; theory errors in S0 only *)
  {"EEWW_FCC_S1", {}, 0., 1.234576729758073*^6, 22},
  {"EEWW_FCC_S0", {}, 0., 1.0954738828832512*^6, 22},
  {"EEWW_FCC_S1", {"EFTtruncation" -> "Linear"}, 0., 1.337352429845013*^6, 11},
  (* the 240 GeV angular averages alone: CHud[1,1] and CHud[2,2] cancel exactly from a normalized average, so they are
     not among the 16 variables *)
  {"EEWW_FCC_ang240", {}, 0., 569787.0910278191, 16},
  (* the t tbar b bbar block alone: one observable, four Current bins / three
     Future bins, SM = the papers' predictions at every order *)
  {"TTbb_Current", {}, 2.8242981590636944, 270.35829878857163, 122},
  {"TTbb_Future", {}, 0., 543.3189294985261, 122},
  {"TTbb_Current", {"EFTtruncation" -> "Linear"}, 2.824298159063694, 9.983936591013766, 76},
  {"TTbb_Future", {"EFTtruncation" -> "Linear"}, 0., 5.392075600757088, 76},
  (* single top: t and s channel, tW and the
     W helicities, 12 Current observables (5.02-13.6 TeV; one observable per shared SM prediction) and 7 HL-LHC
     projections *)
  {"SingleTop_Current", {}, 11.15263460072824, 19106.72522679206, 56},
  {"SingleTop_Current", {"EFTtruncation" -> "Linear"}, 11.15263460072824, 883.6764600530744, 18},
  {"SingleTop_Future", {}, 0., 93609.63101167184, 56},
  (* FCC-ee e+e- -> Z H: one observable, 22 bins (sigma(ZH) and
     sigma(ZH) x Br at 240 and 365 GeV, ratios to the SM), Asimov; S0 conservative, S1 = S2 aggressive theory errors,
     S3 none; NLO 229 coefficients (228 with a linear term), LO 53 *)
  {"EEZH_FCC_S1", {}, 0., 1.3132892648783932*^10, 229},
  {"EEZH_FCC_S1", {"PertOrder" -> "LO"}, 0., 1.3159992607224218*^10, 53},
  {"EEZH_FCC_S1", {"EFTtruncation" -> "Linear"}, 0., 3.590331746402364*^7, 228},
  {"EEZH_FCC_S0", {}, 0., 1.097211676648465*^10, 229},
  {"EEZH_FCC_S2", {}, 0., 1.3132892648783932*^10, 229},
  {"EEZH_FCC_S3", {}, 0., 1.5352002205786127*^10, 229}};
(* the rows that need data this release does not include (only a copy with development-only data has them) *)
devRowsFile = FileNameJoin[{root, "tests", "regression_dev_rows.wl"}];
devRowsMissing = dev && !FileExistsQ[devRowsFile];
If[dev && !devRowsMissing, Get[devRowsFile]];

(* BuildLikelihood holds its arguments (HoldRest), so pass VALUES via a
   helper: its arguments are evaluated before they are inserted. *)
build[name_, blocks_, o_List] := BuildLikelihood[name, blocks, "BuildPullTable" -> False, o];
(* a long override list is printed as its length *)
label[o_] := o /. ("DataOverrides" -> l_List) :> ("DataOverrides" -> ToString[Length[l]] <> " rules");
close[x_, ref_] := If[Abs[ref] < 1*^-9, Abs[x] < 1*^-9, Abs[x - ref] <= 1*^-12 Abs[ref]];
fails = 0; skipped = 0;
If[devRowsMissing, fails++; Print["FAIL  the file of the rows that need development-only data is missing in this copy"]];
If[!inventoryOK, fails++;
  Print["FAIL  class inventory of this ", If[dev, "copy with development-only data", "copy"], ": ", classesHere]];
Do[
  Module[{set, opts, sm0, wc0, nv0, lik, out, v, sm, wc, ok},
    {set, opts, sm0, wc0, nv0} = r;
    If[MissingQ[sets[set]],
      skipped++; Print["SKIP  ", StringPadRight[set, 18], " ", label[opts], "   (needs data this release does not include)"];
      Continue[]];
    (* a build that aborts is a FAIL that shows the engine's ERROR lines *)
    {lik, out} = Reap[CheckAbort[
      Block[{Print = Sow[StringJoin[ToString /@ {##}]] &}, build[set, sets[set], opts]], $Aborted]];
    If[lik === $Aborted,
      fails++;
      Print["FAIL  ", StringPadRight[set, 18], " ", label[opts], "   ABORTED: ",
        Select[Flatten[out], StringStartsQ[#, "ERROR"] &]],
      v = lik["Variables"];
      (* a bundle above $SymbolicChi2MaxTerms has no symbolic chi2 (Missing["NotBuilt"]): the arrays then *)
      If[MissingQ[lik["Chi2"]],
        With[{f = Chi2Function[lik, v]}, sm = f[ConstantArray[0., Length[v]]]; wc = f[ConstantArray[1., Length[v]]]],
        sm = lik["Chi2"] /. Thread[v -> 0];
        wc = lik["Chi2"] /. Thread[v -> 1.]];
      ok = TrueQ[close[sm, sm0] && close[wc, wc0] && Length[v] === nv0];
      If[!ok, fails++];
      Print[If[ok, "PASS  ", "FAIL  "], StringPadRight[set, 18], " ", label[opts],
        If[ok, "", {"   got chi2(SM)=", InputForm[sm], " chi2(WC=1)=", InputForm[wc],
                    " nVars=", Length[v], "   expected ", sm0, " ", wc0, " ", nv0}]]]],
  {r, reference}];

Print["\nregression: ", Length[reference] - fails - skipped, " PASS, ", fails, " FAIL",
      If[skipped > 0, ", " <> ToString[skipped] <> " skipped (they need data this release does not include)", ""]];
Exit[If[fails === 0, 0, 1]],
(* any abort outside a build row (loading, selecting the data) *)
Print["\nregression: ABORTED before completing (re-run the failing step ",
      "without Block[{Print}, ...] to see its ERROR)."]; Exit[1]];
