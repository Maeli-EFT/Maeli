(* ============================================================
   _DisplayNames.m -- Display names of the 21 Z- and W-pole
   observables. Loaded ahead of the registry files via the
   leading-underscore sort order. Uses guard + AssociateTo so this
   file plays nicely with sibling _DisplayNames.m files in other
   class trees (e.g. Top_LHC/tt), which load earlier and would
   otherwise be clobbered by a plain reassignment.
   ============================================================ *)
If[!AssociationQ[ObsDisplayNames], ObsDisplayNames = <||>];
AssociateTo[ObsDisplayNames, <|
  "AeLR"   -> "\!\(\*SubscriptBox[\(A\), \(e\)]\)",
  "AmuLR"  -> "\!\(\*SubscriptBox[\(A\), \(\[Mu]\)]\)",
  "AtauLR" -> "\!\(\*SubscriptBox[\(A\), \(\[Tau]\)]\)",
  "AsLR"   -> "\!\(\*SubscriptBox[\(A\), \(s\)]\)",
  "GamZ"   -> "\!\(\*SubscriptBox[\(\[CapitalGamma]\), \(Z\)]\)",
  "SigmaZ" -> "\!\(\*SubscriptBox[\(\[Sigma]\), \(had\)]\)",
  "Re"     -> "\!\(\*SubscriptBox[\(R\), \(e\)]\)",
  "Rmu"    -> "\!\(\*SubscriptBox[\(R\), \(\[Mu]\)]\)",
  "Rtau"   -> "\!\(\*SubscriptBox[\(R\), \(\[Tau]\)]\)",
  "AeFB"   -> "\!\(\*SubsuperscriptBox[\(A\), \(FB\), \(0, e\)]\)",
  "AmuFB"  -> "\!\(\*SubsuperscriptBox[\(A\), \(FB\), \(0, \[Mu]\)]\)",
  "AtauFB" -> "\!\(\*SubsuperscriptBox[\(A\), \(FB\), \(0, \[Tau]\)]\)",
  "Rb"     -> "\!\(\*SubscriptBox[\(R\), \(b\)]\)",
  "Rc"     -> "\!\(\*SubscriptBox[\(R\), \(c\)]\)",
  "AbFB"   -> "\!\(\*SubsuperscriptBox[\(A\), \(b\), \(FB\)]\)",
  "AcFB"   -> "\!\(\*SubsuperscriptBox[\(A\), \(c\), \(FB\)]\)",
  "AbLR"   -> "\!\(\*SubscriptBox[\(A\), \(b\)]\)",
  "AcLR"   -> "\!\(\*SubscriptBox[\(A\), \(c\)]\)",
  "AsFB"   -> "\!\(\*SubsuperscriptBox[\(A\), \(s\), \(FB\)]\)",
  "MW"     -> "\!\(\*SubscriptBox[\(m\), \(W\)]\)",
  "GamW"   -> "\!\(\*SubscriptBox[\(\[CapitalGamma]\), \(W\)]\)"
|>];
