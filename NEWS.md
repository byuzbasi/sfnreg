# gewr 0.2.0

* `sfn_fit()` defaults to SFN-Auto. It uses the same training blocks to
  compare SFN-L² and SFN-Elastic. Either representation can also be fixed.
* `sfn_select()` reads full-precision scores and reports a shared boundary
  when both methods choose the same weights without curve localization.
* `sfn_prepare()` reuses batched SVD factors within an R session.
  `sfn_diagnostics()` reports local support, conditioning and eligible scores.
* The 21 existing exports and their defaults remain available. Historical
  runs keep their original method identifiers.

# gewr 0.1.0.9001

Private development candidate.

* Adds an explicit cached-CV interface over the previously validated RcppArmadillo backend.
* Preserves all existing exported functions and their defaults.
* Adds English documentation and a local example gallery drawn from completed studies.
* Keeps historical ANOVA helpers for compatibility; they are research diagnostics, not a generally validated testing procedure.
