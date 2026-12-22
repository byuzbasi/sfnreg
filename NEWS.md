# sfnreg 0.2.0

* First public version under the name `sfnreg`. Use `library(sfnreg)`.
  Earlier development builds used the name `gewr`. All 25 exported functions
  retain their names and arguments. Recreate cached objects in a new session.

* `sfn_fit()` defaults to SFN-Auto. It uses the same training blocks to
  compare SFN-L² and SFN-Elastic. Either representation can also be fixed.
* `sfn_select()` reads full-precision scores and reports a shared boundary
  when both methods choose the same weights without curve localization.
* `sfn_prepare()` reuses batched SVD factors within an R session.
  `sfn_diagnostics()` reports local support, conditioning and eligible scores.
* Historical runs retain their original method identifiers.

# 0.1.0.9001

* Adds an explicit cached-CV interface over the previously validated RcppArmadillo backend.
* Preserves all existing exported functions and their defaults.
* Adds English documentation and examples.
* Keeps historical ANOVA helpers for compatibility; they are research diagnostics, not a generally validated testing procedure.
