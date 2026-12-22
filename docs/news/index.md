# Changelog

## sfnreg 0.2.0

- First public version under the name `sfnreg`. Use
  [`library(sfnreg)`](https://github.com/byuzbasi/sfnreg). Earlier
  development builds used the name `gewr`. All 25 exported functions
  retain their names and arguments. Recreate cached objects in a new
  session.

- [`sfn_fit()`](https://byuzbasi.github.io/sfnreg/reference/sfn.md)
  defaults to SFN-Auto. It uses the same training blocks to compare
  SFN-L² and SFN-Elastic. Either representation can also be fixed.

- [`sfn_select()`](https://byuzbasi.github.io/sfnreg/reference/sfn.md)
  reads full-precision scores and reports a shared boundary when both
  methods choose the same weights without curve localization.

- [`sfn_prepare()`](https://byuzbasi.github.io/sfnreg/reference/sfn.md)
  reuses batched SVD factors within an R session.
  [`sfn_diagnostics()`](https://byuzbasi.github.io/sfnreg/reference/sfn.md)
  reports local support, conditioning and eligible scores.

- Historical runs retain their original method identifiers.
