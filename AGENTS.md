# RoBSA development

This branch pairs with the BayesTools rewrite. Use the parent workspace
R launcher, matched libraries, and JAGS 5. Historical tests and snapshots
in tests/reference and tests/results require the earlier software.

- Register the AFT family once in the ordered family list and mirror the
  integer contract in src/RoBSA.cc. The likelihood must include the event
  density Jacobian in observed time units. Keep censoring endpoints and
  design rows in their original order.
- Use BayesTools declarations for designs, priors, sampling, evidence and
  weighted joint samples. Keep the component table, including exact,
  sampled, failed and excluded states. Reweighting changes model mass
  while leaving successful fit records intact.
- Use the selected source row for both the location and any auxiliary.
  Undefined quantities require explicit masks. Summaries must report
  undefined mass. Preserve each conditional population's identity.
- Prepare detached numerical plots first. Drawing may use only the table.
  Verify serialization across sessions.
- Run the default testthat suite and source check. Run the separate
  historical scenarios from the checkout root in an isolated library.
  Keep new plots and timing files in workspace scratch.
