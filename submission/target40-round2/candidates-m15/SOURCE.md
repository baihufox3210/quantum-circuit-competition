# M15 DQI candidate: verified locally, packaged in ../optimized-m15

- File: dqi.kmb, SHA-256 a245d193675198e073675895a0bff2b2877d027625ad53ed8438a9f6113d5cb1 (matches upstream pin)
- Author: maoxin123; lineage in ../licenses/NOTICE.maoxin123-bundle
- Source: https://www.kaggle.com/datasets/maoxin123/vqcc-open-challenge-33794-bundle, member dqi/dqi_m15.kmb.xz (SHA-256 47e0b828bfa22d2bb11e277c1da6e46655624cd64366b843659c4727b8876bdb)
- Notebook: https://www.kaggle.com/code/maoxin123/qcc-33-795-open-challenge-falsification-ledger (version 7)
- Licence: Apache-2.0 (dataset metadata and NOTICE)
- Measured cost: 304626614249.2581 (900 qubits, 102,400 shots, 0 value errors, 0 phase errors); equals the published value
- Verification: ../verify/dqi-m15.json, produced by ../verify/verify_dqi_nodepth.py. It executes the bundled verifier source
  with only the report-only `reaction_depth()` call skipped, because that call exceeded a 12 GB memory cap.
  Sampling, error checks and score are unchanged.
