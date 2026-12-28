# C45 factorization and precision margin

The seven-bit `(R, B, C) = (9, 127, 45)` FeMoCo factorization is credited to Kydyrbek Kozykorpesh (kozykappa), with an earlier factorization credited to goodpjw2008. The input is the factorization NPZ from youich wada's V33 notebook version 2, distributed through the Apache-2.0 public circuits dataset version 354 by manwithacat. The factorization does not require the loaders shipped in that dataset.

- [Original kozykappa notebook](https://www.kaggle.com/code/kozykappa/vqcc-33-31437-dqi-zero-failure)
- [Youich wada's notebook and credits](https://www.kaggle.com/code/youichwada/vqcc-33-98422-v33-quotient-3-group-dfthc)
- [Public dataset version 354](https://www.kaggle.com/datasets/manwithacat/vqcc-apache-public-circuits/versions/354)
- [Paired-product loader method](https://github.com/wahyurahmaniar/Verifiable-Quantum-Circuit-Compilation/tree/b3a4ce70a669aa859218a68ee8231cabde85e36c/chemistry)

From the competition data directory, download and validate the input file.

```sh
curl -fsSL --get \
  'https://www.kaggle.com/api/v1/datasets/download/manwithacat/vqcc-apache-public-circuits/factorizations%2F4dd560f0e071.npz' \
  --data-urlencode 'datasetVersionNumber=354' \
  -o /tmp/c45-input.npz
printf '%s\n' '31f132eb15e6eb3843a58e4f4238cc1918908ad52aa6746d4f4d8507b472c320  /tmp/c45-input.npz' | sha256sum -c
```

The local refit holds every Givens word fixed. It adjusts the weight and identity arrays by minimum-norm steps constrained by the two coefficient residuals and the SOS gap. The measured one- and two-body errors are 19.99900002 and 19.99900000 mHa, with `E_gap = 3.91490000003` Ha and `lambda_eff = 46.86249608`. The reusable margin result `c45-margin.npz` has SHA-256 `7834eb8ebec777683c2e11f101b2029f6e8ff28c7c63334aa18a7856ef5f8021`.

```sh
OPENBLAS_NUM_THREADS=2 PYTHONPATH=kickmix:. ../.venv/bin/python \
  submission/strategy-round/dfthcsos/refit_precision_margin.py \
  /tmp/c45-input.npz /tmp/c45-margin.npz
```

Any full-XOR loader family generated from the original factorization's angle words can use this refit. The source loader algorithm is selected independently during packaging.
