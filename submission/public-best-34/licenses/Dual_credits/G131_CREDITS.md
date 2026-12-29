# G131 Attribution & Credits (Apache-2.0)

Confirmed Kaggle Public LB: 33.98608 (G131)
DF-THC 2-salt verified score: 243,540,420.507688 (3,205 CCX/pass, Q=405, T=12,832)

Upstream credits (original builder first):
1. Syed Asad Ali (foundational baselines across invsqrt, dqi, and dfthcsos)
2. Areeb Ali (areebbb) (dqi.kmb early-phase correction 8c4128187f6f, -0.50061 Toffolis/shot on Atakan 14a1e38b)
3. Atakan Aldemir (dqi 14a1e38b One Square / Two XOR Networks and invsqrt V12)
4. Borrun (C10 4->3 overlapping-group loader method for angle_k_5,10,14 and E1073 inverse)
5. Kaliden Aiarys (invsqrt.kmb V27 shared-products & affine-block reduction, 9471ca0257e2)
6. Kydyrbek Kozykorpesh (kozykappa) (dfthcsos/submission.npz 31f132eb15e6 & vqcc-early-phase-shared-xor)
7. goodpjw2008 (dfthcsos factorization & stacking)
8. kirilltym (dfthcsos V27 loaders)
9. Vladislav Lavrentev (dfthcsos & dqi contributions)
10. Moran Zavdi (dqi contributions)
11. Mingkang Yan (dqi V2 contributions)
12. Gatewood (invsqrt contributions)
13. lijiancheng123 (dqi contributions)

Local contributions (this notebook):
- dfthcsos/angle_k_13.kmb (199 -> 198 CCX, Q=127, HMR=81): Exact 77-row V33 quotient + 3 overlapping groups ([18, 18, 12]), 0 errors on all 2,438 addr-dir pairs and 0 phase errors.
- dfthcsos/angle_k_9.kmb  (198 -> 197 CCX, Q=127, HMR=81): Exact 77-row V33 quotient + 3 overlapping groups ([19, 20, 12]), 0 errors on all 2,438 addr-dir pairs and 0 phase errors.
