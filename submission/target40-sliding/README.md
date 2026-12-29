# 化學滑動快取版

推薦 [submission.zip](submission.zip)。[清單](manifest.json) 記錄 18 個成員的 SHA-256。ZIP 的 SHA-256 為 `e226cbc7f0b429688d83f2bde023cf440849dd7b83612e5d3c274297ebae584e`。

| 版本 | 每趟 Toffoli | 化學成本 | 預設種子 | seed 571 |
| --- | ---: | ---: | ---: | ---: |
| Shared-v2 | 3,725 | 263,281,000.97 | 32.6502 | 32.7805 |
| 15 個自製 loader | 3,566 | 257,244,212.57 | 32.9036 | 33.0349 |
| 公開 slot 0 + 14 個自製 loader | 3,553 | 256,750,753.11 | 32.9247 | 33.0561 |

兩個新版均使用 7-bit C45 和同一批重新擬合的權重。推薦版的 15 個成本依序為 243、254、228、228、230、254、231、254、231、229、230、254、230、229、228。自製 slot 0 為 256。ANGLE 峰值 128 qubits，官方總計 405 qubits、13,528 Toffoli。分數為本機估計，未送出。

## 重建

從 data/ 執行，先確認 Git LFS 已提供下列來源檔。工作目錄由腳本新建。腳本跑權重調整、生成、符號證明、官方化學驗證、抽樣 XOR、逐成員核對與 ZIP 重建，最後比對清單和 ZIP 的每個位元組。

```sh
sh submission/target40-sliding/rebuild.sh ../.qvcc-scratch/sliding-rebuild
```

若要產生全自製 loader，使用上一步的 refit.npz，省略公開 slot 0 參數。

```sh
export PYTHONPATH=kickmix:.
work=../.qvcc-scratch/sliding-rebuild
"$HOME/.local/bin/qvcc-run" ../.venv/bin/python -B -m verifiers.dfthcsos.example_submission.sliding_angle_k_circuit "$work/refit.npz" "$work/own"
"$HOME/.local/bin/qvcc-run" ../.venv/bin/python -B submission/target40-sliding/package.py "$work/own" "$work/own-bundle"
```

[官方化學報告](verify/chemistry.json) 共 78,016 shots，另有 [969,105 次 XOR 測試](verify/xor.json)。[符號檢查](verify/proof.json) 以 NPZ 的角度字為規格，逐一驗證所有有效位址、任意 target 和每個 HMR 分支。以布林多項式追蹤位元與相位，要求輸出正確、位址還原、暫存歸零且相位為零。適用範圍限於該工具支援的閘。另附 [全自製 loader 的官方結果](verify/own-final-report.json)、[XOR](verify/own-final-xor.json) 和 [符號檢查](verify/own-final-proof.json)。DQI 和 InvSqrt 以 Shared-v2 的原始完整報告和二進位檔 SHA-256 核對。

## 演算法與來源

| 元件 | 來源及修改 |
| --- | --- |
| 角度、樹及起始係數 | [C45_INPUT.md](../strategy-round/dfthcsos/C45_INPUT.md) 所列 Kozykorpesh、goodpjw2008、youich wada 及 Apache-2.0 公開資料集。以 c45-margin.npz 為起點，[本機最佳化器](../strategy-round/dfthcsos/minimize_fixed_lcu.py) 只更改 W 和 H2_I。產物 SHA-256 為 `b15cac5e796c7ef879e21d97afcb664f647cd4a218f00b0127cf1a1de03143b3`。 |
| slot 0 | 原封使用 [hybrid-round](../hybrid-round/README.md) 的 Apache-2.0 電路，詳 [NOTICE.slot0](licenses/NOTICE.slot0)。 |
| slot 1–14 及可選的 slot 0 | [滑動快取編譯器](../../verifiers/dfthcsos/example_submission/sliding_angle_k_circuit.py)，依角度表自行合成。混合乘積恆等式參考 wahyurahmaniar。XOR 控制和滑動釋放的來源見 [NOTICE.sliding](licenses/NOTICE.sliding)。 |
| DQI | [Shared-v2](../target40-shared-v2/manifest.json) 中的 QV2 m4，Matt Liston、Syed Asad Ali 等，Apache-2.0。[重建來源](../strategy-round/dqi/README.md) 和 [授權](licenses/NOTICE.dqi-qv2)。 |
| InvSqrt | Shared-v2 中 Atakan Aldemir 的 Apache-2.0 編譯檔，[來源與雜湊](licenses/NOTICE.invsqrt)。 |

編譯器把位址分為低 3 位和 153 個高位值。先抽出低 4 位內的額外關係，再用 GF(2) 消去法把混合項配成共享輸出方向的兩個乘積。一個 CCX 寫入混合項時也產生純高、純低項，最後用線性修正抵消。slot 12 交換位址的第 2、3 位後再還原，少一個混合乘積。

高位函數在起始與終止兩套基底間逐步替換。每輪新增兩個函數、寫一次輸出，再用 HMR 與條件相位清掉兩個舊函數。跨越兩套基底的項可以分到兩端各寫一次。對較難的五個 slot，EARLY 保存本機搜尋到的前 14 個第一控制線性組合。重建時，編譯器對每個組合重新解出第二個控制並檢查是否增加維度。搜尋時固定第一控制 x，要求 x AND y 在目標基底的商空間中為零，對 y 解線性方程即可。這些參數僅適用於本版角度字。

[另一個編譯器](../../verifiers/dfthcsos/example_submission/plane_angle_k_circuit.py) 使用低 4 位與最後 13 個未使用位址，原權重下達到每趟 3,660。可用相同模組指令換成 plane_angle_k_circuit，輸入 c45-margin.npz，輸出指定新的空目錄。

## 本機排程搜尋

搜尋上限由每組控制的嘗試次數與每個 slot 的種子數限制。只有經符號驗證且 Toffoli 下降的排程才會寫回 JSON。JSON 記錄角度表 SHA-256，重建不必重跑隨機搜尋。

```sh
export PYTHONPATH=kickmix:.
work=../.qvcc-scratch/angle-schedule-search
mkdir -p "$work"
cp submission/target40-sliding/schedules/c45-3549.json "$work/schedule.json"
"$HOME/.local/bin/qvcc-run" g++ -O3 -shared -fPIC \
    submission/target40-sliding/search_controls.cpp -o "$work/search_controls.so"
"$HOME/.local/bin/qvcc-run" ../.venv/bin/python -B submission/target40-sliding/search_schedule.py \
    submission/strategy-round/dfthcsos/c45-margin.npz "$work/search_controls.so" \
    "$work/schedule.json" --early 42 --core 6 --seed 11001 --trials 1
sh submission/target40-sliding/rebuild_schedule.sh "$work/schedule.json" "$work/rebuild"
```

## 3,533 版（候選，尚未取代 submission.zip）

| 版本 | 每趟 Toffoli | 化學成本 | 預設種子 | seed 571 |
| --- | ---: | ---: | ---: | ---: |
| [c45-3541](schedules/c45-3541.json) | 3,541 | 256,295,252.07 | 32.9442 | 33.0757 |
| [c45-3533](schedules/c45-3533.json) | 3,533 | 255,991,584.71 | 32.9572 | 33.0887 |

兩版都通過官方化學驗證（78,016 shots）、969,105 次 XOR 和符號證明。3,533 版的 ZIP SHA-256 為 `3b771735178eda4462b986eb57575585075f2c76671fdd96512005ac9da448cd`。重建：

```sh
sh submission/target40-sliding/rebuild_schedule.sh \
    submission/target40-sliding/schedules/c45-3533.json ../.qvcc-scratch/sliding-3533-rebuild
```

- slot 1、5、7、11（各 253 → 251）：混合項的零化子有 58 維，從中找出 18 維子空間，使 96 對乘積就能涵蓋所有列（原本隨機取 16 維，需 97 對）。少一對乘積，也少一個跨基底的額外寫入。結果存在排程的 `pairs`。
- slot 3、4、6、8、9、13（各省 1）和 slot 10（省 2）：先用 CNOT 對低 4 位位址做線性變換，再切出低 3 位，降低修正項的秩。結果存在 `address_cnots`。

乘積搜尋用 [dump_pair_input.py](dump_pair_input.py) 輸出各 slot 的零化子，再交給 [search_pairs.cpp](search_pairs.cpp)，參數依序為輸入檔、餘維、種子、秒數、輸出檔。重建不必重跑搜尋。
