# 量子電路競賽 40 分計畫

2026-12-28 17:00 重新整理。上一版備份在 `../.qvcc-scratch/plan-2026-12-28-before.md`。

- **目標**：40 分，內部目標 40.5，保留抽樣波動空間。最終分數以排行榜為準。
- **採用原則**：驗證通過、分數提高、授權可用，三項都成立就採用，不必等到 40 分。
- **授權原則**：未授權的檔案一律不用。Apache-2.0 的檔案可以用，但要逐步換成自己的實作。
- **期限**（UTC 23:59）：1/13 截止報名與組隊，1/20 截止提交。

## 1. 現在可以用的版本

| 組合 | 本機估分 | 可否上傳 |
| --- | ---: | --- |
| **[target40-clean](submission/target40-clean/README.md)**：公開 InvSqrt + QV2 m4 + 自有 loader（slot 0 用公開檔） | **31.843–31.970** | 可以。全部是自有或 Apache-2.0 |
| 同上，slot 0 也用自有 loader | 31.727–31.853 | 可以。15 個 loader 都由自己的編譯器產生 |
| [target40](submission/target40/README.md)，提交編號 60601969 | 31.637–31.763 | 已提交，保留作回退 |
| [optimized-m15](submission/target40-round2/README.md)：M15 + exp-f229 | 33.613 | **不可以**，f229 沒有授權 |
| [qv2-f229-checked](submission/target40/qv2-f229-checked/manifest.json)：QV2 + exp-f229 | 33.151–33.284 | **不可以**，原因相同 |

M15 已從可用版本移除，因為它沒有完整原始碼。換成可重建的 QV2 m4 後，估分由 32.286 降到 31.843（預設種子），但兩個種子都有完整驗證。
C45 候選（`P/c45`）的 loader 與 f229 完全相同，也不可上傳。

## 2. 授權：哪些要換掉

改名、重排或重新編碼別人的電路，仍然是衍生作品，授權義務不會消失。要擺脫授權，必須從規格獨立重寫。
依比賽規則，提交本身就要以 Apache-2.0 釋出，得獎者還要保證有權授權，並交出可重現的原始碼。
所以 Apache-2.0 的元件不妨礙參賽，代價是保留 NOTICE 和署名。

| 元件 | 目前來源 | 授權 | 處理方式 |
| --- | --- | --- | --- |
| 化學 loader slot 1–14 | 自有編譯器 | 自有；混合乘積恆等式註明 wahyurahmaniar | 繼續改進（P1） |
| 化學 loader slot 0 | Borrun | Apache-2.0 | P1 達到 243 Toffoli 以下就換掉；現在換掉會少 0.12 分 |
| 化學角度表 | Kozykorpesh，權重由我們重擬合 | Apache-2.0 | 改用自己的分解（P2） |
| DQI M15 | maoxin123 等人 | Apache-2.0，只有編譯後檔案，產生器缺模組 | **已停用**。只把 304.6B 當比較基準 |
| DQI QV2 m4 | Matt Liston、Syed Asad Ali | Apache-2.0，可重建 | 目前採用，也是 P3 的起點 |
| InvSqrt | Atakan Aldemir | Apache-2.0，編譯後檔案 | 自有版本成本 259,318，是公開版的 4.4 倍，排在最後（P4） |
| exp-f229 loader | Acceleratorer | **無授權** | 不用。只把 3,415 這個數字當比較基準 |

三題全部換成自有版本（自有 InvSqrt、自有 DQI 16.07T、自有 10-bit 分解的化學 2.136B）只有約 2.7 分。
因此先保留 Apache-2.0 元件，等自有版本追上再逐一替換。

**獨立重寫的規則**

1. 只依據論文、官方驗證器、自己的程式碼和 Apache-2.0 來源。用到 Apache-2.0 來源的做法就註明出處。
2. 寫 loader 的人和代理不開啟 `P/repo/experiments/` 的程式碼、README 或電路，也不拿 f229 的輸出當搜尋起點。
3. 不使用 `syed-gen` 的原始碼。用了就成為衍生作品，必須保留 NOTICE 並把 Syed Asad Ali 列為第一順位原作者。
4. 每個候選都附來源表、SHA-256 和重建指令。

## 3. 今天的結果

| 工作 | 結果 | 結論 |
| --- | --- | --- |
| 自有 loader 低位基底變換 | 每趟 4,413 → **4,348**，成本 286.93M；搭配公開 slot 0 為 4,266、**283.82M** | 兩個版本的官方驗證和 969,105 次 XOR 都通過，已封裝 |
| 位址分割 | 低位取 3、4、5 個位元的全部組合都試過，粗估成本沒有比現行分割低 | 停止 |
| 公開 loader 混搭 | 184 個公開電路中，8 個下載失敗；slot 1–14 沒有一個合規 | 停止 |
| M15 預設種子 | 304.627B，102,400 shots，0 錯誤 | 已停用，不再補跑 seed 571 |
| QV2 m4 雙種子 | 313.74B–317.51B | 目前採用 |
| DQI 工作位峰值 | M15 為 60，QV2 m4 為 49；只回收無條件重設的位元，峰值沒有下降 | 需要改演算法，刪閘沒有用 |
| 化學分解 C=28 | 每列組數 B 從 110 逐步減到 63，誤差見 P2 | 都還沒低於 20 mHa |
| InvSqrt quadratic 原型 | 128 qubits，光 CCX 和 CSWAP 就要 471,040 | 停止此版本 |

低位基底變換的做法：低位址的 15 個單項式可以用 CNOT 任意重組，不花 Toffoli。程式窮舉 2¹⁵ 種組合的秩，貪婪選出低秩基底，
再精確求最佳配對。實作在 [paired_anf_angle_k_circuit.py](verifiers/dfthcsos/example_submission/paired_anf_angle_k_circuit.py) 的 `--low-basis`；不加這個選項時，輸出與舊版逐位元組相同。

## 4. 離 40 分還有多遠

    S = ((2076774.23 / I) × (24439.46 / D) × (3355.5996 / C))^(1/3)

I 是 InvSqrt 成本，D 以十億為單位，C 以百萬為單位。以預設種子計，從 31.843 到 40，三項成本的乘積要降 49.6%。

| 里程碑 | I | D | C | 估分 |
| --- | ---: | ---: | ---: | ---: |
| 目前 | 58,536 | 317.5 | 283.8 | 31.84 |
| loader 每趟 3,900 | 58,536 | 317.5 | 269.9 | 32.38 |
| loader 每趟 3,415 | 58,536 | 317.5 | 251.5 | 33.15 |
| 自製 DQI 追上 M15 | 58,536 | 304.6 | 251.5 | 33.61 |
| 加上 (16,63,28) 分解，loader 按列數等比例 | 58,536 | 304.6 | 198.9 | 36.35 |
| 三題都突破 | 49,000 | 240.7 | 215 | 40.65 |

只做 loader 到不了 40。最大的單項機會是新的化學分解，但目前還沒有可行解。33.6 之後的數字都是目標，不是預測。

## 5. 接下來的順序

四個子代理已於 12/28 開始平行實作，各自只寫自己的目錄：

| 工作 | 工作目錄（../.qvcc-scratch/ 下） | 新模組 |
| --- | --- | --- |
| P1 loader | own-loader | verifiers/dfthcsos/example_submission/shared_product_angle_k_circuit.py |
| P2 分解 | own-factorization | 視結果而定 |
| P3 DQI | own-dqi | 由 QV2 m4 原始碼修改 |
| P4 InvSqrt | own-invsqrt | verifiers/invsqrt/own_compact_circuit.py |

### P0　先用乾淨版本

- [x] 封裝 target40-clean，ZIP 內 18 個檔案的雜湊都已核對。
- [ ] 由你決定是否上傳。
- [x] M15 換成 QV2 m4，重新封裝並核對雜湊。

### P1　自有化學 loader

每個 slot 有 80 個 Toffoli 用在快取單項式，其餘約 190–245 個用在混合乘積。每個乘積目前只寫到一個輸出，浪費最多。

- [ ] 改成「兩個線性式的乘積寫入 scratch，再用 CNOT 扇出到多個輸出」，最後以量測和 CZ 修正清除。
      這個做法是從 Apache-2.0 的公開 slot 0 分析得到的，要註明出處。
- [ ] 把混合項寫成 76 × 15 × w 的 GF(2) 張量，搜尋項數較少的分解。先做 slot 1、5、7、11：它們混合乘積最多（各 240），現有的配對又完全省不到。
- [ ] 每次改動都跑官方驗證和 XOR。目標依序為 3,900、3,650、3,415。
      3,650 來自自由度計數（80 個快取加混合乘積共 3,652），只是現有架構的參考值，不是證明過的下限。
- **停止條件**：張量搜尋在 slot 1 上不能把 240 降到 200 以下，就把時間轉給 P2。

### P2　自有化學分解

同時解決授權和最大的成本項。以下是形狀 (R, B, C) = (16, B, 28) 的二體誤差，門檻 20 mHa，尚未量化成 7-bit：

| B | 110 | 100 | 90 | 80 | 72 | 67 | 63 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 誤差（mHa） | 26.7 | 25.5 | 25.5 | 26.8 | 29.3 | 32.5 | 34.7 |

B=110 跑了 12,000 步，B=63 跑了 16,000 步，其餘是裁減後再跑 4,000 步的值。以現有 loader 的效率估算，B=72 約 269M，比目前便宜；B=80 約 296M，已經比目前貴。所以 B 要在 72 左右或更小。

- [ ] 試 C=32 和 C=36，B 取 63 與 72，每組相同時間預算。C=32、B=63 的估計成本只比 C=28 多約 2.5%。
- [ ] 這次的起點由 C45 因子重新分組而來，仍算 Apache-2.0 衍生。找到可行形狀後，改從 FCIDUMP 積分獨立初始化重做一次，才算自有。
- [ ] 連續解低於約 15 mHa 才做 7-bit 量化，因為量化還會增加誤差。
- [ ] 量化時利用旋轉向量的正負號自由度，挑選讓 loader 秩較低的角度字。
- **停止條件**：C=32 和 C=36 的連續解都高於 20 mHa，就暫停 R=16，改試 (18,63,25)。

### P3　DQI

成本是 R × Q² × T，Q 的影響最大，但輸入就要 840 qubits。要達到 240.7B，在 850、870、900 qubits 時，R × T 分別要比 M15 少 11.4%、15.5%、21.0%。

- [ ] 以可重建的 QV2 m4 為起點，標出 49 個工作位在哪個階段達到峰值。
- [ ] 針對峰值階段試分段重算，先用短測排除還原和相位錯誤，再跑雙種子全驗。
- [ ] 做出低於 304.6B 的可重建版本，補回停用 M15 損失的分數。

### P4　InvSqrt

- [ ] 要達到 49,000，36 qubits 下的平均等效 Toffoli 需從 1,626 降到 1,361。
- [ ] 每個新設計先算成本下界，超過 58,535 就不做全驗。先測 x=957，公開版在這一點已用掉 99.87% 的容許誤差。

## 6. 重建與驗證

遵循 ../AGENTS.md：所有建置與驗證經 `qvcc-run`，InvSqrt、DQI 最多兩個 workers，大型中間檔放 scratch。路徑以 data/ 為起點，P 代表 `../.qvcc-scratch/portfolio336`。

```sh
export PYTHONPATH=kickmix:. OPENBLAS_NUM_THREADS=1
OUT=../.qvcc-scratch/own-loader/rebuild
run() { "$HOME/.local/bin/qvcc-run" ../.venv/bin/python -B -m "$@"; }
run verifiers.dfthcsos.example_submission.paired_anf_angle_k_circuit \
  submission/strategy-round/dfthcsos/c45-margin.npz "$OUT" \
  --brot 7 --batch-size 5 --low-bits 4 --compress-outputs --low-basis
run verifiers.dfthcsos.verify "$OUT"
run verifiers.dfthcsos.validate_angle_xor "$OUT"
run verifiers.dqi.verify_submission_dqi submission/strategy-round/dqi/qv2-m4/build/dqi.kmb --max-workers 2
run verifiers.invsqrt.verify_submission_invsqrt submission/strategy-round/invsqrt/public/invsqrt.kmb --max-workers 2 --batch-size 4088
```

分析腳本在 `../.qvcc-scratch/own-loader/`。交付時附三題驗證紀錄、來源表、ZIP 雜湊和重建指令。
