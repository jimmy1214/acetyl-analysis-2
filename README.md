# OS-induced Differential Acetylation Analysis
R 語言生物資訊分析作業｜Control vs. Oscillatory Shear Stress (OS)

## 研究目的
利用質譜定量資料探討 OS 處理是否改變蛋白質的 lysine acetylation 訊號。延續課堂的差異表現分析流程，但由於本資料為連續強度而非 RNA-seq read counts，採用 limma 進行線性模型與差異分析。

## 專案內容
- `analysis.R` — 完整 R 分析程式（依先前課堂作業流程整理）
- `data/` — 原始 Excel 工作簿（Acetyl (K)Sites、OS＿UP、OS_Down）
- `figures/` — 原先提交的七張分析圖（未修改）

## 執行方式
下載或 clone 本儲存庫，在 RStudio 將工作目錄設為儲存庫根目錄，再開啟 `analysis.R` 並執行整份程式。亦可在根目錄執行：

```sh
Rscript analysis.R
```

需要 R、readxl、limma、gplots（缺少套件時程式會嘗試安裝）。程式將讀取 data 內的 Excel，將重新生成的 PNG、CSV、RData 與 sessionInfo 存到 `Acetylation_results/`，保留原始圖片不變。

## 分析方法
1. 使用第一個工作表的四個原始 Intensity 欄位（第 51–54 欄），依 Con-5、OS-5、Con-6、OS-6 排列，避免末尾重複命名欄位。
2. 將 0 視為缺失值，不進行填補，轉換為 log2 intensity。
3. 比較各樣本的偵測位點數；統計分析篩選 localization probability ≥ 0.75 且四個樣本都有定量訊號的位點。
4. 以 limma 建立線性模型（暫定第 5、6 組為配對實驗，請依實際設計確認程式中的 paired 設定），以 OS − Con 為對比，使用 BH 校正、FDR 0.05，並設定 1.5 倍變化門檻。另以 TREAT 檢定超過指定變化幅度。
5. 繪製品質控制與差異分析圖，以及 MBD3 K68 個別定量圖。

## 原始分析結果

### 1. Detected Acetylation Sites
各樣本偵測到的乙醯化位點數：21、13、21、16；不能單憑偵測數判定乙醯化程度。
![Detected sites](figures/fig1.png)

### 2. Distribution of Acetylation Intensity
六個通過篩選位點的 log2 intensity 分布。
![Boxplot](figures/fig2.png)

### 3. MDS Plot
觀察整體定量訊號的樣本相似性。
![MDS](figures/fig3.png)

### 4. MD Plot
比較平均訊號強度與 log2 fold change。
![MD](figures/fig4.png)

### 5. Volcano Plot
比較 log2 fold change 與校正後 P-value；原圖中沒有位點通過 FDR 0.05。
![Volcano](figures/fig5.png)

### 6. Heatmap
以每個位點的 row Z-score 呈現相對高低及階層式分群。
![Heatmap](figures/fig6.png)

### 7. MBD3 K68 Acetylation
兩次 OS 實驗分別較配對對照組下降約 36.2% 和 37.7%，幾何平均 Fold Change 約 0.631（log2FC −0.665），但未達 FDR 0.05。
![MBD3](figures/fig7.png)

## 結果與研究限制
原始工作簿共有 35 個位點，其中 7 個在四個樣本中均有訊號，且 6 個通過定位機率門檻。此分析僅具探索性；尚需增加獨立生物複本，確認配對設計、樣本強度校正與總蛋白含量。乙醯化訊號下降不等同於乙醯化修飾比例下降，也不能推論因果機制。

原始圖為先前執行分析時產生的圖片。此次整理程式保留同一分析策略，將圖與結果寫入指定輸出資料夾，並調整部分圖的範圍與標題；重新執行時的圖面可能略有不同。整理後的版本尚未在 R 環境重新執行驗證。
