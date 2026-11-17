# Clustering Framework 使用說明

## 1. 輸入資料

準備一個 CSV 檔，每列代表一位受試者，至少包含：

| 欄位 | 說明 |
|---|---|
| `f.eid` | 唯一受試者 ID，不可重複 |
| `phenotype` | `1`＝case，`0`＝control |
| 其他欄位 | 用於特徵篩選及分群的數值型特徵 |

特徵應已完成補值，不應含有 `NA`。建議將 CSV 放入解壓縮後的 `input/` 資料夾。

## 2. 執行流程

以 R 或 RStudio 開啟，將工作目錄設為解壓縮後的資料夾：

```r
setwd("ClusteringFramework_Portable所在位置")
source("run_stage.R")

run_stage(
  input_file = "input/Disease.csv",
  stage = "all"
)
```

如需指定平行運算核心數，可加入 `n_cores`：

```r
run_stage(
  input_file = "input/Disease.csv",
  stage = "all",
  n_cores = 20
)
```

若未設定 `n_cores`，預設使用電腦偵測到的邏輯核心數減 2，並至少保留 1 核心。例如偵測到 40 核時，預設使用 38 核。並非每一個分析步驟都能平行化，因此部分步驟仍可能只使用單核心。

結果會自動放在：

```text
results/Disease_日期時間_PID/
```

若要分兩次執行：

```r
run_dir <- run_stage(
  input_file = "input/Disease.csv",
  stage = "part1"
)

run_stage(
  stage = "part2",
  run_dir = run_dir
)
```

重新開啟 R 後，只要再次 `source("run_stage.R")`，並指定原本的 `run_dir`，即可繼續 part2。

### 2.1 檢查及安裝缺少的 R 套件

每次呼叫 `run_stage()` 時，程式都會先檢查所有必要套件。此項檢查會在讀取輸入資料、建立結果資料夾及正式執行流程之前完成。

若套件齊全，畫面會顯示 `R package check: OK`。若有缺少，流程會停止並列出缺少的套件及可直接執行的安裝指令；完成安裝後，再次執行原本的 `run_stage()` 即可。

也可以在第一次分析前自行執行：

```r
required_packages <- c(
  "data.table", "glmnet", "xgboost", "doParallel", "foreach",
  "mclust", "cluster", "parallelDist", "fastcluster",
  "ggplot2", "clusterCrit"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  install.packages(missing_packages)
}
```

`Cairo`為選用套件；未安裝時，程式會改用 R 內建的 PNG 裝置。

## 3. 後續 GWAS 與 PRS 會使用的重點檔案

檔名中的 `<prefix>`來自輸入 CSV 檔名，`N`為最後選出的特徵數，`cX`為case subgroup。

| 檔案 | 用途 |
|---|---|
| `<prefix>_final_N_features.csv` | 全體受試者的 ID、phenotype及最終代表特徵 |
| `<prefix>_final_N_features_cases_normalized.csv` | 標準化後的case特徵；用於群組描述及雷達圖 |
| `..._case_clusters.csv` | case ID與cluster編號；建立subgroup phenotype及PRS stacking時使用 |
| `..._cX_plus_ctrl_ids.txt` | subgroup case加control的FID/IID；可作為PLINK `--keep`前置檔 |
| `..._cX_plus_ctrl_pheno12.txt` | `1`＝control、`2`＝case；用於PLINK 1.9及PRS train/test前置處理 |
| `..._cX_plus_ctrl_pheno01.txt` | `0`＝control、`1`＝case；用於PLINK2或製作SAIGE phenotype/covariate檔 |
| `run_info.rds` | 紀錄輸入檔及run directory；重新開R後繼續part2使用 |
| `run_status.txt` | 顯示本次stage為RUNNING、COMPLETED或FAILED |

若自動評分的Scheme A與Scheme B得到不同結果，資料夾中會保留兩組分群及GWAS檔案，決定使用哪一組前不要刪除。

### 3.1 其餘輸出檔案

| 檔案類型 | 意義 |
|---|---|
| `bootstrap_indices_*.RData` | stratified bootstrap抽樣索引 |
| `lasso_*`、`elnet_*`、`xgboost_*` | 各特徵篩選方法的bootstrap結果、係數或importance |
| `selected_features_*.csv` | 各方法選出的特徵清單 |
| `<prefix>_features_*_selected.csv` | 各方法篩選後的完整資料集 |
| `svd_*_consistency_results.csv` | K-means、HClust、GMM在不同K下的一致性結果 |
| `fc_detailed_metrics.csv` | Feature-selection與clustering組合的詳細指標 |
| `fc_rankings_*.csv` | balanced、conservative及exploratory排序結果 |
| `*_representatives.csv` | 每個feature cluster選出的代表特徵 |
| `*_cluster_assignments.csv` | 所有特徵所屬的feature cluster |
| `patient_clustering_*_table.csv` | silhouette、CH及DB指標表 |
| `patient_clustering_silhouette.png` | 不同方法與K的silhouette圖 |
| `patient_clustering_results.RData` | 病人分群的完整R結果物件 |
| `run_dir.txt` | 本次結果資料夾的完整路徑 |
