[![MIT License](https://custom-icon-badges.herokuapp.com/badge/license-MIT-8BB80A.svg?logo=law&logoColor=white)](LICENSE)
[![R](https://custom-icon-badges.herokuapp.com/badge/R-198CE7.svg?logo=R&logoColor=white)]()
[![COVIVIS](https://img.shields.io/badge/COVIVIS-v2.0.0-CCCCCC?link=https%3A%2F%2Fcovivis.soken.ac.jp%2F)](https://covivis.soken.ac.jp/)

# COVIVIS: 疫学データと下水ウイルス量の解析関数

<p align="center">
  <img src="COVIVIS_logo.png" alt="COVIVIS_logo" width="640">
</p>

[English](README_en.md) · [基本的な利用例](#基本的な利用例)

[Version 2 · COVIVIS_R_Functions_20261202.R](COVIVIS_R_functions_v2_20261210/COVIVIS_R_Functions_20261202.R) は、報告遅延を考慮した発症日の復元、線形回帰、排出プロファイルモデル（SPM）による下水中ウイルス濃度の予測と感染者数の逆推定に使うR関数集です。

## 旧バージョン

[Version 1（2025年10月6日）](./COVIVIS_R_functions_v1_20251006/) に旧版のRスクリプトとREADMEがあります。

## 前提条件

このREADMEがあるリポジトリ直下を作業ディレクトリにします。未導入のパッケージは初回にインストールしてください。

```r
# install.packages(c("dplyr", "magrittr", "nleqslv", "nloptr"))
library(dplyr)
library(magrittr)
library(nleqslv)
library(nloptr)
source("COVIVIS_R_functions_v2_20261210/COVIVIS_R_Functions_20261202.R")
```

発症日復元には `nleqslv`、日別報告数を扱う `generate_onset()` にはさらに `dplyr` と `magrittr` を使います。SPMの逆推定には `nloptr` が必要です。

## データ形式

日付順に並んだ2列の `data.frame` を用意します。1列目は `Date` 型の `date`、2列目は元の尺度の数値とし、日付の重複を避けます。

| 引数 | 2列目 | 日付 |
| --- | --- | --- |
| `reporteddata` | 非負整数の報告件数 | 報告日 |
| `sentineldata` | 週の定点当たり報告数（小数可） | 集計終了日 |
| `epidemicdata` | 非負の感染者数や発症数 | 日付または週の集計終了日 |
| `sewagedata` | 正のウイルス濃度（列名 `virus`） | 採水日 |
| `xdata`, `ydata` | 回帰に使う正の値 | 両系列の共通日 |

### 週次データと欠測週

**週次の疫学データをSPMに渡すときは、推定と順方向予測の両方で `input = "weekly"` を指定します。** 既定の `"daily"` では欠測日を補いません。下水データは採水日ごとのまま使います。

1. 各行は集計終了日を含む直近7日間の値です。終了日の間隔は7の倍数とします。
2. 観測の間で行が抜けた週や値が `NA` の週は、前後の週次値から線形補間します。最初と最後の週には観測値が必要です。
3. 終了日が21日離れていれば、間の2週を補ってから、観測週も補間週も**各週の値を7で割ります**。複数週の累計値は事前に週別に分けてください。

SPMではこの日平均を次の方法で日別の値に変換します。

| `method` | 日次への変換 |
| --- | --- |
| `"linear"` | 各週の中央付近を基準に線形補間（既定） |
| `"constant"` | 同じ日平均を7日間に配分し、週合計を維持 |
| `"linear_report"` | 集計終了日を基準に線形補間 |

2種類の線形補間では、日別の値を週ごとに再集計しても元の週合計と一致しないことがあります。

## 発症日復元とSPMの関数呼び出し図

一段下の関数は、上の親関数が内部で呼び出します。スラッシュで並べた2つの関数は、同じ関数群を呼び出します。R標準関数と外部パッケージは省略しています。

```text
generate_onset()
  └─ find_me_from_sd()

generate_onset_sentinel()
  ├─ preprocess_sentinel()
  └─ find_me_from_sd()

paramEstimBySPM() / makeObjectiveSPM()
  ├─ prepareSPM()
  │    ├─ dailyDataWeekly()
  │    │    ├─ preprocess_sentinel() 〔週次入力時〕
  │    │    └─ dayNumber()
  │    └─ cleanData()
  │         └─ dayNumber()
  └─ evaluateSPM()

virus_prediction_by_SPM()
  ├─ dailyDataWeekly()
  │    ├─ preprocess_sentinel() 〔週次入力時〕
  │    └─ dayNumber()
  └─ dayNumber()

infected_prediction_by_SPM()
  └─ 同ファイル内の他の関数は呼ばない
```

週次入力では、パラメータ推定と順方向予測のどちらも `dailyDataWeekly()` 内で `preprocess_sentinel()` を呼び、欠測週を補います。逆推定は推定済みのパラメータを引数で受け取り、下水の採水日をそのまま使います。

## 関数一覧

### 1. 報告日から発症日への復元

#### `find_me_from_sd(xmean, xsd)`

報告遅延をWeibull分布で表すとき、遅延日数の平均 `xmean` と標準偏差 `xsd` から、Weibull分布の形状（shape）と尺度（scale）を数値的に求めます。

- **戻り値**: `c(shape, scale)`
- **使用先**: `generate_onset()`、`generate_onset_sentinel()`


#### `generate_onset(reporteddata, xmu, xsd)`

日別の報告件数から、Weibull分布に従う報告遅延をモンテカルロ法で逆算し、推定発症日別件数を生成します。

- `reporteddata`: 日付と報告件数の2列からなるデータ
- `xmu`, `xsd`: 報告遅延日数の平均と標準偏差
- **戻り値**: `date` と `onset`（推定発症数）のデータフレーム


#### `preprocess_sentinel(sentineldata)`

週次データを検証し、欠測週を補います。戻り値は `start_date`, `end_date`, `reported`, `imputed` の4列です。補間した週は `imputed = TRUE` です。

#### `generate_onset_sentinel(sentineldata, xmu, xsd, output = c("daily", "weekly", "both"))`

週次報告数を前処理して7日間に均等配分し、報告遅延の平均 `xmu` と標準偏差 `xsd`（日）から発症日をシミュレートします。日別値を100倍または1,000倍して処理し、元の単位に戻します。`"daily"` は日別、`"weekly"` は週の終了日別の `date`, `onset` を返します。`"both"` は両方を `daily`, `weekly` に格納したリストを返します。

### 2. 時系列データの整形・区間推定

#### `dayNumber(d)`

日付を1970年1月1日からの日数に変換します。数値はそのまま使います。

#### `cleanData(data)`

日付と値を数値化し、非有限値を含む行を除いて日付順に並べた `day`, `value` を返します。

#### `dailyDataWeekly(data, method = "linear", input = c("daily", "weekly"))`

SPMで使用する日次変換です。上記の週次処理を行い、`day`, `value` を返します。日次入力では非有限値を除外し、重複のない2日以上の値が必要です。

#### `dailyData(data, method = "linear")`

独立した補助関数です。観測間隔の中央値が3日を超えると、2行目以降の値を直前の観測からの実日数で割ります。欠測週を補って7で割るSPMの週次処理とは異なります。

#### `calc_ts_CI(obs, pred, n_param = 3, conf_level = 0.95)`

残差のラグ1自己相関から有効標本サイズを求め、t臨界値の自由度を調整します。信頼区間と予測区間の半幅の計算には元の標本サイズを使います。観測値と予測値は同じ対数尺度で渡してください。

- `obs`, `pred`: 同じ長さの観測値と予測値
- `n_param`: 推定したパラメータ数（既定値: 3）
- `conf_level`: 信頼水準（既定値: 0.95）
- **戻り値**: `ve`, `n_eff`, `rho1`, `ci_width`, `pi_width` などを含むリスト

#### `plot_result_cipi(dataframe, ci, pi)`

対数スケールの予測値に、CIおよびPIの上下限列を付与します。

- `dataframe`: 日付と予測値の2列からなるデータ
- **戻り値**: `date`, `predicted.log`, `CI_lower`, `CI_upper`, `PI_lower`, `PI_upper`

#### `plot_result_cipi_nonlog(dataframe, ci, pi)`

対数10スケールの予測値と区間幅を、元のスケールへ変換して可視化用データを作成します。

- `dataframe`: 日付と対数10予測値の2列からなるデータ
- **戻り値**: `date`, `predicted`, `CI_lower`, `CI_upper`, `PI_lower`, `PI_upper`

#### `weekly_prediction(weeklyobserved, dailypredicted)`

日次の予測感染者数を、観測された各週次日付までの7日間で合計します。

- `weeklyobserved`: `date` 列を含む週次観測データ
- `dailypredicted`: `date`, `estimated_cases` 列を含む日次予測データ
- **戻り値**: `date`, `pred_sum` を持つデータフレーム

### 3. 回帰と決定係数

#### `Rsquared_in_lm(xdata, ydata, pa, pb)`

あらかじめ得た回帰係数 `pa`（切片）と `pb`（傾き）を用いて、日付で対応づけた `xdata` と `ydata` の対数10スケール上の残差平方和・回帰平方和・全平方和・2種類の決定係数を計算します。

- **戻り値**: `c(SSE, SSR, SST, R2_1, R2_2)`
- `R2_1 = 1 - SSE / SST`
- `R2_2 = SSR / SST`

#### `Rsquared(observeddata, predicteddata)`

観測値と予測値から、SSE、SSR、SSTおよび2種類の決定係数を計算します。入力ベクトルの長さが異なる場合、またはSSTが0の場合はエラーになります。

- **戻り値**: `c(SSE, SSR, SST, R2_1, R2_2)`

### 4. 線形回帰モデル

#### `param_estim_by_LM(xdata, ydata)`

日付で対応づけた2系列に対し、`log10(y) ~ log10(x)` の単回帰モデルを当てはめます。予測区間の計算に必要な統計量も返します。

- **戻り値**: `c(intercept, slope, t_value, n, x_mean, Sxx, residual_variance, SSE, SSR, SST, R2_1, R2_2)`

#### `epi.prediction_by_LM(xdata, pa, pb, tval, num.d, xmean, sxx, uv, rsq)`

`param_estim_by_LM()` が返す回帰パラメータと統計量を使い、`xdata` に対する対数10スケールの予測値、95%信頼区間、95%予測区間を計算します。

- **戻り値**: `date`, `xdata`, `prediction.y`, `ci.up`, `ci.lw`, `pi.up`, `pi.lw` のデータフレーム
- 注: 現在の実装では引数 `rsq` は計算に使用されません。

### 5. 排出プロファイルモデル (SPM)

#### `paramEstimBySPM(epidemicdata, sewagedata, sigma0 = 3, lambda_sigma = 0, mRange = c(-10, 30), sigmaRange = c(0.5001, 100), initial = c(m = 3, sigma = 3), input = c("daily", "weekly"), method = "linear")`

疫学データと採水日が一致する観測を使い、常用対数尺度のウイルス濃度の残差平方和（SSE）と `lambda_sigma * (sigma - sigma0)^2` の和を最小化します。`m` と `sigma` をL-BFGS-B法で最適化し、`v` は各候補に対して解析的に求めます。

- `lambda_sigma = 0` では正則化しません。正の値を指定すると、`sigma` が基準値 `sigma0` から離れるほどペナルティが増えます。
- `mRange`, `sigmaRange` は探索範囲、`initial` は初期値です。`sigma` は0.5日より大きくする必要があります。
- 戻り値はリストです。以下の値は `fit$v` のように直接参照できます。

| 要素 | 内容 |
| --- | --- |
| `v`, `a`, `m`, `sigma` | 排出ピークの高さ、`log10(v)`、ピークの時間差（日）、幅（日） |
| `SSE`, `Penalty`, `Objective`, `R2` | 残差平方和、正則化項、両者の和、正則化項を含めずに算出した決定係数 |
| `ObservedDates`, `ObservedLogV`, `PredictedLogV` | 推定に使用した採水日と、その日の観測・予測濃度（常用対数） |
| `sigma0`, `lambda_sigma`, `convergence` | 正則化の基準値と強さ、最適化の終了コード（0は正常終了） |

区間の半幅は別途 `calc_ts_CI(fit$ObservedLogV, fit$PredictedLogV)` で計算できます。観測数が推定パラメータ数を上回り、残差の自己相関を計算できる場合に使用してください。

#### `virus_prediction_by_SPM(epidemicdata, v, m, sigma, input = c("daily", "weekly"), method = "linear")`

疫学データからウイルス濃度を予測します。推定時と同じ `input` と `method` を指定します。戻り値は `date` と `pred.virus`（常用対数）です。元の尺度には `10^virus_pred$pred.virus` で戻せます。

#### `infected_prediction_by_SPM(sewagedata, est_v, est_m, est_sigma, lambda = 10^2)`

`date`, `virus` 列を持つ下水データから日別感染者数を逆推定します。常用対数尺度の感染者数の2階差分に対する `lambda` を大きくすると、推定系列が滑らかになります。これは排出曲線の幅に対する `lambda_sigma` とは別の設定です。

- `resI` — `date` と `estimated_cases` のデータフレーム。推定値には有症率 `2/3` が掛けられています。
- `resV` — 欠測を除いた採水日順の再構成濃度（元の尺度）の数値ベクトル。

#### SPMの補助関数

- `prepareSPM(epidemicdata, sewagedata, input = c("daily", "weekly"), method = "linear")` — 正の感染者数、採水日、対数濃度、日付差の行列を準備します。
- `evaluateSPM(m, sigma, data, sigma0 = 3, lambda_sigma = 0, pI = 2/3)` — `prepareSPM()` の結果を使い、指定したパラメータで予測値と目的関数値を計算します。
- `makeObjectiveSPM(epidemicdata, sewagedata, sigma0 = 3, lambda_sigma = 0, input = c("daily", "weekly"), method = "linear")` — `m` と `sigma` を受け取って目的関数値を返す関数を作成します。

## 基本的な利用例

「前提条件」を実行後、手元の週次疫学データ `epidemicdata`（`date`, `infected`）と採水日別の `sewagedata`（`date`, `virus`）を用意します。ここでは各週の合計を保つため `"constant"` を使います。日次の疫学データを使う場合は `frequency` を `"daily"` に変更します。

```r
frequency <- "weekly"
method <- "constant"

# 欠測週の確認（週次入力のみ）
if (frequency == "weekly") {
  weeks <- preprocess_sentinel(epidemicdata)
  print(subset(weeks, imputed))
}

# 排出プロファイルの推定
fit <- paramEstimBySPM(
  epidemicdata, sewagedata, input = frequency, method = method
)
stopifnot(fit$convergence == 0)

# 日別ウイルス濃度の予測（常用対数）
virus_pred <- virus_prediction_by_SPM(
  epidemicdata, v = fit$v, m = fit$m, sigma = fit$sigma,
  input = frequency, method = method
)

# 採水日の濃度から日別感染者数を逆推定
infected_fit <- infected_prediction_by_SPM(
  sewagedata, est_v = fit$v, est_m = fit$m, est_sigma = fit$sigma
)
infected_pred <- infected_fit$resI
head(infected_pred)
```

## 注意事項

発症日復元の再現には実行前に `set.seed()` を指定します。欠測期間が長い場合は `imputed` で補間範囲を確認し、補間方法によって推定結果がどの程度変わるか検討してください。`fit$R2` は推定に使用したデータへの当てはまりを示します。将来の予測精度は別の期間で評価してください。

## ライセンス

[MIT License](LICENSE)
