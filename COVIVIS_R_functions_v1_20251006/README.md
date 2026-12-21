[![MIT License](https://custom-icon-badges.herokuapp.com/badge/license-MIT-8BB80A.svg?logo=law&logoColor=white)](../LICENSE)
[![R](https://custom-icon-badges.herokuapp.com/badge/R-198CE7.svg?logo=R&logoColor=white)]()
[![COVIVIS](https://img.shields.io/badge/COVIVIS-v1-CCCCCC?link=https%3A%2F%2Fcovivis.soken.ac.jp%2F)](https://covivis.soken.ac.jp/)

# COVIVIS: 疫学データと下水ウイルス量の解析関数 ver. 1

<p align="center">
  <img src="../COVIVIS_logo.png" alt="COVIVIS_logo" width="640">
</p>

対象は同じフォルダにある [COVIVIS_R_functions_v1_20251006.R](COVIVIS_R_functions_v1_20251006.R) です。

報告日から発症日を復元し、線形回帰（LM）、指数関数モデル（EM）、排出プロファイルモデル（SPM）で疫学データと下水中ウイルス濃度の関係を解析します。[基本的な利用例](#基本的な利用例)では、下水中ウイルス濃度から採水日の発症数を推定します。

## 前提条件

作業ディレクトリを `COVIVIS_R_functions_v1_20251006` フォルダに設定します。未導入のパッケージは初回にインストールしてください。

```r
# install.packages(c("dplyr", "magrittr", "nleqslv"))
library(dplyr)
library(magrittr)
library(nleqslv)
source("COVIVIS_R_functions_v1_20251006.R")
```

これらのパッケージは発症日の復元に使います。推定済みのパラメータで `vi.prediction_by_spm()` だけを実行する場合は、標準のR環境で上記の `source()` を実行すれば利用できます。

## データ形式

入力は日付順に並べた2列の `data.frame` とし、同じ日付の重複を避けます。日付列は `Date` 型で、列名を `date` にします。

| 引数 | 2列目の内容 | 時間単位 |
| --- | --- | --- |
| `reporteddata` | 報告件数（非負整数） | 日別 |
| `sentineldata` | 定点当たり報告数（小数可） | 日別 |
| `onsetdata` | 発症数または定点当たり発症数 | 連続した日別 |
| `sewagedata` | 下水中ウイルス濃度（元の尺度） | 採水日別 |
| `xdata`, `ydata` | 回帰に使う正の数値 | 共通の日付で対応づけ |

## 関数一覧

### 1. 報告日から発症日への復元

#### `find_me_from_sd(xmean, xsd)`

報告遅延の平均と標準偏差（日）からWeibull分布の形状と尺度を数値的に求め、`c(shape, scale)` を返します。

#### `generate_onset(reporteddata, xmu, xsd)`

各報告日からWeibull乱数で生成した遅延日数を引き、発症日ごとに集計します。`xmu` は遅延の平均、`xsd` は標準偏差です。戻り値は `date` と `onset` の2列です。

#### `generate_onset_sentinel(sentineldata, xmu, xsd)`

定点当たり報告数を100倍（最小値が0.01未満なら1,000倍）して発症日を生成し、元の単位に戻します。両復元関数とも入力にある日付だけを返し、最終日の値を前日の値で置き換えます。再現には `set.seed()` を使います。

### 2. 線形回帰と決定係数

#### `param_estim_by_lm(xdata, ydata)`

共通日付の欠測のない行から `log10(y) = a + b * log10(x)` を当てはめます。戻り値は順に切片、傾き、t臨界値、標本数、対数説明変数の平均と偏差平方和、残差分散、`SSE, SSR, SST, rsq1, rsq2` の12要素です。

#### `epi.prediction_by_lm(xdata, pa, pb, tval, num.d, xmean, sxx, uv, rsq)`

推定結果の先頭7要素を `pa` から `uv` に順に渡します。対数尺度の予測値と95%信頼区間・予測区間を日付ごとに返します。`rsq` は関数内で使われません。

#### `Rsquared_in_lm(xdata, ydata, pa, pb)`

指定した切片と傾きで、共通日付の常用対数値に対する回帰の当てはまりを評価します。

#### `Rsquared(observeddata, predicteddata)`

同じ順序・長さの観測値と予測値の数値ベクトルを渡します。日付照合や対数変換は呼び出し側で行います。両評価関数の戻り値は残差平方和、回帰平方和、全平方和、`1 - SSE/SST`、`SSR/SST` の順です。最後の2値は一致しない場合があります。

### 3. 指数関数モデル（EM）

#### `iv.param_estim_by_em(onsetdata, sewagedata)`

発症前後に指数関数で減衰する排出量を仮定し、ウイルス濃度の常用対数残差平方和を最小化します。排出量の係数 `v`、発症前後の減衰率 `omega`、`gamma`、残差標準偏差 `rsd` をリストで返します。

#### `iv.prediction_by_em(onsetdata, v, omega, gamma, pr)`

日別発症数からウイルス濃度を推定し、対数尺度の `predicted.v` と区間を返します。`pr` には残差標準偏差を指定します。

#### `vi.prediction_by_em(sewagedata, v, omega, gamma, pr)`

排出量の行列を使って下水中ウイルス濃度から発症数を逆算します。出力列は次のSPMの逆推定と共通です。

### 4. 排出プロファイルモデル（SPM）

#### `vi.param_estim_by_spm(sewagedata, onsetdata)`

発症からの日数を `x` とし、排出量を `v * exp(-(x - m)^2 / (2 * sigma^2))` で表します。発症数の常用対数残差平方和をL-BFGS-B法で最小化し、排出曲線を描画します。

| 戻り値（リスト） | 内容 |
| --- | --- |
| `v`, `m`, `sigma` | ピークの高さ、発症からピークまでの日数、曲線の幅（日） |
| `rsd` | 残差平方和を有効な採水日数から3を引いた値で割り、平方根を取った値 |
| `SSE`, `SSR`, `SST`, `rsq1`, `rsq2` | 観測・推定発症数がともに0.1/7以上の日について、常用対数尺度で計算した評価値 |

発症系列の期間内に有効な採水日が4日以上必要です。初期値には最大濃度をその日の発症数で割った値を使うため、最大濃度の日が一意で、その日の発症数が正であることを確認してください。

#### `vi.prediction_by_spm(sewagedata, v, m, sigma, pr)`

推定した3パラメータと `pr = fit$rsd` を渡します。採水期間を日別に展開し、濃度が欠測の日に対応する行と列を排出行列から除いて連立方程式を解きます。結果は濃度が得られた採水日ごとに1行です。

| 出力列 | 内容 |
| --- | --- |
| `date` | 採水日 |
| `sewage` | ウイルス濃度の常用対数 |
| `prediction.y` | 推定発症数の常用対数 |
| `ci.lw`, `ci.up` | 信頼区間の下限・上限（対数尺度） |
| `pi.lw`, `pi.up` | 予測区間の下限・上限（対数尺度） |

採水日数を `n` とすると、実装上の区間の半幅はそれぞれ `1.96 * pr / sqrt(n)` と `1.96 * pr * sqrt(1 + 1/n)` です。

## 基本的な利用例

「前提条件」の手順で関数を読み込み、手元のデータから次の2つのデータフレームを用意します。

- `onsetdata` は日別の発症数（`date`, `onset`）です。報告数から復元する場合は `generate_onset()` または `generate_onset_sentinel()` の戻り値を使います。
- `sewagedata` は発症数の集計期間内に採水した下水のウイルス濃度（`date`, `sewage`）です。濃度は対数変換せずに渡します。

```r
# 排出プロファイルのパラメータを推定
fit <- vi.param_estim_by_spm(sewagedata, onsetdata)

# 採水日の発症数を推定し、常用対数から元の尺度に戻す
pred <- vi.prediction_by_spm(sewagedata, fit$v, fit$m, fit$sigma, pr = fit$rsd)
result <- data.frame(date = pred$date, onset = 10^pred$prediction.y)
head(result)
```

`result$onset` の単位は入力した発症数と同じです。定点当たりの発症数を使った場合、推定値も定点当たりの値になります。

## 注意事項

- 週別の採水データを使っても、採水のない日の発症数は出力されません。
- 連立方程式が解けない場合は `NA` が返ります。推定時の目的関数では非正値を小さな正数に置き換えますが、予測時は解を直接対数変換するため、負値は `NaN`、ゼロは `-Inf` になります。

## ライセンス

[MIT License](../LICENSE)
