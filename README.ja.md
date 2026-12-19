<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/src/assets/logo-dark.svg">
    <img alt="BlockBoots" src="docs/src/assets/logo.svg" width="460">
  </picture>
</p>

[![CI](https://github.com/akio-tomiya/BlockBoots.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/akio-tomiya/BlockBoots.jl/actions/workflows/CI.yml)

**Author**: A. Tomiya

[English](README.md)

BlockBoots は、マルコフ連鎖モンテカルロや格子 QCD の測定のように自己相関のある時系列の誤差を、ブロックブートストラップで見積もる Julia のパッケージです。使い方は [BlockJackknife.jl](https://github.com/akio-tomiya/BlockJackknife.jl) にそろえてあります。`jk_` で始まる関数にはそれぞれ `bs_` で始まる関数が対応し、引数、キーワード、定義済みのキー、戻り値の形が同じです。接頭辞を替えるだけで、ジャックナイフとブートストラップを行き来できます。

依存するのは標準ライブラリの `Random` と `Statistics` だけです。メモリはデータ数 N に比例します。平均のレプリカは累積和から作るので、長い時系列でも速く計算できます。

## インストール

まだ General に登録していないので、GitHub から入れます。

```julia
pkg> add https://github.com/akio-tomiya/BlockBoots.jl
```

## 使い方

```julia
using BlockBoots
using Random
using Statistics

data = randn(10_000)
A = 3 .+ data .+ 0.1 .* randn(10_000)   # 同じ配位で測った 2 つの系列
B = 2 .+ data .+ 0.1 .* randn(10_000)

bs_meanerror(data)                                  # 平均とブートストラップ誤差
bs_meanerror(data; block=50)                        # ブロックブートストラップ
bs_meanerror(data, x -> var(x, corrected=false))    # 非線形な量
bs_meanerror(data, "binder"; block=50)              # 定義済みのキー
bs_meanerror(A, B; block=50) do a, b                # 相関のある複数の系列
    mean(a) / mean(b)
end

bs_meanerror(data; block=50, nboot=4000, rng=Xoshiro(1))  # 結果を再現したいとき
```

どの関数も `(中心値, 誤差)` を返します。中心値は全データでの値で、誤差はブートストラップのレプリカの標準偏差です。

## ブートストラップのキーワード

リサンプルする関数は、`block` のほかに次のキーワードを取ります。

| キーワード | 既定値 | 意味 |
| --- | --- | --- |
| `nboot` | `1000` | レプリカの数 |
| `rng` | `Random.default_rng()` | 乱数生成器。`Xoshiro(1)` のように種を決めたものを渡すと、同じ結果になる |
| `method` | `:mbb` | ブロックの取り方（下を見よ） |

`block = b` のとき、BlockJackknife と同じく最初の `N % b` 個を捨て、残りと同じ長さの系列をレプリカごとに作ります。ブロックの取り方は 3 通りです。

- `:mbb`（既定）：moving block bootstrap（Künsch 1989）。長さ `b` のブロックを、どの位置からでも取ります。
- `:nbb`：重ならないブロック（Carlstein 1986）。ブロックはブロックジャックナイフが 1 つずつ抜くものと同じです。平均の誤差では、ブロックの数を `k` として、ブートストラップの分散の期待値（乱数の引き方についての平均）がブロックジャックナイフの分散の `(k - 1) / k` 倍になります。
- `:sb`：stationary bootstrap（Politis–Romano 1994）。ブロックの長さを平均 `b` の幾何分布で決め、データの終わりから頭へ回り込んで取ります。

`block = nothing`（または `1`）なら、3 つとも普通のブートストラップです。既定を moving block にしたのは、同じブロックの長さで比べると、重ならないブロックより誤差の推定のばらつきが小さく、stationary bootstrap より平均二乗誤差が小さいためです（Lahiri 1999）。

ブートストラップの誤差そのものにも、乱数によるゆらぎがあります。大きさは相対で `1 / sqrt(2 nboot)` 程度です（`nboot = 2000` で 1.6%）。

## 関数の対応

| BlockBoots | BlockJackknife | |
| --- | --- | --- |
| `bs_meanerror` | `jk_meanerror` | 中心値と誤差 |
| `bs_block_meanerror` | `jk_block_meanerror` | ブロックの大きさを位置引数で渡す形 |
| `bs_replicas` | `jk_replicas` | 中心値とレプリカ |
| `bs_error`、`bs_cov` | `jk_error`、`jk_cov` | レプリカから誤差と共分散 |
| `bs_meancov` | `jk_meancov` | 中心値と共分散 |
| `bs_confint` | なし | レプリカのパーセンタイル区間 |
| `bs_hist`、`bs_histogram`、`bs_block_hist`、`bs_block_histogram` | `jk_hist` など | 誤差棒つきのヒストグラム |
| `bs_autocorr`、`bs_tau_int` | `jk_autocorr`、`jk_tau_int` | 自己相関関数と積分自己相関時間（中身は同じ） |
| `bs_block_scan` | `jk_block_scan` | ブロックの大きさを変えたときの誤差 |
| `bs_index`、`bs_index_set`、`bs_block_index`、`bs_block_index_set` | `jk_index` など | リサンプルした添字の組 |
| `bs_help` | `jk_help` | 短いヘルプ |

`bs_error` は `nboot` を `B` として `1 / (B - 1)` で割り、`jk_error` は `(n - 1) / n` を掛けます。`bs_block_*` の関数はブロックの大きさを位置引数で受け取り、キーワード `block` を一緒に渡すとエラーになります。`bs_block_scan` の既定のブロックの大きさは、`jk_block_scan` のように全ての大きさを並べず、対数の間隔（1、2、3、6、10、18、…、`N ÷ 10`）にしています。ブートストラップの推定 1 回に `nboot` 回の計算がかかるためです。定義済みのキーは `"mean"`/`"average"`、`"sus"`/`"susceptibility"`（`var(x, corrected=false)`）、`"binder"`/`"bin"`（`mean(x .^ 4) / mean(x .^ 2)^2`）です。

## ブロックジャックナイフと誤差の伝播による検算

`checks/ising_compare.jl` は、BlockJackknife の教材と同じ 2 次元イジングのデータ（熱浴法、L = 16、β = 0.44、測定 40000 回）を作ります。そのうえで、エネルギー、`<|m|>`、磁化率、比熱、Binder 比、2 つの系列から作る `d<|m|>/dβ` について、ブロックジャックナイフ、3 通りのブロックブートストラップ、積分自己相関時間を入れた誤差の伝播（Γ 法）の誤差を比べます。結果は `results/` にあります。

## 教材、例、ドキュメント

- [`tutorials/README.md`](tutorials/README.md) は 2 次元イジング模型を題材にした日本語の教材です。普通のブートストラップとブロックブートストラップ、3 通りのブロックの取り方、ブロックの大きさの選び方、レプリカの分布と信頼区間を扱います。`julia --project=. tutorials/ising2d_bootstrap.jl` で走ります。
- [`examples/effective_mass.jl`](examples/effective_mass.jl)：相関関数 `C[config, t]` から有効質量を求め、誤差、共分散、区間を出します。
- [`examples/histogram_errorbars.jl`](examples/histogram_errorbars.jl)：ブロックブートストラップの誤差棒つきのヒストグラムを Plots.jl で描きます。
- `docs/` は Documenter のサイトで、`julia --project=docs docs/make.jl` で作ります。

## ライセンス

MIT
