# 2D Ising Model and Block Bootstrap Analysis

このノートでは、2 次元イジング模型のモンテカルロ測定を題材に、ブロックブートストラップで統計誤差を見積もる。データの作り方は BlockJackknife の教材（[tutorials/README.md](https://github.com/akio-tomiya/BlockJackknife.jl/blob/main/tutorials/README.md)）と同じなので、イジング模型、自己相関、誤差の伝播、ジャックナイフの説明はそちらに譲り、ここではブートストラップに固有のことを扱う。

```bash
julia --project=. tutorials/ising2d_bootstrap.jl
julia --project=. tutorials/make_tutorial_artifacts.jl
```

1 行目は解析の結果を表示し、2 行目は表示を [results/ising2d_output.txt](results/ising2d_output.txt) に保存して、図のデータを results/ に書く。図は `python tutorials/plot_tutorial_figures.py` で描く。

## 1. データ

熱浴法で $L = 16$、$\beta = 0.44$ の配位を作り、熱化の 500 スイープの後、20 万スイープを 5 スイープごとに測って 40000 個の測定値を得る。測るのは 1 スピンあたりのエネルギー $e$ と磁化 $m$ で、乱数の種は BlockJackknife の教材と同じ 20260515 である。積分自己相関時間は、測定の間隔を単位として $|m|$ で 11.1、$e$ で 5.7 になる。

## 2. ブートストラップ

$N$ 個の測定値 $x_1, \dots, x_N$ から、重複を許して $N$ 個を無作為に選び直すと、偽のデータの組が 1 つできる。これを $B$ 回繰り返し、各組で量 $\theta$ を計算した値を $\theta^*_1, \dots, \theta^*_B$ とする。ブートストラップの誤差は、その標準偏差

$$
\delta\theta = \sqrt{\frac{1}{B-1}\sum_{i=1}^{B}\left(\theta^*_i - \bar\theta^*\right)^2},
\qquad
\bar\theta^* = \frac{1}{B}\sum_{i=1}^{B}\theta^*_i
$$

である。$B$ は `nboot` で決める。中心値は、ジャックナイフと同じく全データで計算した $\theta$ を使い、レプリカの平均 $\bar\theta^*$ は使わない。

```julia
bs_meanerror(energies; nboot=2000, rng=Xoshiro(1))
```

`rng` に種を決めた乱数生成器を渡すと、同じ結果が再現できる。渡さなければ `Random.default_rng()` を使うので、実行のたびに誤差の値が少し変わる。その揺らぎの大きさは相対で $1/\sqrt{2B}$ 程度で、$B = 2000$ なら 1.6% である。

## 3. ブロックブートストラップ

1 点ずつ選び直すと、隣り合う測定値の相関が切れる。自己相関のあるデータでは、誤差がおよそ $\sqrt{2\tau_\mathrm{int}}$ 倍だけ小さく出る。出力の「Ordinary bootstrap」の欄で、$\langle|m|\rangle$ の誤差は 0.00098 だが、ブロックをかけると 0.0046 になる。

そこで、長さ $b$ の連続した区間（ブロック）を単位として選び直す。ブロックの中では元の相関が残るので、$b \gg \tau_\mathrm{int}$ なら誤差は正しい値に近づく。`block` を与えたときに最初の $N \bmod b$ 個を捨てる決まりは BlockJackknife と同じである。$b = 223$ では 83 個を捨てるので、中心値が普通のブートストラップのものとわずかに違う。

```julia
bs_meanerror(abs_magnetizations; block=223, nboot=2000, rng=Xoshiro(1))
bs_meanerror(abs_magnetizations, "binder"; block=223)
bs_meanerror(abs_magnetizations, energies; block=223) do m, e
    -256 * (mean(m .* e) - mean(m) * mean(e))
end
```

ブロックの取り方は `method` で選ぶ。

| `method` | 名前 | ブロックの取り方 |
| --- | --- | --- |
| `:mbb`（既定） | moving block（Künsch 1989） | 長さ $b$ のブロックを、どの位置からでも取る |
| `:nbb` | non-overlapping block（Carlstein 1986） | $N/b$ 個に切ったブロックから取る。ブロックジャックナイフが抜くブロックと同じ |
| `:sb` | stationary（Politis–Romano 1994） | 長さを平均 $b$ の幾何分布で決め、終わりから頭へ回り込んで取る |

出力の「<|m|> with the three block methods」の欄では、3 つの方法で $\langle|m|\rangle$ の誤差が 0.0044〜0.0045 と、ほぼ同じになっている。既定を moving block にしたのは、同じ $b$ で比べたとき、重ならないブロックより誤差の推定のばらつきが小さいからである（Lahiri 1999）。`:nbb` で平均の誤差を求めると、ブロックの数を $k$ として、分散の期待値（乱数の引き方についての平均）がブロックジャックナイフの分散の $(k-1)/k$ 倍になる。ブロックが少ないと、ブートストラップの誤差はジャックナイフより小さく出る。

## 4. ブロックの大きさの選び方

ブロックの大きさは、ジャックナイフと同じ手順で決める。`bs_tau_int` で積分自己相関時間を測り、その 20 倍程度を目安にして、`bs_block_scan` で誤差が頭打ちになることを確かめる。出力の「Block scan」の欄では、$\langle|m|\rangle$ の誤差は $b = 1$ の 0.00094 から増え、$b = 200$ 以上で 0.0045〜0.0048 に落ち着く。

[results/ising_block_scan.pdf](../results/ising_block_scan.pdf) は、6 つの量について、ブロックジャックナイフと 3 通りのブロックブートストラップの誤差を、誤差の伝播（Γ 法、Sokal の窓の係数 $c = 20$）の誤差で割ったものである。`:mbb` と `:nbb` は、ブロックが 200 までならジャックナイフとの差が 5% 以内で、ほぼ重なる。`:sb` は別の曲線になり、ブロックが 2〜10 ではジャックナイフより 4〜23% 大きく、800 では 9〜14% 小さい。小さいブロックで大きく出るのは、時間差 $t$ の自己共分散にかかる重みが、`:mbb` の $1-t/b$ より `:sb` の $(1-1/b)^t$ のほうがゆっくり減るためである。ブロックが 400 と 800 のところでは、ジャックナイフ、`:mbb`、`:nbb` は $c = 20$ の Γ 法と 9% 以内で合い、`:sb` はそれより 16% 小さい値から 2% 大きい値の間にある。普通に使う $c = 6$ の Γ 法と比べると、6 つの量の全てで、これら 3 つの誤差のほうが 2〜29% 大きい。比べ方と数値は [docs/src/checks.md](../docs/src/checks.md) と [results/ising_summary.md](../results/ising_summary.md) にある。

![block scan](../results/ising_block_scan.png)

## 5. レプリカの分布と信頼区間

ジャックナイフのレプリカは中心値の近くに縮んで並ぶので、その分布はそのままでは量の分布にならない。ブートストラップのレプリカの分布は、量そのものの分布の見積もりになる。`bs_confint` は、レプリカの分位点から区間を作る。

```julia
rep = bs_replicas(magnetizations, "binder"; block=223, nboot=2000, rng=Xoshiro(2))
bs_error(rep.replicas)          # 標準偏差
bs_confint(rep.replicas)        # 68.27% の区間 (lower, upper)
```

![histogram and replicas](figures/ising2d_hist_and_replicas.png)

(a) は `bs_hist` で作った $|m|$ のヒストグラムで、誤差棒はブロックブートストラップのものである。(b) は Binder 比 $U = \langle m^4\rangle/\langle m^2\rangle^2$ の 2000 個のレプリカの分布で、黒い縦線が中心値、灰色の破線が 68.27% の区間、青い破線は同じ平均と標準偏差の正規分布である。ここでは分布がほぼ正規分布なので、区間の半分の幅（0.0076）は誤差（標準偏差 0.0078）とほぼ等しい。分布が非対称になる量では、区間の上下の幅が異なり、それが誤差の非対称さの見積もりになる。

## 6. 例

- [examples/effective_mass.jl](../examples/effective_mass.jl)：相関関数 `C[config, t]` から有効質量を求め、誤差、共分散行列、区間を出す。
- [examples/histogram_errorbars.jl](../examples/histogram_errorbars.jl)：配位ごとの固有値のヒストグラムに誤差棒を付けて Plots.jl で描く。
