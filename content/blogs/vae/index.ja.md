+++
title = "変分オートエンコーダ（VAE）"
date = 2026-09-29
draft = false
summary = "オートエンコーダから VAE へ：直感的な理解、再パラメータ化トリック、損失関数と ELBO の導出。"
tags = ["Machine Learning", "Image Generation"]
+++

## オートエンコーダ（Autoencoder） {#autoencoder}

オートエンコーダ（Autoencoder, AE）は教師なしの表現学習手法である。ラベルを必要とせず、入力データそのものを教師信号として用いることで、データから自律的に特徴を抽出する。

全体の流れは次のとおりである。入力 $x$ を Encoder に通して潜在変数 $z$ を得て、Decoder でそこから $\hat{x}$ を再構成する：

$$
x \xrightarrow{\ \text{Encoder}\ } z \xrightarrow{\ \text{Decoder}\ } \hat{x},
\qquad
\hat{x} = \mathrm{Dec}\big(\mathrm{Enc}(x)\big).
$$

学習の目的は、再構成結果をできるだけ入力に近づけることである：

$$
\mathcal{L}_{\mathrm{AE}} = \lVert x - \hat{x} \rVert_2^2 .
$$

### 学習した Encoder と Decoder は何に使えるのか？ {#usage}

サーベイ [[2]](#ref-2) を参照。

最もよく知られているのは Decoder の使い方で、画像生成に利用できる。潜在変数 $z$ をサンプリングし、Decoder で画像に復元すればよい。

一方 Encoder は、画像の表現（特徴抽出器）として、分類や圧縮などの下流タスクに利用できる。

## VAE の直感的な理解 {#vae-intuition}

![VAE の学習の流れ：左は直接サンプリング、右は再パラメータ化](vae-training.png "VAE の学習の流れ <a href='#ref-4'>[4]</a>。左：$\mathcal{N}(\mu(X), \Sigma(X))$ から直接 $z$ をサンプリングしており、この部分は逆伝播できない。右：<a href='#reparameterization'>再パラメータ化トリック</a>を使うと、ランダム性は $\epsilon$ から来るため、経路全体を逆伝播できる。図中の $X$、$\Sigma(X)$、$f(z)$ はそれぞれ本文の $x$、$\operatorname{diag}(\sigma^2)$、$\hat{x}$ に対応する。")
{#fig-vae}

**AE との本質的な違い。** AE の問題は、Encoder が各入力を潜在空間上の 1 つの**点**に写すことにある。これらの点は潜在空間にまばらに散らばっており、点と点の間の領域を Decoder は一度も見たことがない。そのため生成タスクで潜在空間からランダムに $z$ をサンプリングして Decoder に入れても、たいていは崩れた画像しか得られない。VAE [[1]](#ref-1) では Encoder に**分布**を出力させ、各入力を潜在空間上の領域に対応させる。これにより、意味のあるサンプリングができる空間が広がる。

**VAE の確率的な見方。** VAE では、各構成要素を確率分布として捉える：

| 構成要素 | 記法 |
| --- | --- |
| Encoder（近似事後分布） | $q_\phi(z \mid x)$ |
| Decoder（尤度） | $p_\theta(x \mid z)$ |
| 潜在変数の事前分布 | $p(z)$ |
| データ分布 | $p(x)$ |

損失関数は 2 つの項からなる（導出は[後述](#vae-loss)）：

$$
\mathcal{L}_{\mathrm{VAE}} = \mathcal{L}_{\mathrm{rec}} + \mathcal{L}_{\mathrm{KL}} .
$$

**Encoder の出力を標準正規分布に近づける。** 潜在変数を $z \in \mathbb{R}^d$ とする。各画像 $x$ に対して、Encoder は対角ガウス分布のパラメータ、すなわち平均 $\mu \in \mathbb{R}^d$ と分散 $\sigma^2 \in \mathbb{R}^d$ を出力する：

$$
q_\phi(z \mid x) = \mathcal{N}\big(\mu,\ \operatorname{diag}(\sigma^2)\big).
$$

実装上、ネットワークが出力するのは通常 $\sigma^2$ ではなく $\log \sigma^2$ である。こうすると出力は任意の実数を取ることができ、分散を正に保つための追加の制約が要らず、数値的にも安定する。

しかし再構成損失だけだと、再構成をより正確にするために Encoder は $\sigma$ を $0$ に押し込もうとし、普通の AE に退化してしまう。そこで VAE は、$q_\phi(z \mid x)$ を標準正規分布に近づけることを追加で要求する：

$$
q_\phi(z \mid x) \to \mathcal{N}(0, I_d).
$$

なぜ $\mu$ まで $0$ に近づけるのか。すべての $q_\phi(z \mid x)$ を $\mathcal{N}(0, I_d)$ に近づけると、次の良い性質が得られるからである [[3]](#ref-3)：

$$
\begin{aligned}
p(z) &= \int q_\phi(z \mid x)\, p(x)\, \mathrm{d}x \\
&\approx \int \mathcal{N}(0, I_d)\, p(x)\, \mathrm{d}x = \mathcal{N}(0, I_d).
\end{aligned}
$$

こうすれば生成時には、標準正規分布から潜在変数をサンプリングして Decoder に入れるだけで画像を生成できる。もちろん $q_\phi(z \mid x)$ が本当に $\mathcal{N}(0, I_d)$ と等しくなることはない。そうなれば $z$ は $x$ についての情報を一切持たなくなるからである。VAE は、再構成損失とこの制約との間でバランスを取っている。

### 再パラメータ化トリック（Reparameterization Trick） {#reparameterization}

Encoder が分布のパラメータを出力した後、$\mathcal{N}\big(\mu, \operatorname{diag}(\sigma^2)\big)$ から潜在変数 $z$ をサンプリングする必要がある。しかしサンプリング自体は微分できないため、勾配はそこを通って Encoder まで逆伝播できない。

再パラメータ化トリックでは、サンプリングを次のように書き換える：

$$
z = \mu + \sigma \odot \epsilon, \qquad \epsilon \sim \mathcal{N}(0, I_d),
$$

ここで $\odot$ は要素ごとの積を表す（[上図](#fig-vae)の右半分に対応）。ランダム性はすべてパラメータに依存しない $\epsilon$ に移され、$z$ は $\mu$ と $\sigma$ について微分可能になる。このトリックは非常に重要で、サンプリングを逆伝播可能な演算に変えてくれる。

## VAE の損失関数の導出 {#vae-loss}

生成モデルでは、通常は最尤推定でモデルのパラメータを学習する。サンプル $x_1, x_2, \dots, x_n$ が与えられたとき、$\prod_{i=1}^{n} p_\theta(x_i)$ をできるだけ大きくしたい。これは負の対数尤度を最小化することと等価である：

$$
\theta^* = \arg\min_\theta \; -\sum_{i=1}^{n} \log p_\theta(x_i).
$$

1 つのサンプル $x$ について、$q_\phi(z \mid x)$ を導入し、Jensen の不等式 $\log \mathbb{E}[Y] \ge \mathbb{E}[\log Y]$ を用いる：

$$
\begin{aligned}
-\log p_\theta(x)
&= -\log \int p(z)\, p_\theta(x \mid z)\, \mathrm{d}z \\
&= -\log \int q_\phi(z \mid x)\, \frac{p(z)\, p_\theta(x \mid z)}{q_\phi(z \mid x)}\, \mathrm{d}z \\
&= -\log \mathbb{E}_{z \sim q_\phi(z \mid x)}\!\left[\frac{p(z)\, p_\theta(x \mid z)}{q_\phi(z \mid x)}\right] \\
&\le -\mathbb{E}_{z \sim q_\phi(z \mid x)}\!\left[\log \frac{p(z)\, p_\theta(x \mid z)}{q_\phi(z \mid x)}\right] \\
&= -\mathbb{E}_{z \sim q_\phi(z \mid x)}\big[\log p_\theta(x \mid z)\big] \\
&\quad + \mathrm{KL}\big(q_\phi(z \mid x) \,\|\, p(z)\big).
\end{aligned}
$$

右辺のこの上界がまさに VAE の損失であり、$\theta$ と $\phi$ について同時に最適化する：

$$
\begin{aligned}
\mathcal{L}_{\mathrm{VAE}}
&= \underbrace{-\mathbb{E}_{z \sim q_\phi(z \mid x)}\big[\log p_\theta(x \mid z)\big]}_{\mathcal{L}_{\mathrm{rec}}} \\
&\quad + \underbrace{\mathrm{KL}\big(q_\phi(z \mid x) \,\|\, p(z)\big)}_{\mathcal{L}_{\mathrm{KL}}} .
\end{aligned}
$$

**再構成項 $\mathcal{L}_{\mathrm{rec}}$。** $x$ を Encoder に入れて得た $z$ から、Decoder が $x$ を復元できる確率の大きさを測る。期待値は、再パラメータ化トリックで $z$ を 1 つサンプリングして近似する。実装では MSE がよく使われる。$p_\theta(x \mid z)$ を分散固定のガウス分布と仮定すると、$-\log p_\theta(x \mid z)$ は定数項と係数を除いて $\lVert x - \hat{x} \rVert_2^2$ に等しくなるからである。

**KL 項 $\mathcal{L}_{\mathrm{KL}}$。** $q_\phi(z \mid x)$ が対角ガウス分布で、事前分布が $p(z) = \mathcal{N}(0, I_d)$ のとき、KL ダイバージェンスは閉形式で書ける：

$$
\mathcal{L}_{\mathrm{KL}} = \frac{1}{2} \sum_{j=1}^{d} \left( \mu_j^2 + \sigma_j^2 - \log \sigma_j^2 - 1 \right).
$$

### ELBO {#elbo}

上で導いた上界の符号を反転させたものが証拠下界（Evidence Lower Bound, ELBO）であり、$\mathcal{L}_{\mathrm{VAE}} = -\mathrm{ELBO}$ となる。ELBO は $\log p_\theta(x)$ の下界だが、両者の差は何だろうか。答えは、近似事後分布と真の事後分布の間の KL ダイバージェンスである：

$$
\log p_\theta(x) - \mathrm{ELBO} = \mathrm{KL}\big(q_\phi(z \mid x) \,\|\, p_\theta(z \mid x)\big) \ge 0.
$$

したがって ELBO の最大化は 2 つのことを同時に行っている。データの対数尤度 $\log p_\theta(x)$ を高めることと、Encoder の $q_\phi(z \mid x)$ を真の事後分布 $p_\theta(z \mid x)$ に近づけることである。

この近似の考え方は、その後の多くの研究にも影響を与えている。直接計算するのが難しい分布に対して新たな分布を導入し、積分を期待値の形に書き換えるという発想である。

## 参考文献 {#references}

1. <span id="ref-1"></span>Diederik P. Kingma, Max Welling. *Auto-Encoding Variational Bayes*. ICLR 2014. [arXiv](https://arxiv.org/abs/1312.6114)
2. <span id="ref-2"></span>Dor Bank, Noam Koenigstein, Raja Giryes. *Autoencoders*. arXiv:2003.05991, 2020. [arXiv](https://arxiv.org/abs/2003.05991)
3. <span id="ref-3"></span>蘇剣林. *变分自编码器（一）：原来是这么一回事*（変分オートエンコーダ（一）：実はこういうことだった）. 科学空間, 2018. [リンク](https://spaces.ac.cn/archives/5253)（中国語）
4. <span id="ref-4"></span>Carl Doersch. *Tutorial on Variational Autoencoders*. arXiv:1606.05908, 2016. [arXiv](https://arxiv.org/abs/1606.05908)
