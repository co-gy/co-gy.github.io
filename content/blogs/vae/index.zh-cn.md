+++
title = "VAE 变分自编码器"
date = 2026-09-29
draft = false
summary = "从自编码器到 VAE：直觉理解、重参数化技巧，以及损失函数与 ELBO 的推导。"
tags = ["Machine Learning", "Image Generation"]
+++

## 自编码器（Autoencoder） {#autoencoder}

自编码器（Autoencoder, AE）是一种无监督的表示学习方法：它不需要标签，而是把输入数据本身当作监督信号，从而自主地从数据中提取特征。

整体流程是：输入 $x$ 经过 Encoder 得到隐变量 $z$，再经过 Decoder 重建出 $\hat{x}$：

$$
x \xrightarrow{\ \text{Encoder}\ } z \xrightarrow{\ \text{Decoder}\ } \hat{x},
\qquad
\hat{x} = \mathrm{Dec}\big(\mathrm{Enc}(x)\big).
$$

训练目标是让重建结果尽可能接近输入：

$$
\mathcal{L}_{\mathrm{AE}} = \lVert x - \hat{x} \rVert_2^2 .
$$

### 训练得到的 Encoder 和 Decoder 有什么用？ {#usage}

参见综述 [[2]](#ref-2)。

最广为人知的是 Decoder：它可以用于图像生成，即采样一个隐变量 $z$，再用 Decoder 把它还原成图像。

Encoder 则可以作为图像的表示（特征提取器），用于分类、压缩等下游任务。

## VAE 的直觉理解 {#vae-intuition}

![VAE 训练流程示意图：左为直接采样，右为重参数化](vae-training.png "VAE 的训练流程 <a href='#ref-4'>[4]</a>。左：直接从 $\mathcal{N}(\mu(X), \Sigma(X))$ 采样 $z$，这一步无法反向传播。右：使用<a href='#reparameterization'>重参数化技巧</a>后，随机性来自 $\epsilon$，整条路径都可以反向传播。图中的 $X$、$\Sigma(X)$、$f(z)$ 分别对应正文的 $x$、$\operatorname{diag}(\sigma^2)$、$\hat{x}$。")
{#fig-vae}

**与 AE 的核心区别。** AE 的问题在于，Encoder 把每个输入映射成隐空间中的一个**点**。这些点在隐空间中零散分布，点与点之间的区域 Decoder 从未见过。因此在生成任务中，如果在隐空间中随机采样一个 $z$ 送进 Decoder，得到的往往是混乱的图像。VAE [[1]](#ref-1) 改为让 Encoder 输出一个**分布**，使每个输入对应隐空间中的一片区域，从而扩大了可以有效采样的空间。

**VAE 的概率视角。** 在 VAE 中，各个组件都被看作概率分布：

| 组件 | 记号 |
| --- | --- |
| Encoder（近似后验） | $q_\phi(z \mid x)$ |
| Decoder（似然） | $p_\theta(x \mid z)$ |
| 隐变量的先验 | $p(z)$ |
| 数据分布 | $p(x)$ |

损失函数由两项组成（推导见[下文](#vae-loss)）：

$$
\mathcal{L}_{\mathrm{VAE}} = \mathcal{L}_{\mathrm{rec}} + \mathcal{L}_{\mathrm{KL}} .
$$

**让 Encoder 的输出向标准正态分布看齐。** 设隐变量 $z \in \mathbb{R}^d$。对于每张图像 $x$，Encoder 输出一个对角高斯分布的参数：均值 $\mu \in \mathbb{R}^d$ 和方差 $\sigma^2 \in \mathbb{R}^d$，即

$$
q_\phi(z \mid x) = \mathcal{N}\big(\mu,\ \operatorname{diag}(\sigma^2)\big).
$$

实际实现中，网络输出的通常不是 $\sigma^2$，而是 $\log \sigma^2$。这样输出可以取任意实数，不需要额外约束方差为正，数值上也更稳定。

但如果只有重建损失，为了让重建更准确，Encoder 会倾向于把 $\sigma$ 压到 $0$，这样就退化成了普通的 AE。因此 VAE 额外要求 $q_\phi(z \mid x)$ 向标准正态分布靠拢：

$$
q_\phi(z \mid x) \to \mathcal{N}(0, I_d).
$$

为什么连 $\mu$ 也要趋近于 $0$ 呢？因为如果所有的 $q_\phi(z \mid x)$ 都向 $\mathcal{N}(0, I_d)$ 看齐，就有一个很好的性质 [[3]](#ref-3)：

$$
\begin{aligned}
p(z) &= \int q_\phi(z \mid x)\, p(x)\, \mathrm{d}x \\
&\approx \int \mathcal{N}(0, I_d)\, p(x)\, \mathrm{d}x = \mathcal{N}(0, I_d).
\end{aligned}
$$

这样在生成时，只需要从标准正态分布中采样一个隐变量，送进 Decoder 就能生成图像。当然，$q_\phi(z \mid x)$ 不可能真的等于 $\mathcal{N}(0, I_d)$，否则 $z$ 就不再携带任何关于 $x$ 的信息。VAE 正是在重建损失和这一约束之间取得平衡。

### 重参数化技巧（Reparameterization Trick） {#reparameterization}

Encoder 输出分布参数之后，需要从 $\mathcal{N}\big(\mu, \operatorname{diag}(\sigma^2)\big)$ 中采样得到隐变量 $z$。但采样操作本身不可导，梯度无法经过它反向传播到 Encoder。

重参数化技巧把采样改写为

$$
z = \mu + \sigma \odot \epsilon, \qquad \epsilon \sim \mathcal{N}(0, I_d),
$$

其中 $\odot$ 表示逐元素相乘（对应[上图](#fig-vae)右半部分）。随机性全部转移到了与参数无关的 $\epsilon$ 上，$z$ 对 $\mu$ 和 $\sigma$ 是可导的。这个技巧非常关键：它把采样变成了一个可以反向传播的操作。

## VAE 损失函数的推导 {#vae-loss}

生成模型通常用极大似然估计来学习模型参数。给定样本 $x_1, x_2, \dots, x_n$，我们希望 $\prod_{i=1}^{n} p_\theta(x_i)$ 尽可能大，等价于最小化负对数似然：

$$
\theta^* = \arg\min_\theta \; -\sum_{i=1}^{n} \log p_\theta(x_i).
$$

对单个样本 $x$，引入 $q_\phi(z \mid x)$ 并利用 Jensen 不等式 $\log \mathbb{E}[Y] \ge \mathbb{E}[\log Y]$：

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

右边这个上界就是 VAE 的损失，对 $\theta$ 和 $\phi$ 联合优化：

$$
\begin{aligned}
\mathcal{L}_{\mathrm{VAE}}
&= \underbrace{-\mathbb{E}_{z \sim q_\phi(z \mid x)}\big[\log p_\theta(x \mid z)\big]}_{\mathcal{L}_{\mathrm{rec}}} \\
&\quad + \underbrace{\mathrm{KL}\big(q_\phi(z \mid x) \,\|\, p(z)\big)}_{\mathcal{L}_{\mathrm{KL}}} .
\end{aligned}
$$

**重建项 $\mathcal{L}_{\mathrm{rec}}$。** 它衡量的是：把 $x$ 输入 Encoder 得到 $z$，再用 Decoder 还原出 $x$ 的概率有多大。期望通过重参数化采样一个 $z$ 来近似。实际实现中常用 MSE：若假设 $p_\theta(x \mid z)$ 是方差固定的高斯分布，那么 $-\log p_\theta(x \mid z)$ 在相差常数和系数的意义下就等于 $\lVert x - \hat{x} \rVert_2^2$。

**KL 项 $\mathcal{L}_{\mathrm{KL}}$。** 当 $q_\phi(z \mid x)$ 是对角高斯、先验 $p(z) = \mathcal{N}(0, I_d)$ 时，KL 散度有闭式解：

$$
\mathcal{L}_{\mathrm{KL}} = \frac{1}{2} \sum_{j=1}^{d} \left( \mu_j^2 + \sigma_j^2 - \log \sigma_j^2 - 1 \right).
$$

### ELBO {#elbo}

上面推导出的上界取负，就是证据下界（Evidence Lower Bound, ELBO），即 $\mathcal{L}_{\mathrm{VAE}} = -\mathrm{ELBO}$。ELBO 是 $\log p_\theta(x)$ 的下界，那二者之间差的是什么呢？答案是近似后验与真实后验之间的 KL 散度：

$$
\log p_\theta(x) - \mathrm{ELBO} = \mathrm{KL}\big(q_\phi(z \mid x) \,\|\, p_\theta(z \mid x)\big) \ge 0.
$$

因此最大化 ELBO 同时在做两件事：提高数据的对数似然 $\log p_\theta(x)$，以及让 Encoder 给出的 $q_\phi(z \mid x)$ 逼近真实后验 $p_\theta(z \mid x)$。

其实这种逼近的思想也启发了很多后续研究：对于难以直接计算的分布，引入一个新的分布，把积分改写成期望的形式。

## 参考 {#references}

1. <span id="ref-1"></span>Diederik P. Kingma, Max Welling. *Auto-Encoding Variational Bayes*. ICLR 2014. [arXiv](https://arxiv.org/abs/1312.6114)
2. <span id="ref-2"></span>Dor Bank, Noam Koenigstein, Raja Giryes. *Autoencoders*. arXiv:2003.05991, 2020. [arXiv](https://arxiv.org/abs/2003.05991)
3. <span id="ref-3"></span>苏剑林. *变分自编码器（一）：原来是这么一回事*. 科学空间, 2018. [链接](https://spaces.ac.cn/archives/5253)
4. <span id="ref-4"></span>Carl Doersch. *Tutorial on Variational Autoencoders*. arXiv:1606.05908, 2016. [arXiv](https://arxiv.org/abs/1606.05908)
