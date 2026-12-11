+++
title = "Variational Autoencoders (VAE)"
date = 2026-09-29
draft = false
summary = "From autoencoders to VAEs: the intuition, the reparameterization trick, and a derivation of the loss and the ELBO."
tags = ["Machine Learning", "Image Generation"]
+++

## Autoencoders {#autoencoder}

An autoencoder (AE) is an unsupervised representation learning method: it needs no labels and instead uses the input data itself as the supervision signal, learning to extract features from the data on its own.

The pipeline is as follows: the input $x$ goes through the Encoder to produce a latent variable $z$, and the Decoder then reconstructs $\hat{x}$ from it:

$$
x \xrightarrow{\ \text{Encoder}\ } z \xrightarrow{\ \text{Decoder}\ } \hat{x},
\qquad
\hat{x} = \mathrm{Dec}\big(\mathrm{Enc}(x)\big).
$$

The training objective is to make the reconstruction as close to the input as possible:

$$
\mathcal{L}_{\mathrm{AE}} = \lVert x - \hat{x} \rVert_2^2 .
$$

### What are the trained Encoder and Decoder good for? {#usage}

See the survey [[2]](#ref-2).

The best-known use is the Decoder: it can be used for image generation, by sampling a latent variable $z$ and decoding it back into an image.

The Encoder, in turn, serves as an image representation (a feature extractor) for downstream tasks such as classification and compression.

## Intuition Behind the VAE {#vae-intuition}

![VAE training pipeline: direct sampling on the left, reparameterization on the right](vae-training.png "The VAE training pipeline <a href='#ref-4'>[4]</a>. Left: $z$ is sampled directly from $\mathcal{N}(\mu(X), \Sigma(X))$, a step we cannot backpropagate through. Right: with the <a href='#reparameterization'>reparameterization trick</a>, the randomness comes from $\epsilon$ and the whole path is differentiable. In the figure, $X$, $\Sigma(X)$, and $f(z)$ correspond to $x$, $\operatorname{diag}(\sigma^2)$, and $\hat{x}$ in the text.")
{#fig-vae}

**The key difference from an AE.** The problem with an AE is that its Encoder maps each input to a single **point** in latent space. These points are scattered, and the Decoder has never seen the regions between them. So in generation, if we sample a random $z$ from the latent space and feed it to the Decoder, the result is usually a garbled image. The VAE [[1]](#ref-1) instead lets the Encoder output a **distribution**, so that each input corresponds to a region of latent space. This enlarges the part of the space we can meaningfully sample from.

**The probabilistic view of the VAE.** In a VAE, every component is treated as a probability distribution:

| Component | Notation |
| --- | --- |
| Encoder (approximate posterior) | $q_\phi(z \mid x)$ |
| Decoder (likelihood) | $p_\theta(x \mid z)$ |
| Prior over latents | $p(z)$ |
| Data distribution | $p(x)$ |

The loss consists of two terms (derived [below](#vae-loss)):

$$
\mathcal{L}_{\mathrm{VAE}} = \mathcal{L}_{\mathrm{rec}} + \mathcal{L}_{\mathrm{KL}} .
$$

**Pulling the Encoder's output toward the standard normal.** Let the latent variable be $z \in \mathbb{R}^d$. For each image $x$, the Encoder outputs the parameters of a diagonal Gaussian: a mean $\mu \in \mathbb{R}^d$ and a variance $\sigma^2 \in \mathbb{R}^d$, i.e.

$$
q_\phi(z \mid x) = \mathcal{N}\big(\mu,\ \operatorname{diag}(\sigma^2)\big).
$$

In practice the network usually outputs $\log \sigma^2$ rather than $\sigma^2$. The output can then be any real number, with no extra constraint needed to keep the variance positive, and it is also more numerically stable.

But with only a reconstruction loss, the Encoder tends to push $\sigma$ toward $0$ to make reconstruction more accurate, and the model degenerates into a plain AE. The VAE therefore additionally requires $q_\phi(z \mid x)$ to stay close to the standard normal:

$$
q_\phi(z \mid x) \to \mathcal{N}(0, I_d).
$$

Why should $\mu$ also go to $0$? Because if every $q_\phi(z \mid x)$ is pulled toward $\mathcal{N}(0, I_d)$, we get a nice property [[3]](#ref-3):

$$
\begin{aligned}
p(z) &= \int q_\phi(z \mid x)\, p(x)\, \mathrm{d}x \\
&\approx \int \mathcal{N}(0, I_d)\, p(x)\, \mathrm{d}x = \mathcal{N}(0, I_d).
\end{aligned}
$$

So at generation time, we only need to sample a latent variable from the standard normal and feed it to the Decoder to generate an image. Of course, $q_\phi(z \mid x)$ cannot actually equal $\mathcal{N}(0, I_d)$, or $z$ would carry no information about $x$ at all. The VAE strikes a balance between the reconstruction loss and this constraint.

### The Reparameterization Trick {#reparameterization}

Once the Encoder outputs the distribution parameters, we need to sample the latent variable $z$ from $\mathcal{N}\big(\mu, \operatorname{diag}(\sigma^2)\big)$. But sampling itself is not differentiable, so gradients cannot flow through it back to the Encoder.

The reparameterization trick rewrites the sampling as

$$
z = \mu + \sigma \odot \epsilon, \qquad \epsilon \sim \mathcal{N}(0, I_d),
$$

where $\odot$ denotes element-wise multiplication (see the right half of the [figure above](#fig-vae)). All of the randomness is moved into $\epsilon$, which does not depend on any parameters, and $z$ is differentiable with respect to $\mu$ and $\sigma$. This trick is crucial: it turns sampling into an operation we can backpropagate through.

## Deriving the VAE Loss {#vae-loss}

Generative models are usually trained by maximum likelihood estimation. Given samples $x_1, x_2, \dots, x_n$, we want $\prod_{i=1}^{n} p_\theta(x_i)$ to be as large as possible, which is equivalent to minimizing the negative log-likelihood:

$$
\theta^* = \arg\min_\theta \; -\sum_{i=1}^{n} \log p_\theta(x_i).
$$

For a single sample $x$, we introduce $q_\phi(z \mid x)$ and apply Jensen's inequality $\log \mathbb{E}[Y] \ge \mathbb{E}[\log Y]$:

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

This upper bound on the right is exactly the VAE loss, optimized jointly over $\theta$ and $\phi$:

$$
\begin{aligned}
\mathcal{L}_{\mathrm{VAE}}
&= \underbrace{-\mathbb{E}_{z \sim q_\phi(z \mid x)}\big[\log p_\theta(x \mid z)\big]}_{\mathcal{L}_{\mathrm{rec}}} \\
&\quad + \underbrace{\mathrm{KL}\big(q_\phi(z \mid x) \,\|\, p(z)\big)}_{\mathcal{L}_{\mathrm{KL}}} .
\end{aligned}
$$

**The reconstruction term $\mathcal{L}_{\mathrm{rec}}$.** It measures how likely the Decoder is to recover $x$ from the $z$ obtained by feeding $x$ into the Encoder. The expectation is approximated by drawing a single $z$ with the reparameterization trick. In practice, MSE is commonly used: if $p_\theta(x \mid z)$ is assumed to be a Gaussian with fixed variance, then $-\log p_\theta(x \mid z)$ equals $\lVert x - \hat{x} \rVert_2^2$ up to an additive constant and a scaling factor.

**The KL term $\mathcal{L}_{\mathrm{KL}}$.** When $q_\phi(z \mid x)$ is a diagonal Gaussian and the prior is $p(z) = \mathcal{N}(0, I_d)$, the KL divergence has a closed form:

$$
\mathcal{L}_{\mathrm{KL}} = \frac{1}{2} \sum_{j=1}^{d} \left( \mu_j^2 + \sigma_j^2 - \log \sigma_j^2 - 1 \right).
$$

### ELBO {#elbo}

The negative of the upper bound derived above is the evidence lower bound (ELBO), i.e. $\mathcal{L}_{\mathrm{VAE}} = -\mathrm{ELBO}$. The ELBO is a lower bound on $\log p_\theta(x)$, so what is the gap between them? It is the KL divergence between the approximate posterior and the true posterior:

$$
\log p_\theta(x) - \mathrm{ELBO} = \mathrm{KL}\big(q_\phi(z \mid x) \,\|\, p_\theta(z \mid x)\big) \ge 0.
$$

Maximizing the ELBO therefore does two things at once: it raises the data log-likelihood $\log p_\theta(x)$, and it makes the Encoder's $q_\phi(z \mid x)$ approach the true posterior $p_\theta(z \mid x)$.

This idea of approximation has also inspired a great deal of later work: when a distribution is hard to compute directly, introduce a new distribution and rewrite the integral as an expectation.

## References {#references}

1. <span id="ref-1"></span>Diederik P. Kingma, Max Welling. *Auto-Encoding Variational Bayes*. ICLR 2014. [arXiv](https://arxiv.org/abs/1312.6114)
2. <span id="ref-2"></span>Dor Bank, Noam Koenigstein, Raja Giryes. *Autoencoders*. arXiv:2003.05991, 2020. [arXiv](https://arxiv.org/abs/2003.05991)
3. <span id="ref-3"></span>Jianlin Su. *变分自编码器（一）：原来是这么一回事* (Variational Autoencoders (1): So That's What It Is). Scientific Spaces, 2018. [Link](https://spaces.ac.cn/archives/5253) (in Chinese)
4. <span id="ref-4"></span>Carl Doersch. *Tutorial on Variational Autoencoders*. arXiv:1606.05908, 2016. [arXiv](https://arxiv.org/abs/1606.05908)
