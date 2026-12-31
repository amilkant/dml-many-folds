# Analytical predictions for the simulation study

The dashed lines in Figure 1 come from Theorem 1. The dashed lines in Figure 2 and the predicted changes in Table I come from Theorem 5. The first-order predictions use population moments. The second-order predictions also use the bandwidth constants chosen on a separate pilot. We do not fit a line to the Monte Carlo outcomes.

[Check the formulas with Python](../tools/check_predictions.py) · [MATLAB calculations](../src/s6_results.m) · [Figure code](../src/s6_figures.m) · [Fixed seeds](seeds.md)

Within each design, the simulated samples are independent across replications. We reuse a sample for all values of $K$ within a design. Since observations are i.i.d., we form equal-sized folds by partitioning the original draw order into consecutive groups. Each observation receives predictions computed on the other groups. We do not average over repeated partitions.

## Centering and coverage in Figure 1

Write the cross-fitted score as $b_i-a_i\theta$. DML1 averages the $K$ ratios of within-fold sums of $b_i$ and $a_i$. DML2 uses the ratio of full-sample sums. For $j=1,2$, the simulation computes

$$
\widehat{\mathrm{se}}_j =
\frac{\sqrt{\sum_i(b_i-a_i\hat\theta^{(j)})^2}}{|\sum_i a_i|}.
$$

Each interval uses its own final estimate inside every score. The column `common1` instead centers the interval at DML1 and uses the DML2 standard error. Coverage is a percentage. At $n=3000$ and $K=30$, the two DML1 conventions give 86.50% and 86.05% for LATE.

For a scalar parameter, let $m=\psi^b-\theta_0\psi^a$ and evaluate both functions at the population nuisance functions. Write

$
G=E[\psi^a],\qquad \Lambda=-\frac{E[\psi^a m]}{G^2},\qquad \Sigma=\frac{E[m^2]}{G^2}.
$

Theorem 1 gives a limiting mean of $c\Lambda$ for DML1 when $K_n/\sqrt n\to c$. For a given $n$ and $K$, we substitute $K/\sqrt n$ for $c$. Both approximations have variance $\Sigma$ on the scale of the figures.

$
\sqrt n(\hat\theta^{(1)}-\theta_0)\ \approx\ \mathcal N\left(\frac{K}{\sqrt n}\Lambda,\Sigma\right),\qquad
\sqrt n(\hat\theta^{(2)}-\theta_0)\ \approx\ \mathcal N(0,\Sigma).
$

The mean and median of each normal approximation coincide. The upper panels compare the predicted center with the simulated median. A finite-sample ratio estimator need not have a finite mean. The prediction concerns the location of its approximating distribution.

To obtain the lower panels, divide the scaled error by $\sqrt{\Sigma}$. For DML1 the approximation is then standard normal with a location shift $t$. The probability that it lies between $-z$ and $z$ gives the predicted coverage in percent.

$$
100\left[\Phi(z-t)-\Phi(-z-t)\right],\qquad
z=\Phi^{-1}(0.975),\quad t=\frac{K\Lambda}{\sqrt{n\Sigma}}.
$$

Here $\Phi$ is the standard normal distribution function. The simulated intervals use the sample standard errors above. The predicted curve uses the population standard deviation $\sqrt{\Sigma}$. For DML2 the predicted center and coverage are zero and 95%. For ATT-DID, $\Lambda=0$, so the coverage prediction does not require a numerical value for $\Sigma$. In the LATE sample-size comparison we use $(n,K)=(3000,30),(12000,60),(48000,120)$. The approximation stays fixed as the number of observations per fold increases from 100 to 400.

### ATT-DID

Here $\psi^a=A$, where $A$ indicates treatment. Let $\mu_0(X)=E[\Delta Y\mid A=0,X]$. The residual among controls has conditional mean zero. The moment condition therefore implies $E[A(\Delta Y-\mu_0(X)-\theta_0)]=0$. Multiplication of the score by $A$ drops the control term and leaves the treated term unchanged since $A^2=A$. Hence $E[A m]=0$ and $\Lambda=0$.

### LATE population constants

Let $X$ be uniform on $[0,1]$. Write $a(x)=\Phi(x-0.5)$ and $b(x)=\Phi(-x-0.5)$ for the always-taker and never-taker probabilities. The instrument propensity equals $a(x)$. The outcome scale is $s=0.2832$. The mean of the unscaled compliance-type increment is $\mu=2a+b$. Its second moment is $6a+2b$ from the Poisson draws. Thus the conditional variance of the unscaled outcome is $v=\exp(x/2)+6a+2b-\mu^2$. Expectations below integrate over $X$.

$$
G=E[1-a-b],\qquad
\Sigma=\frac{s^2}{G^2}E\left[\frac{v}{a(1-a)}\right].
$$

For either instrument value, the conditional expectation of treatment times the unscaled type increment is $2a$. Subtracting the product of the two conditional means within each instrument group gives

$$
\Lambda=-\frac{s}{G^2} E\left[
\frac{2a-(1-b)\mu}{a}+\frac{2a-a\mu}{1-a}\right].
$$

Numerical integration gives $G=0.33151024$, $\Sigma=9.99695893$ and $\Lambda=-2.25640492$. For example, at $n=3000$ and $K=30$ the scaled center is $-1.235884$, the standardized shift is $-0.390880$ and predicted coverage is 93.2320%. At $n=12000$ and $K=60$, and at $n=48000$ and $K=120$, the same calculation gives 93.2320%.

The oracle comparison is a separate simulation. It uses the population conditional means $E[D\mid Z=1,X]=1-b$, $E[D\mid Z=0,X]=a$ and $E[Y\mid Z,X]=s\{\exp(X/2)+\mu\}$ together with $P(Z=1\mid X)=a$. The oracle still estimates a ratio in each fold. Its simulated coverage of 86.60% at 30 folds can therefore differ from 93.23%.

### PLIVM comparison

With $X,V,U,T$ independent, $V,U$ standard normal and $T$ a symmetric random sign, the residualized variables are $\widetilde Z=V$, $\widetilde D=(1+0.8T)V$, and $\varepsilon=(TV+U)/2$. Thus $G=1$, $\Sigma=E[V^2\varepsilon^2]=1$ and $\Lambda=-E[V^2\widetilde D\varepsilon]=-0.4E[V^4]=-1.2$. The same coverage formula gives 89.9229% at $n=3000$ and $K=30$. Only DML2 is evaluated at $K=n$. The three linear first-step regressions make this design suitable for the first-order exercise. Its leading local linear smoothing bias is zero.

## Figure 2 and Table I

For $q(x)=((x-1/2)^2-1/12)/2$, set $D=85q(X)+V$ and $Y=D+\gamma q(X)+U$. The two choices $\gamma=-20,-150$ make the conditional means of $Y$ equal to $65q(X)$ and $-65q(X)$. Only the structural curvature values are taken from Linton (1995, Section 6). Both regressions have the same expected squared prediction error across designs for a given bandwidth.

### Why the leading bias is a product

Write $e_D=\hat\eta_D-\eta_D$ and $e_Y=\hat\eta_Y-\eta_Y$ for the errors in the two fitted conditional means. At $\theta_0=1$, the cross-fitted score is

$
(V-e_D)(U-e_Y+e_D).
$

Conditional on $X$ and the training sample, the expectation of this score is $e_D(e_Y-e_D)$. With common local linear weights, $e_Y-e_D$ is the error of the regression of $Y-D$ on $X$. The residuals in these two regressions are $V$ and $U$. Their independence implies that the product of the stochastic errors has conditional expectation zero given the training covariates. The leading contribution comes from the product of the smoothing biases. Here $G=E[V^2]=1$ and $\Sigma=E[V^2U^2]=1$.

The Epanechnikov kernel has second moment $1/5$. The leading interior biases for $D$ and $Y-D$ are therefore $85h^2/10$ and $\gamma h^2/10$. With $N=n(1-1/K)$, $h=C_h N^{-1/5}$, the leading expressions from Theorem 5 for the scaled bias and MSE of the approximation are

$$
 b_K=\sqrt n\,85\gamma h^4/100,\qquad M_K=1+b_K^2.
$$

In the notation of Theorem 5, $\varphi=2/5$ and $\mathcal B=85\gamma C_h^4/50$. Thus $\tfrac12\mathcal B\sqrt n\,N^{-2\varphi}=b_K$. The selected value is $C_h=33/95$ for both designs. The upper panel plots $|b_K|$ and the lower panel plots $1+b_K^2$. On the original scale, the corresponding predictions are $|b_K|/\sqrt n$ and $(1+b_K^2)/n$.

### Changes reported in Table I

For $K_2>K_1$, let $N_j=n(1-1/K_j)$. The predicted percentage reduction in absolute bias and the reduction in scaled MSE in levels are

$
100\left[1-\left(\frac{N_1}{N_2}\right)^{4/5}\right],\qquad
b_{K_1}^2-b_{K_2}^2.
$

For five to ten folds the predicted percentage reduction in absolute bias is $100[1-(8/9)^{4/5}]=8.99$. The corresponding predicted reductions in scaled MSE are 0.000123 for $\gamma=-20$ and 0.006935 for $\gamma=-150$. The percentage bias reduction is common because the curvature cancels in the ratio. The MSE reduction depends on its square. These are leading predictions. The actual finite-sample variance can change with $K$.

### Conditional Monte Carlo calculation

Let $P$ map a response vector to its cross-fitted local linear predictions conditional on the covariates, partition and frozen bandwidth. The two regressions use the same $P$. Put $r=(I-P)D$ and $L=\sqrt n(I-P)'r/(r'r)$. The scaled estimation error is $L'(\gamma q+U)$. Integrating over $U$ gives the following quantities for each draw.

$$
 \mu_r=\gamma L'q,\qquad M_r=L'L+\mu_r^2.
$$

The absolute scaled bias in Figure 2 is $|\operatorname{mean}_r\mu_r|$. The scaled MSE is $\operatorname{mean}_r M_r$. The shared draws and equal selected bandwidths imply identical percentage reductions in absolute bias across the two designs. The bars show pointwise Monte Carlo uncertainty, using 1.96 times the sample standard deviation of the corresponding conditional statistic divided by $\sqrt R$. These intervals condition on the pilot. The bias calculation takes the absolute value after averaging. Error bars smaller than the marker can be hidden.

Table I reports percentage reductions in absolute bias and **level differences** in scaled MSE. The separate `pct_mse` column expresses the MSE change as a percentage of its initial level. Paired Monte Carlo standard errors use the standard deviation of the within-replication differences in $M_r$ divided by $\sqrt R$. They are 0.000016 and 0.000029 for five to ten folds. To decompose the MSE change we estimate squared bias by $\bar\mu^2-s_\mu^2/R$, using sample variance $s_\mu^2$, and subtract this from scaled MSE to obtain variance.

## First-step implementation

Each pilot has 3,000 independent observations. Five-fold prediction cross-validation compares 20 equally spaced bandwidth constants from 0.2 through 3. For dimension $d_x$, $h=C_h N^{-1/(4+d_x)}$. The pilot uses the full training size 2,400 for bandwidth scaling. A subgroup regression uses its own training count for the normalized Gram matrix. All subsequent fits hold the selected constants fixed. A selected value of 3 is the upper endpoint of the search grid.

| Design | Selected constants | $c_Q$ |
|---|---|---:|
| ATT-DID | 1.08421053 for the outcome change among controls, 3 for propensity | 0.001 |
| LATE | 3 for all four conditional means, 0.34736842 for instrument propensity | 0.010 |
| PLIVM | 3 for all three regressions | 0.020 |
| PLM | 0.34736842 in each design for both regressions | 0.020 |

For the partially linear models we minimize the sum of the held-out mean squared prediction errors. Other regressions are tuned separately. For the ATT-DID and LATE we clip propensity predictions to $[0.05,0.95]$. The kernel is the product of symmetric Epanechnikov kernels. The code adds $c_Q I$ to the normalized local Gram matrix when its minimum eigenvalue falls below $c_Q/2$. This adjustment was never activated in the reported evaluations. Some rejected bandwidths in the ATT-DID pilot triggered the rule. Propensity clipping is a separate operation.
