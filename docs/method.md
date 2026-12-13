# Mathematical conventions and validation

[Project overview](../README.md) · [Published article](https://doi.org/10.1007/s00034-025-03035-7) · [Source code](../src/nuttallFrFT.m)

## Window and transform

Equation (1) uses a centered time interval. Each cosine enters with a positive sign.

$$
w(t) = \sum_{k=0}^{3} a_k \cos(2\pi k t), \qquad |t|\leq \tfrac12.
$$

Outside the interval, the window is zero. The six [coefficient sets](../src/nuttallCoefficients.m) follow Table 1. In particular, Nuttall 1 uses $a_3=0.012604$ as in the article and the original code.

The order $\beta\in[-1,1]$ determines the angle $\alpha=\beta\pi/2$. Equations (4) and (5) define the transform for nonzero orders.

$$
W_\alpha(u)=\sqrt{\frac{1-i\cot\alpha}{2\pi}}
\int_{-1/2}^{1/2} w(t)
\exp\left[\frac{i}{2}(t^2+u^2)\cot\alpha-itu\csc\alpha\right]dt.
$$

Here $u$ is the continuous transform coordinate. Sampling this expression at a vector of coordinates returns a vector of the same shape. The grid spacing does not enter the kernel.

### From Eq. (6) to the code

Expanding the cosine sum gives seven complex exponentials. The central weight is $b_0=a_0$, and each side has weight $b_{\pm k}=a_k/2$ for $k=1,2,3$. For positive fractional orders, set $c=\cot\alpha$, $s=\csc\alpha$, $r=\sqrt{ic/2}$ and $\omega_k=2\pi k$. Completing the square gives

$$
z_k = \frac{i(\omega_k-us)}{2r},\qquad
\phi_k = \frac{2\omega_k s u-u^2-\omega_k^2}{2c}.
$$

The implementation evaluates the seven terms of Proposition 1 in a single loop.

$$
W_\alpha(u) = \frac12 \sqrt{\frac{1-ic}{ic}}
\sum_{k=-3}^{3} b_k e^{i\phi_k}
\left[\operatorname{erfi}(z_k+r/2)-\operatorname{erfi}(z_k-r/2)\right].
$$

Using $c^2-s^2=-1$ in the phase avoids subtracting two large quadratic terms. The transform is even in $u$ because the window is even. Negative orders give the complex conjugate of the corresponding positive-order result because the window is real.

### Special orders

| Order | Evaluation |
| --- | --- |
| β = 0 | Evaluate the signed window on its support and return zero elsewhere. |
| β = 1 | Evaluate the unitary Fourier transform as a sum of shifted sinc functions. |
| β = −1 | The inverse Fourier transform gives the same result for this real, even window. |

At the Fourier limit the exponential at harmonic $k$ contributes $\sin(x)/x$ with $x=(u-2\pi k)/2$. The implementation sets this ratio to one at zero and applies the factor $1/\sqrt{2\pi}$. These branches bypass the divisions by zero in Eq. (6).

## Evaluation methods

Pass an optional fourth argument to `nuttallFrFT`. Special orders always use the expressions above.

| Method | Evaluation for fractional orders |
| --- | --- |
| `'auto'` | Use the closed form when `erfi` is available and the absolute cotangent is at least 0.01. Otherwise use quadrature. |
| `'closed'` | Request Eq. (6) explicitly. Requires [`erfi`](https://www.mathworks.com/help/symbolic/sym.erfi.html). |
| `'quadrature'` | Integrate the time-domain window against the kernel using `quadgk` at each coordinate. |

Close to the Fourier limit, the two arguments of `erfi` become large and nearly equal. The switch at 0.01 is a numerical choice in this implementation. For very small nonzero orders or large coordinates the integral can oscillate rapidly. Check for quadrature warnings and compare methods before interpreting very small side lobes.

```matlab
addpath('src')
u = [-8, -1, 0, 1, 8];
closed = nuttallFrFT(0.5, u, 4, 'closed');
reference = nuttallFrFT(0.5, u, 4, 'quadrature');
maxError = max(abs(closed - reference))
```

## Reading the plots

The examples use the nonnegative half of the symmetric response, sampled at 2,049 points from 0 to 64. Each curve is divided by its own peak. The logarithmic plots show $20\log_{10}$ of this relative magnitude, with a display floor of −140 dB. The source data returned by `compareOrders` remain in linear units. The figures here use the same data with publication formatting.

![All six Nuttall variants at three orders on a common normalized decibel scale](figures/family.png)

Use linear interpolation to find the positive coordinate where the amplitude first drops to $1/\sqrt{2}$ of its peak.

```matlab
addpath('src', 'examples')
[u, magnitude, beta] = compareOrders(4);
target = 1/sqrt(2);
for j = 1:numel(beta)
    k = find(magnitude(j, :) <= target, 1);
    y = magnitude(j, k-1:k);
    crossing = u(k-1) + (target - y(1)) * (u(k) - u(k-1)) / (y(2) - y(1));
    fprintf('beta = %.1f, half-power coordinate = %.4f\n', beta(j), crossing)
end
```

| β | First positive half-power coordinate |
| --- | ---: |
| 1.0 | 5.8808 |
| 0.5 | 4.1589 |
| 0.1 | 0.9253 |

This half-power diagnostic uses a fixed amplitude threshold. The article defines HMLW using the largest side-lobe amplitude. The examples illustrate the order dependence in Fig. 2 on a continuous-coordinate grid. They do not reproduce the paper's 256-point spectral measurement procedure or its tabulated metrics.

## Regression checks

The [fixture](../tests/fixtures/alpha_0p8_U128.csv) contains the 129 raw magnitudes from the original two-argument call, evaluated in GNU Octave 9.4.0. The original function applies min–max scaling and a +15 dB offset only to its plots. Neither transformation enters the saved values.

To compare both implementations interactively, run the following from the repository root with `erfi` and graphics available.

```matlab
addpath('reference', 'src')
legacy = original.FractionalNuttall(0.8, 128);
current = FractionalNuttall(0.8, 128);
assert(max(abs(current - legacy)) < 1e-10)
```

The [automated suite](../tests/run_tests.m) uses the saved fixture to avoid opening figures. Its independent integral check covers all six variants, three orders (0.1, 0.5 and 0.9) and nine coordinates per order. It compares complex values with an absolute tolerance of $10^{-10}$, so phase errors are visible even when magnitudes match. The suite reports when it uses the fallback check because `erfi` is unavailable.
