# Fractional Nuttall Windows

[![DOI 10.1007/s00034-025-03035-7](https://img.shields.io/badge/DOI-10.1007%2Fs00034--025--03035--7-214CAB)](https://doi.org/10.1007/s00034-025-03035-7)
[![Numerical tests](https://github.com/maykoonrenan/fractional-nuttall/actions/workflows/tests.yml/badge.svg)](https://github.com/maykoonrenan/fractional-nuttall/actions/workflows/tests.yml)
[![MIT license](https://img.shields.io/badge/license-MIT-008073)](LICENSE)

Compute the **continuous fractional Fourier transform (FrFT)** of six Nuttall windows in MATLAB or GNU Octave. Change the fractional order to explore how the main lobe narrows and how the side lobes respond.

This is the companion code for [Silva, Oliveira & Rocha (2025)](https://doi.org/10.1007/s00034-025-03035-7). It implements the closed form in Proposition 1 and provides direct numerical integration for comparison.

![Nuttall 4 at fractional orders 1, 0.5 and 0.1. The main lobe narrows as the order decreases.](docs/figures/nuttall-4.png)

For Nuttall 4, the first positive half-power crossing moves from **5.88** at β = 1 to **0.93** at β = 0.1 on the same coordinate grid. [Compare all six windows](docs/figures/family.png) or [check the calculation](docs/method.md#reading-the-plots).

## Quick start

Download the ZIP or clone the repository.

```bash
git clone https://github.com/maykoonrenan/fractional-nuttall.git
cd fractional-nuttall
```

Open the project root in MATLAB or GNU Octave and run the following commands.

```matlab
addpath('src', 'examples')

compareOrders(4);  % Nuttall 4 at three fractional orders
compareFamily();   % All six windows on the same scale
```

GNU Octave includes `erfi`. In MATLAB, the closed form uses `erfi` from Symbolic Math Toolbox. Without it, the default method uses numerical integration, which can take longer on dense grids. Plotting requires a graphics backend. The numerical tests run without figures.

## Compute a response

The article uses the fractional order **β** and the rotation angle **α = βπ/2**. Choose the interface that matches your input.

| Input | Function | Output |
| --- | --- | --- |
| Order β and sample coordinates | `nuttallFrFT(beta, u, variant)` | Complex response at each coordinate |
| Angle α in radians and span U | `FractionalNuttall(alpha, U, variant)` | Magnitude, grid and complex response |
| Window number from 1 to 6 | `nuttallCoefficients(variant)` | Four coefficients from Table 1 |

### Choose exactly 256 samples

```matlab
addpath('src')
u = linspace(-32, 32, 256);
W = nuttallFrFT(0.5, u, 4);
magnitude = abs(W);
phase = angle(W);
```

### Run the original example

```matlab
addpath('src')
[Win, u, W] = FractionalNuttall(0.8, 128);
assert(numel(Win) == 129)
plot(u, Win)
```

The two-argument call selects Nuttall 1. The inclusive grid runs from −64 to 64, so a span of 128 yields 129 samples. The function returns the original unnormalized magnitude without opening figures. The [original function](reference/+original/FractionalNuttall.m) is preserved separately with its plotting behavior.

## Verify the implementation

```matlab
addpath('tests')
run_tests
```

The [test suite](tests/run_tests.m) checks all six coefficient sets, the identity and Fourier limits, symmetry, input handling and agreement with the original code. With `erfi` available, it also checks 162 complex values against the defining integral. The [GitHub Actions workflow](.github/workflows/tests.yml) runs the suite in both environments.

See the [mathematical conventions and validation notes](docs/method.md) for the kernel, evaluation methods, plotting grid and numerical tolerances. This repository covers the window transform in Section 3. The respiratory signal and F-OFDM experiments in Section 4 require additional simulation code.

## Citation

Maykon Silva, Ricardo Oliveira and Flávio Rocha. **[Enhancing Time–Frequency Signal Analysis: Integrating Windowing with the Fractional Fourier Transform for Modern Applications](https://doi.org/10.1007/s00034-025-03035-7)**. *Circuits, Systems, and Signal Processing* **44**, 4988–5009 (2025).

[BibTeX](paper.bib) · [Citation File Format](CITATION.cff)

## License

The software is distributed under the [MIT License](LICENSE). The published article is available through its [DOI](https://doi.org/10.1007/s00034-025-03035-7).
