# Cubic Love Numbers of Kerr–Newman Black Holes

**Alan Zhang** · Raw growing logarithms and ordinary in-phase moments

This directory runs offline after its dependencies are installed. Start in the directory containing `raw.py`. Python 3.12 was used for the checks.

## Try the three examples

```sh
python raw.py --exact
python raw.py --example current --exact
python check_examples.py
```

These commands use only the Python standard library. For decimal output and the field calculations, install the versions in [requirements.txt](requirements.txt) in a suitable Python environment.

```sh
python -m pip install -r requirements.txt
python raw.py
python raw.py --example charged --digits 15
python raw.py --input examples/charged.json --json --exact
```

With the common factor \(P=\pi ma/\tanh(\pi ma/d)\) removed, the first two examples give

| Input | \(33\) mass | \(43\) current | \(53\) mass |
|---|---:|---:|---:|
| [Unit raw mass growth at 33](examples/neutral.json) | \(3/10\) | \(-21/40\) | \(-21/40\) |
| [Also add four units of raw current growth at 43](examples/current.json) | 0 | \(57/280\) | \(513/1400\) |

Both examples use \(M=1,Q=0,a=1/2\). The second is an algebraic cancellation test for the parity sign. In the [charged example](examples/charged.json), \(M=5/4,Q=3/4,a=1/2\) and the input ends at degree five. Degrees six and seven measure tails of lower waves. The examples are finite coefficient vectors. They need not be realized by a single external source.

## Input and output

Use the same length unit for \(M,Q,a\), with \(M>0\) and \(0<a^2<M^2-Q^2\). Set \(b^2=M^2-Q^2\), \(d^2=b^2-a^2\) and \(x=r_{\rm KN}-M\). Supply one signed integer `m` with \(|m|\ge2\). Each `growth` row is the raw coefficient of \(x^\ell\ln(x/R)Y_{\ell m}\) in the paper’s calibrated angular metric and mass-centered measurement. The harmonics are monic in \(y=\cos\theta\) after the factor \((1-y^2)^{|m|/2}e^{im\phi}\) is removed.

| Slot | Real spatial scalar, before taking the Fourier coefficient |
|---|---|
| `E_g`, `E_e` | \(\Re\xi,\Re\zeta\) |
| `W_g`, `W_e` | \(\Im\xi,\Im\zeta\) |

A number describes a real Fourier amplitude. Use `[real, imaginary]` for a complex one. Integers, decimals and quoted fractions are accepted. Omitted entries are zero. Include the entire growing-log support. Set `through` to the largest desired output degree. Its default is the largest supplied degree.

`raw.py` returns the raw ordinary in-phase \(x^{-\ell-1}Y_{\ell m}\) readings in the physical fields. The operator applies to the first stationary logarithm with the lower orders and incident controls of the paper. A forced zero-azimuth pair, a different generator, or a different angular ruler requires a separate analysis. A raw \(53\) ordinary moment can include both \(33\) and \(43\) contributions. The highest mixed \(53\) **growing** logarithm used for the orientation reference has no such contamination.

For Python callers, `raw.reduced(data)` gives exact \(b\alpha_{\rm seed}\), \(r^\parallel/P\) and \(g^\dagger J r^\parallel/P\) as fractions. `raw.evaluate(data, digits=30)` restores the physical scale with mpmath. The weighted pairing is per signed Fourier mode. The electric slots carry the minus sign of the Einstein–Maxwell pairing.

## Reproduce the field checks

```sh
python reproduce.py --output records
python check_fields.py records
```

The first command uses one sequential worker and an empty temporary working directory. Allow several minutes. Choose a new output directory, or omit `--output` to check without retaining records. Use `--only channel` or `--only electric` for one calculation. Keep Python assertions enabled. The second command tests the actual `raw.reduced` interface against the nine regenerated field tables. [Validation and provenance](VALIDATION.md) describes inputs, expected counts and limitations.

The earlier recurrence and tensor routines are from Alan Zhang’s Kerr–Newman tides software (DOI 10.5281/zenodo.25248655). The original [MIT notice](LICENSE) is retained with the reused routines. See [CITATION.cff](CITATION.cff) for attribution.

## Optional algebra

The independent Wolfram Language scripts in [wolfram](wolfram/) evaluate local algebraic and transfer identities with exact inputs. They do not enter the numerical pipeline. The published article software for the original plots remains a separate reference. This package focuses on the additional transfer and field checks.
