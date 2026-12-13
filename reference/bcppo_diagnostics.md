# Extract MCMC diagnostics from a bcppo model

Returns a structured summary of Hamiltonian Monte Carlo (NUTS)
convergence and sampling diagnostics from a fitted
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) model.

## Usage

``` r
bcppo_diagnostics(object)
```

## Arguments

- object:

  A fitted
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
  object.

## Value

An object of class `"bcppo_diagnostics"` containing divergence counts,
treedepth exceedances, per-chain E-BFMI, worst-case split R-hat, minimum
bulk and tail ESS, adapted step sizes, and warmup/sampling timing.

## See also

[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
