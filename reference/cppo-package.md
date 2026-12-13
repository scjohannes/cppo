# cppo: responder analyses that use the measured outcome

For studies that need to report how many patients reach a target, such
as an HbA1c of 7.0 or lower: estimate it without throwing away the
measured values.

## Details

The main fitting functions are
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
(penalized likelihood and Laplace REML) and
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
(Bayesian Hamiltonian Monte Carlo via `stanli`, with priors set by
[`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md)).
Both fit the same continuous partial proportional odds model.
[`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md)
describes outcomes with detection limits, and
[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
handles composite endpoints. All examples use
[diabetes_trial](https://scjohannes.github.io/cppo/reference/diabetes_trial.md).

Start with
[`vignette("cppo")`](https://scjohannes.github.io/cppo/articles/cppo.md).
`browseVignettes("cppo")` lists the other articles, which are also at
<https://scjohannes.github.io/cppo/>.

## See also

Useful links:

- <https://github.com/scjohannes/cppo>

- <https://scjohannes.github.io/cppo/>

- Report bugs at <https://github.com/scjohannes/cppo/issues>

## Author

**Maintainer**: Johannes Schwenke <johannes.schwenke@gmail.com>
\[copyright holder\]

Authors:

- Johannes Schwenke <johannes.schwenke@gmail.com> \[copyright holder\]
