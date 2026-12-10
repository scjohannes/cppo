# cppo: responder analyses that use the measured outcome

Estimate how many patients reach a target, such as an HbA1c of 7.0 or
lower, without throwing away the measured values.

## Details

The main function is
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md).
[`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md)
describes outcomes with detection limits,
[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
handles composite endpoints, and
[`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md)
checks a model against the observed responders. All examples use
[diabetes_trial](https://scjohannes.github.io/cppo/reference/diabetes_trial.md).

Start with
[`vignette("cppo")`](https://scjohannes.github.io/cppo/articles/cppo.md),
also at <https://scjohannes.github.io/cppo/>. `browseVignettes("cppo")`
lists the other articles, which are also at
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
