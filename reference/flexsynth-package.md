# flexsynth: flexible synthetic data for nested, longitudinal and linked data

Generate utility-oriented synthetic data for supported flat, nested,
longitudinal and tree-linked structures, natively in long format.

## Two privacy tracks

- **Track A (default):** high-utility sequential synthesis. No formal
  guarantee; ships empirical disclosure-risk diagnostics.

- **Track B (opt-in):** differentially private synthesis via
  [`dp_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/dp_control.md),
  with a person-level (\\\epsilon\\, \\\delta\\) guarantee. See
  [`vignette("differential-privacy")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/differential-privacy.md)
  for scope and accounting.

Synthetic data is not anonymisation. Track A output must never be
described as differentially private.

## See also

Useful links:

- <https://lauyeehow1986-hub.github.io/Flexsynth/>

- <https://github.com/lauyeehow1986-hub/Flexsynth>

- Report bugs at <https://github.com/lauyeehow1986-hub/Flexsynth/issues>

## Author

**Maintainer**: Yee How Lau <lauyeehow1986@gmail.com> \[copyright
holder\]
