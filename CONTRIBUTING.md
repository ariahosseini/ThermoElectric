# Contributing

```bash
git clone https://github.com/ariahosseini/ThermoElectric.git
cd ThermoElectric
pip install -e ".[test,notebook,docs]"
pytest
ruff check .
```

**A new scattering mechanism** is a subclass of `Mechanism` with a `name` and a method `rate(self, state)` that returns
1/s on `state.energy`. Please include

1. the equation and its source in the docstring,
2. a test against something independent of the code: an analytic limit, a published number or a measurement,
3. the range in which the model holds.

**A new material** is a `Material` with a source for every number. Compare it with a measured mobility or Seebeck
coefficient in a test or in the pull request.

**The notebook** is run by the automatic checks. Run it from top to bottom before you commit it.

By taking part you agree to the [code of conduct](CODE_OF_CONDUCT.md).
