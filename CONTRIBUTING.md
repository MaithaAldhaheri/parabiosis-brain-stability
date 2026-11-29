# Contributing

Thank you for your interest in this project. Questions, bug reports and
suggestions are welcome.

## Reporting a problem

Open an issue on this repository. If the analysis does not run, please
include:

- the command you ran (for example `pixi run reproduce`)
- the full error message
- your operating system and Pixi version (`pixi --version`)

## Suggesting a change

1. Fork the repository and make a new branch from `main`.
2. Make your change. Analysis settings go in `config/config.yaml`, not in
   the code. Add new packages with `pixi add <package>` and commit both
   `pixi.toml` and `pixi.lock`.
3. Check that `pixi run reproduce` still runs from start to end.
4. Update the README of any folder you changed, and add any new analysis
   choice to `docs/decisions.md`.
5. Open a pull request that says what you changed and why. The Reproduce
   check must pass before it is merged.

Please keep commits small, with a short message that says what the commit
does.

## Code of conduct

Everyone taking part in this project is expected to follow the
[Code of Conduct](CODE_OF_CONDUCT.md).
