# Contributing

Thanks for helping. relion-origin is a small project, so please open an issue describing the change first, especially for anything larger than a bug fix.

- Setup: install reliontree (>= 0.3.0) first, it is not on PyPI, see "Install" in the README. Then `pip install -e . pytest`.
- Tests: `python -m pytest tests -q`. Some tests skip when optional data is missing.
- Keep changes small and add a test that fails without your fix.
- Example data, docs and tests must not contain real project data, personal paths or hostnames.
- By contributing you agree that your contribution is licensed under AGPL-3.0-or-later, like the project.
