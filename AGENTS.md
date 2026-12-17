# Notes for AI coding assistants

Follow [CONTRIBUTING.md](CONTRIBUTING.md): the setup, the checks, where code
goes and the code and test conventions all apply to you as well. On top of
that:

- Run all the checks in CONTRIBUTING.md before you say a change is done, and
  report their result as it is.
- Don't run `uv lock` or `uv sync`; the project has no lock file.
- Don't edit anything under `legacy/`; it holds the original tools, for
  reference only.
- For a new feature, follow the design agreed in its issue. If something
  there is unclear, ask instead of guessing.
