# Contributing to Junctura Viewer

Thank you for helping. Junctura Viewer is at an early stage, so ideas and real-world examples are as valuable as code.

## Reporting a problem or asking for a feature

Open an issue and include:

- what you did and what you expected,
- the browser and operating system,
- for parsing problems, the caller and version, and the header line of the file. Please do not attach patient data or other sensitive files; a few rows with the values changed are enough.

## Changing the code

The viewer is a single file, [`app/index.html`](app/index.html), with no build step. Open it in a browser and reload after each change.

- Keep it dependency-free and self-contained: nothing loaded from other sites.
- Treat every value from an input file as text, never as markup.
- Check your change in light and dark mode and at a narrow (phone) width.
- Describe user-visible changes under `Unreleased` in [CHANGELOG.md](CHANGELOG.md).

By contributing you agree that your contribution is released under the [MIT licence](LICENSE).
