# Writing style

These rules apply to docstrings, documentation, comments, commit messages, pull-request titles and descriptions, issues and replies.

- Always use formal technical language: in docstrings, documentation, comments, commit messages, pull-request titles and descriptions, issues and replies alike. No metaphors, idioms or slang, e.g. "buys", "pays for", "a wild sample", "poles sit at", "knob". State properties directly: "the poles are located at", "an isolated outlier", "determines the trade-off between".
- Be terse, do not use emojis.
- The state of a dynamical system consists of several state variables or state dimensions, one of these variables is not referred to as "a state", and we do not say that the system "has n states", rather, "the state dimension is n".
- Documentation must describe current behavior and supported configurations directly. Do not use changelog or historical wording such as "retains its restrictions", "now supports", or "remains available"; reserve change history for changelogs and pull-request descriptions.
- Release notes must contain only user-facing changes and compatibility requirements. Do not include validation statements, test counts or results, CI status, or release-process details unless explicitly requested.
- Release notes and Registrator trigger comments must not contain agent footers, hostnames, session identifiers or working directories.
- When referencing issues or PRs, always prepend the repo name and make it a link. `#15` is confusing if it refers to issue or PR 15 in another repo.

# Approval

User-facing changes must be approved by `@baggepinnen`.
