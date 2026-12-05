# simstandard

R package that simulates data from structural equation models with
standardized parameters (lavaan syntax).

## Conventions

Read `dev/CONVENTIONS.md` before adding or changing a function. It lists the
rules simstandard follows (argument names, supported model syntax, names of
generated variables, return values, documentation, tests, code, NEWS) and a
checklist for new functions.

- Follow those rules. Refer to them by ID (e.g., ARG-3) in commit messages
  when relevant.
- When a decision sets or changes a convention, update `dev/CONVENTIONS.md`
  in the same commit.
- If a request conflicts with a rule, point out the rule and ask before
  breaking it.
- Departures found in existing code go in the "Open inconsistencies" table
  rather than being fixed silently.

## Other project files

- `dev/priorities.md`: roadmap, release checklist, bugs, and backlog.
