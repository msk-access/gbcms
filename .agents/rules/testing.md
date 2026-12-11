---
description: How a test is added, kept, replaced and audited in gbcms (Python and Rust). Use when adding, changing, deleting or auditing a test, and when writing a PR summary.
alwaysApply: false
---

# Testing rules

These rules apply to every test: Python under `tests/`, Rust in the test modules under `rust/src/`. The
four counting invariants, and the rule that an existing test's expectation never changes without the
operator, are in `AGENTS.md` ("Counting tests"); they come first.

## Writing tests

- One test per behavior, not per input. Put the input variations in one parametrized test (pytest
  parametrize; rstest in Rust).
- Before you add a test, search the existing tests for the same behavior. Extend or parametrize those
  first. Make no new test file where one already covers the module.
- Test public behavior only. Write no tests of private helpers, and no test whose only assertion is that
  a mock was called.
- When a test fails, fix the code or replace the test; never add a second test beside it. A replaced test
  changes an expectation, so tell the operator first (`AGENTS.md`).
- Every PR summary reports the tests added, modified and deleted, with one line of justification for each
  new test.

## Test audit

- Trigger: a module's test lines pass about 1.5 times its source lines, or on request. The ratio is a
  guide, not a bar: a module with many decided shapes (a contract test per rule) can sit above it.
- Never delete a test on "coverage unchanged" alone. Confirm with mutation testing (mutmut for Python,
  cargo-mutants for Rust) that the kill rate does not drop.

## Tools

- rstest is not yet a Rust dev-dependency. The first Rust test that uses it adds it under
  `[dev-dependencies]` in `rust/Cargo.toml`.
- mutmut and cargo-mutants are not in the project's tool set. An audit installs them in its own
  environment and does not add them to the project.
