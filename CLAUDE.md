## Testing & Verification

### 1. Test Execution Scope
- **Run targeted tests only:** During active development, run only the unit or integration test files directly covering the module or files you modified (e.g., `pytest path/to/test_file.py` or `npm test -- path/to/file.test.ts`).
- **Defer full suites:** Do NOT run the full test suite or end-to-end (E2E) tests after routine edits. Reserve full suite and E2E runs strictly for final pre-PR verification or when explicitly instructed.

### 2. Test Design Standards
- **Behavior over implementation:** Prefer concise, behavior-focused integration tests that verify real inputs, outputs, and side effects.
- **No mock-heavy unit tests:** Do not write vacuous unit tests that merely assert mock call counts or test trivial wrappers. Only mock external network boundaries, third-party APIs, or non-deterministic clocks/IDs—never internal modules or domain logic.

### 3. Test Hygiene & Audits
- When adding tests to an existing file, check for overlap and consolidate duplicate assertions rather than appending redundant cases.
- When asked to run a test audit (or before large refactors), critically review the target test suite for redundant, brittle, or mock-heavy tests, and delete or consolidate them while preserving behavior coverage.
